#pragma once

#include <suitesparse/cholmod.h>
#include <suitesparse/umfpack.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <set>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

#include "propiedades_solidos.h"

namespace solidos::rapido
{

  struct PatronCSR
  {
    int              n = 0;
    std::vector<int> fila, col; 
    std::vector<int> diag;      

    static PatronCSR desde_triangulos(int n, const std::vector<std::array<int, 3>> &tri)
    {
      std::vector<std::vector<int>> vecinos(n);
      for (const auto &t : tri)
        for (int i : t)
          for (int j : t)
            vecinos[i].push_back(j);
      PatronCSR p;
      p.n = n;
      p.fila.assign(n + 1, 0);
      for (int i = 0; i < n; ++i)
        {
          auto &v = vecinos[i];
          v.push_back(i); 
          std::sort(v.begin(), v.end());
          v.erase(std::unique(v.begin(), v.end()), v.end());
          p.fila[i + 1] = p.fila[i] + int(v.size());
        }
      p.col.reserve(p.fila[n]);
      for (int i = 0; i < n; ++i)
        p.col.insert(p.col.end(), vecinos[i].begin(), vecinos[i].end());
      p.diag.resize(n);
      for (int i = 0; i < n; ++i)
        p.diag[i] = p.posicion(i, i);
      return p;
    }
    int nnz() const { return fila.empty() ? 0 : fila[n]; }
    int posicion(int i, int j) const
    {
      const auto b = col.begin() + fila[i], e = col.begin() + fila[i + 1];
      const auto it = std::lower_bound(b, e, j);
      if (it == e || *it != j)
        throw std::runtime_error("PatronCSR: falta el término (" + std::to_string(i) + ", " + std::to_string(j) + ")");
      return int(it - col.begin());
    }

    void vmult(const std::vector<double> &val, const std::vector<double> &x, std::vector<double> &y) const
    {
      for (int i = 0; i < n; ++i)
        {
          double s = 0;
          for (int k = fila[i]; k < fila[i + 1]; ++k)
            s += val[k] * x[col[k]];
          y[i] = s;
        }
    }
  };

  struct CeldaP1
  {
    std::array<int, 3>                   v;
    int                                  material;
    std::array<double, 9>                G;
    std::array<std::array<double, 3>, 3> phi; 
    std::array<double, 3>                dV;
  };

  inline unsigned int hilos_por_omision()
  {
    const unsigned int h = std::thread::hardware_concurrency();
    return h == 0 ? 1 : h;
  }

  class EnsambladorP1
  {
  public:
    EnsambladorP1(const PatronCSR &patron, std::vector<CeldaP1> celdas, unsigned int hilos)
      : patron_(patron)
      , celdas_(std::move(celdas))
      , hilos_(std::max(1u, hilos))
      , s_(celdas_.size())
    {
      pos_.reserve(celdas_.size());
      for (const auto &c : celdas_)
        {
          std::array<int, 9> p;
          for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
              p[3 * i + j] = patron_.posicion(c.v[i], c.v[j]);
          pos_.push_back(p);
        }
    }
    unsigned int hilos() const { return hilos_; }
    const std::vector<CeldaP1> &celdas() const { return celdas_; }


    void rigidez(const std::vector<double> &T, std::vector<double> &K)
    {
      const std::size_t nc = celdas_.size();
      auto              tramo = [&](std::size_t c0, std::size_t c1) {
        for (std::size_t c = c0; c < c1; ++c)
          {
            const auto &C = celdas_[c];
            double      s = 0;
            for (int q = 0; q < 3; ++q)
              {
                const double Tq = C.phi[q][0] * T[C.v[0]] + C.phi[q][1] * T[C.v[1]] + C.phi[q][2] * T[C.v[2]];
                s += conductividad(C.material, Tq) * C.dV[q];
              }
            s_[c] = s;
          }
      };
      const unsigned int h = unsigned(std::min<std::size_t>(hilos_, std::max<std::size_t>(1, nc / 2000)));
      if (h <= 1)
        tramo(0, nc);
      else
        {
          std::vector<std::thread> grupo;
          for (unsigned int k = 0; k < h; ++k)
            grupo.emplace_back(tramo, nc * k / h, nc * (k + 1) / h);
          for (auto &t : grupo)
            t.join();
        }
      K.assign(patron_.nnz(), 0.0);
      for (std::size_t c = 0; c < nc; ++c)
        for (int k = 0; k < 9; ++k)
          K[pos_[c][k]] += s_[c] * celdas_[c].G[k];
    }

  private:
    const PatronCSR                &patron_;
    std::vector<CeldaP1>            celdas_;
    std::vector<std::array<int, 9>> pos_;
    unsigned int                    hilos_;
    std::vector<double>             s_;
  };


  enum class Metodo
  {
    umfpack,
    reuso,
    cholmod
  };
  inline Metodo metodo_desde_texto(const std::string &t)
  {
    if (t == "umfpack") return Metodo::umfpack;
    if (t == "reuso") return Metodo::reuso;
    if (t == "cholmod") return Metodo::cholmod;
    throw std::runtime_error("--solver debe ser cholmod, reuso o umfpack");
  }
  inline std::string texto(Metodo m)
  {
    return m == Metodo::umfpack ? "umfpack" : m == Metodo::reuso ? "reuso" : "cholmod";
  }

  struct ParametrosResolvedor
  {
    Metodo metodo   = Metodo::cholmod;
    double tol      = 1e-15; 
    int    max_iter = 15;    
  };

  class Resolvedor
  {
  public:
    Resolvedor(const PatronCSR &patron, ParametrosResolvedor par)
      : p_(patron)
      , par_(par)
    {
      umfpack_di_defaults(control_);
      umfpack_di_defaults(control_prec_);
      control_prec_[UMFPACK_IRSTEP] = 0; 
      if (par_.metodo == Metodo::cholmod)
        {
          cholmod_start(&cc_);
          A_ = cholmod_allocate_sparse(p_.n, p_.n, p_.nnz(), 1, 1, 1, CHOLMOD_REAL, &cc_); 
          if (!A_)
            throw std::runtime_error("CHOLMOD: sin memoria para la matriz");
          std::copy(p_.fila.begin(), p_.fila.end(), static_cast<int *>(A_->p));
          std::copy(p_.col.begin(), p_.col.end(), static_cast<int *>(A_->i));
          L_ = cholmod_analyze(A_, &cc_); 
          if (!L_ || cc_.status < CHOLMOD_OK)
            throw std::runtime_error("CHOLMOD: falló el análisis simbólico");
          b_ = cholmod_allocate_dense(p_.n, 1, p_.n, CHOLMOD_REAL, &cc_);
        }
    }
    ~Resolvedor()
    {
      if (simb_) umfpack_di_free_symbolic(&simb_);
      if (num_) umfpack_di_free_numeric(&num_);
      if (par_.metodo == Metodo::cholmod)
        {
          cholmod_free_factor(&L_, &cc_);
          cholmod_free_sparse(&A_, &cc_);
          cholmod_free_dense(&b_, &cc_);
          cholmod_finish(&cc_);
        }
    }
    Resolvedor(const Resolvedor &) = delete;
    Resolvedor &operator=(const Resolvedor &) = delete;

    int factorizaciones = 0, resoluciones = 0, iteraciones_cg = 0;
    const ParametrosResolvedor &parametros() const { return par_; }

    void resolver(const std::vector<double> &val, const std::vector<double> &b, std::vector<double> &x)
    {
      ++resoluciones;
      if (par_.metodo == Metodo::umfpack)
        {
          factorizar(val);
          directo(val, b, x);
          return;
        }
      if (!hay_factor_)
        factorizar(val);
      if (!cg(val, b, x))
        {
          factorizar(val); 
          directo(val, b, x);
        }
    }

  private:
    const PatronCSR     &p_;
    ParametrosResolvedor par_;
    bool                 hay_factor_ = false;
    std::vector<double>  val_factor_; 
    void                *simb_ = nullptr, *num_ = nullptr;
    double               control_[UMFPACK_CONTROL], control_prec_[UMFPACK_CONTROL];
    cholmod_common       cc_;
    cholmod_sparse      *A_ = nullptr;
    cholmod_factor      *L_ = nullptr;
    cholmod_dense       *b_ = nullptr;
    std::vector<double>  r_, z_, q_, d_;

    void factorizar(const std::vector<double> &val)
    {
      ++factorizaciones;
      hay_factor_ = true;
      if (par_.metodo == Metodo::cholmod)
        {
          std::copy(val.begin(), val.end(), static_cast<double *>(A_->x));
          if (!cholmod_factorize(A_, L_, &cc_) || cc_.status != CHOLMOD_OK)
            throw std::runtime_error("CHOLMOD: falló la factorización (¿matriz no definida positiva?)");
          return;
        }
      val_factor_ = val;
      if (!simb_ && umfpack_di_symbolic(p_.n, p_.n, p_.fila.data(), p_.col.data(), val_factor_.data(), &simb_,
                                         control_, nullptr) != UMFPACK_OK)
        throw std::runtime_error("UMFPACK: falló el análisis simbólico");
      if (num_)
        umfpack_di_free_numeric(&num_);
      if (umfpack_di_numeric(p_.fila.data(), p_.col.data(), val_factor_.data(), simb_, &num_, control_, nullptr) !=
          UMFPACK_OK)
        throw std::runtime_error("UMFPACK: falló la factorización numérica");
    }


    void aplicar(const std::vector<double> &r, std::vector<double> &z, bool exacto)
    {
      if (par_.metodo == Metodo::cholmod)
        {
          std::copy(r.begin(), r.end(), static_cast<double *>(b_->x));
          cholmod_dense *s = cholmod_solve(CHOLMOD_A, L_, b_, &cc_);
          if (!s)
            throw std::runtime_error("CHOLMOD: falló la sustitución");
          const double *sx = static_cast<const double *>(s->x);
          std::copy(sx, sx + p_.n, z.begin());
          cholmod_free_dense(&s, &cc_);
          return;
        }
      if (umfpack_di_solve(UMFPACK_A, p_.fila.data(), p_.col.data(), val_factor_.data(), z.data(), r.data(), num_,
                           exacto ? control_ : control_prec_, nullptr) != UMFPACK_OK)
        throw std::runtime_error("UMFPACK: falló la sustitución");
    }

    void directo(const std::vector<double> &val, const std::vector<double> &b, std::vector<double> &x)
    {
      (void)val; 
      x.resize(p_.n);
      aplicar(b, x, true);
    }


    bool cg(const std::vector<double> &val, const std::vector<double> &b, std::vector<double> &x)
    {
      const int n = p_.n;
      r_.resize(n), z_.resize(n), q_.resize(n), d_.resize(n);
      std::vector<double> x0 = x;
      double              nb = 0;
      for (int i = 0; i < n; ++i)
        nb += b[i] * b[i];
      nb = std::sqrt(nb);
      if (nb == 0)
        {
          std::fill(x.begin(), x.end(), 0.0);
          return true;
        }
      const double meta = par_.tol * nb;
      p_.vmult(val, x, q_);
      double nr = 0;
      for (int i = 0; i < n; ++i)
        r_[i] = b[i] - q_[i], nr += r_[i] * r_[i];
      if (std::sqrt(nr) <= meta)
        return true;
      aplicar(r_, z_, false);
      double rz = 0;
      for (int i = 0; i < n; ++i)
        d_[i] = z_[i], rz += r_[i] * z_[i];
      for (int it = 1; it <= par_.max_iter; ++it)
        {
          ++iteraciones_cg;
          p_.vmult(val, d_, q_);
          double dq = 0;
          for (int i = 0; i < n; ++i)
            dq += d_[i] * q_[i];
          if (!(dq > 0))
            break; 
          const double a = rz / dq;
          nr             = 0;
          for (int i = 0; i < n; ++i)
            x[i] += a * d_[i], r_[i] -= a * q_[i], nr += r_[i] * r_[i];
          if (std::sqrt(nr) <= meta)
            {

              p_.vmult(val, x, q_);
              double nv = 0;
              for (int i = 0; i < n; ++i)
                nv += (b[i] - q_[i]) * (b[i] - q_[i]);
              if (std::sqrt(nv) <= meta)
                return true;
              break;
            }
          aplicar(r_, z_, false);
          double rz1 = 0;
          for (int i = 0; i < n; ++i)
            rz1 += r_[i] * z_[i];
          const double beta = rz1 / rz;
          rz                = rz1;
          for (int i = 0; i < n; ++i)
            d_[i] = z_[i] + beta * d_[i];
        }
      x = x0;
      return false;
    }
  };
} 
