
#pragma once

#include "datos_plasma.h"
#include "fisica_plasma.h"

#include <functional>
#include <cstdlib>
#include <memory>

namespace plasma
{

  struct MallaPlasma
  {
    std::vector<std::array<double, 2>> nodos;           
    std::vector<std::array<int, 3>>    tri;
    std::vector<int>                   arista_alineada; 
    std::vector<std::array<int, 2>>    lcfs;            
  };


  struct MatrizCSR
  {
    std::vector<int>    fila, col;
    std::vector<double> val;
    int n = 0;

    void patron(int n_, const std::vector<std::array<int, 3>> &tri, const std::vector<std::array<int, 2>> &aristas)
    {
      n = n_;
      std::vector<std::vector<int>> c(n);
      for (int i = 0; i < n; ++i)
        c[i].push_back(i);
      for (const auto &t : tri)
        for (int a : t)
          for (int b : t)
            c[a].push_back(b);
      for (const auto &e : aristas)
        for (int a : e)
          for (int b : e)
            c[a].push_back(b);
      fila.assign(n + 1, 0);
      col.clear();
      for (int i = 0; i < n; ++i)
        {
          std::sort(c[i].begin(), c[i].end());
          c[i].erase(std::unique(c[i].begin(), c[i].end()), c[i].end());
          col.insert(col.end(), c[i].begin(), c[i].end());
          fila[i + 1] = int(col.size());
        }
      val.assign(col.size(), 0.0);
    }
    void cero() { std::fill(val.begin(), val.end(), 0.0); }
    void sumar(int i, int j, double v)
    {
      const auto b = col.begin() + fila[i], e = col.begin() + fila[i + 1];
      val[std::lower_bound(b, e, j) - col.begin()] += v;
    }
  };


  using Resolver = std::function<void(const MatrizCSR &, const std::vector<double> &, std::vector<double> &)>;

  struct ParametrosTermico
  {
    double dt         = 0.05; 
    double t_final    = 40.0; 
    double tol_picard = 1e-7; 

    double anisotropia_max = 1e8;
    int    max_picard = 60;
    double P_ecrh     = 20e6; 
    double T_ref      = 200 * cte::e / cte::kB; 
    double q_ref      = 18e6 / 557.0;           
    int    cada_foto  = 50;   
  };

  struct Balance
  {
    double t, U, P_ohm, P_ecrh, P_br, P_sol, residuo, T_max_eV, T_lcfs_min_eV, T_lcfs_max_eV, var_anillo;
    int    picard;
  };

  class TermicoPlasma
  {
  public:
    std::vector<double>  T;    
    std::vector<Balance> historial;
    std::string          motivo_fin;

    TermicoPlasma(const Equilibrio &eq, const MallaPlasma &m, const ParametrosTermico &p,
                  const std::vector<int> &anillo_nodo)
      : malla(m), par(p), anillo(anillo_nodo)
    {
      const int n = int(m.nodos.size());

      std::vector<PuntoCuad> qp;
      std::vector<Arista>    aristas;
      for (const auto &t : m.tri)
        {
          const auto &a = m.nodos[t[0]], &b = m.nodos[t[1]], &c = m.nodos[t[2]];
          const double area = std::abs((b[0] - a[0]) * (c[1] - a[1]) - (c[0] - a[0]) * (b[1] - a[1])) / 2;
          for (const auto &l : cuadratura_3())
            qp.push_back({l[0] * a[0] + l[1] * b[0] + l[2] * c[0], l[0] * a[1] + l[1] * b[1] + l[2] * c[1], area / 3});
        }
      for (const auto &e : m.lcfs)
        aristas.push_back({m.nodos[e[0]][0], m.nodos[e[0]][1], m.nodos[e[1]][0], m.nodos[e[1]][1]});
      datos = std::make_unique<DatosPlasma>(eq, qp, aristas);
      H_ref = par.q_ref / par.T_ref;

      elem.resize(m.tri.size());
      for (std::size_t k = 0; k < m.tri.size(); ++k)
        {
          auto       &E = elem[k];
          const auto &t = m.tri[k];
          const auto &a = m.nodos[t[0]], &b = m.nodos[t[1]], &c = m.nodos[t[2]];
          const double det = (b[0] - a[0]) * (c[1] - a[1]) - (c[0] - a[0]) * (b[1] - a[1]);
          E.g = {{{{(b[1] - c[1]) / det, (c[0] - b[0]) / det}},
                  {{(c[1] - a[1]) / det, (a[0] - c[0]) / det}},
                  {{(a[1] - b[1]) / det, (b[0] - a[0]) / det}}}};
          const int    i0 = t[m.arista_alineada[k]], i1 = t[(m.arista_alineada[k] + 1) % 3];
          const double tr = m.nodos[i1][0] - m.nodos[i0][0], tz = m.nodos[i1][1] - m.nodos[i0][1], lt = std::hypot(tr, tz);
          for (int q = 0; q < 3; ++q)
            {
              const auto  &p  = qp[3 * k + q];
              const Estado e  = eq.evaluar(p.R, p.Z);
              auto        &Q  = E.q[q];
              Q.dV            = 2 * cte::pi * p.R * p.w;
              Q.n             = e.n;
              Q.B             = e.B;
              const double bp = e.Bpol / e.B;
              Q.bR            = bp * tr / lt;
              Q.bZ            = bp * tz / lt;
              const double C  = datos->C_de_s(e.s);
              Q.C2B2          = C * C * e.B * e.B;
              Q.S_ecrh        = datos->S_ecrh(e.s) * par.P_ecrh / datos->par.P_ecrh;
              Q.phi           = cuadratura_3()[q];
            }
        }

      const double tg[2] = {0.5 - 0.5 / std::sqrt(3.0), 0.5 + 0.5 / std::sqrt(3.0)};
      for (const auto &e : m.lcfs)
        {
          const auto &a = m.nodos[e[0]], &b = m.nodos[e[1]];
          const double l = std::hypot(b[0] - a[0], b[1] - a[1]);
          for (double x : tg)
            {
              const double R = a[0] + x * (b[0] - a[0]), Z = a[1] + x * (b[1] - a[1]);
              robin.push_back({e[0], e[1], 1 - x, x, H_ref * datos->g_c(R, Z) * 2 * cte::pi * R * 0.5 * l});
            }
        }

      masa.assign(n, 0.0);
      for (std::size_t k = 0; k < m.tri.size(); ++k)
        for (const auto &Q : elem[k].q)
          for (int i = 0; i < 3; ++i)
            masa[m.tri[k][i]] += 3 * Q.n * cte::kB * Q.phi[i] * Q.dV;
      T.resize(n);
      for (int i = 0; i < n; ++i)
        T[i] = eq.evaluar(m.nodos[i][0], m.nodos[i][1]).T0_K;
      A.patron(n, m.tri, m.lcfs);
    }

    const DatosPlasma &datos_plasma() const { return *datos; }
    double             U() const
    {
      double u = 0;
      for (std::size_t i = 0; i < T.size(); ++i)
        u += masa[i] * T[i];
      return u;
    }


    bool potencias(const std::vector<double> &Tn, double &Pohm, double &Pecrh, double &Pbr, double &Psol,
                   std::string *donde = nullptr) const
    {
      Pohm = Pecrh = Pbr = Psol = 0;
      bool ok = true;
      for (std::size_t k = 0; k < malla.tri.size(); ++k)
        for (const auto &Q : elem[k].q)
          {
            const double     Tq = interp(Tn, k, Q);
            const Transporte tr = transporte(Q.n, Tq, Q.B);
            if (!tr.valido && ok)
              {
                ok = false;
                if (donde)
                  *donde = "t_eV = " + std::to_string(tr.t_eV) + " en el triángulo " + std::to_string(k);
              }
            Pohm += tr.eta_par * Q.C2B2 * Q.dV;
            Pecrh += Q.S_ecrh * Q.dV;
            Pbr += bremsstrahlung(Q.n, Tq) * Q.dV;
          }
      for (const auto &r : robin)
        Psol += r.peso * (r.w0 * Tn[r.i0] + r.w1 * Tn[r.i1]);
      return ok;
    }


    void avanzar(const Resolver &resolver, const std::function<void(double, const std::vector<double> &)> &foto)
    {
      const int n = int(T.size());
      double Pohm, Pecrh, Pbr, Psol;
      std::string donde;
      potencias(T, Pohm, Pecrh, Pbr, Psol);
      historial.push_back({0, U(), Pohm, Pecrh, Pbr, Psol, 0, maxT() / ev(), lcfs_min() / ev(), lcfs_max() / ev(),
                           var_anillo(), 0});
      foto(0, T);
      const int pasos = int(std::round(par.t_final / par.dt));
      std::vector<double> Tk = T, Tn(n), b(n);
      for (int paso = 1; paso <= pasos; ++paso)
        {
          const double U0 = U();
          int          it = 0;
          double       cambio = 1;
          Tk = T;
          while (cambio > par.tol_picard)
            {
              if (++it > par.max_picard)
                {
                  motivo_fin = "Picard no convergió en el paso " + std::to_string(paso);
                  return;
                }
              ensamblar(Tk, b);
              resolver(A, b, Tn);
              double dmax = 0, tmax = 0;
              for (int i = 0; i < n; ++i)
                dmax = std::max(dmax, std::abs(Tn[i] - Tk[i])), tmax = std::max(tmax, std::abs(Tn[i]));
              cambio = dmax / tmax;
              if (std::getenv("DEPURAR_PICARD")) std::cerr << "  paso " << paso << " it " << it << " cambio " << cambio << std::endl;
              Tk     = Tn;
            }
          T = Tn;
          const double t = paso * par.dt;
          const bool   valido = potencias(T, Pohm, Pecrh, Pbr, Psol, &donde);
          const double dU = U() - U0, residuo = dU - par.dt * (Pohm + Pecrh - Pbr - Psol);
          historial.push_back({t, U(), Pohm, Pecrh, Pbr, Psol, residuo, maxT() / ev(), lcfs_min() / ev(),
                               lcfs_max() / ev(), var_anillo(), it});
          if (paso % par.cada_foto == 0 || paso == pasos)
            foto(t, T);
          if (!valido)
            {
              motivo_fin = "Estado fuera del intervalo de validez de §5.2 en t = " + std::to_string(t) + " s (" + donde + ")";
              foto(t, T);
              return;
            }
        }
      motivo_fin = "t_final alcanzado";
    }

  private:
    struct DatoQ
    {
      double dV, n, B, bR, bZ, C2B2, S_ecrh;
      std::array<double, 3> phi;
    };
    struct Elemento
    {
      std::array<std::array<double, 2>, 3> g; 
      std::array<DatoQ, 3>                  q;
    };
    struct PuntoRobin
    {
      int    i0, i1;
      double w0, w1, peso; 
    };

    const MallaPlasma           &malla;
    ParametrosTermico            par;
    std::vector<int>             anillo;
    std::unique_ptr<DatosPlasma> datos;
    std::vector<Elemento>        elem;
    std::vector<PuntoRobin>      robin;
    std::vector<double>          masa;
    MatrizCSR                    A;
    double                       H_ref = 0;

    static double ev() { return cte::e / cte::kB; } 
    double interp(const std::vector<double> &Tn, std::size_t k, const DatoQ &Q) const
    {
      const auto &t = malla.tri[k];
      return Q.phi[0] * Tn[t[0]] + Q.phi[1] * Tn[t[1]] + Q.phi[2] * Tn[t[2]];
    }
    double maxT() const { return *std::max_element(T.begin(), T.end()); }
    double lcfs_min() const
    {
      double v = 1e300;
      for (const auto &e : malla.lcfs)
        v = std::min({v, T[e[0]], T[e[1]]});
      return v;
    }
    double lcfs_max() const
    {
      double v = 0;
      for (const auto &e : malla.lcfs)
        v = std::max({v, T[e[0]], T[e[1]]});
      return v;
    }

    double var_anillo() const
    {
      std::map<int, std::pair<double, double>> mm;
      std::map<int, std::pair<double, int>>    media;
      for (std::size_t i = 0; i < T.size(); ++i)
        if (anillo[i] > 0)
          {
            auto it = mm.find(anillo[i]);
            if (it == mm.end())
              mm[anillo[i]] = {T[i], T[i]};
            else
              it->second = {std::min(it->second.first, T[i]), std::max(it->second.second, T[i])};
            media[anillo[i]].first += T[i], ++media[anillo[i]].second;
          }
      double v = 0;
      for (const auto &[k, r] : mm)
        v = std::max(v, (r.second - r.first) / (media[k].first / media[k].second));
      return v;
    }

    void ensamblar(const std::vector<double> &Tk, std::vector<double> &b)
    {
      A.cero();
      std::fill(b.begin(), b.end(), 0.0);
      for (std::size_t k = 0; k < malla.tri.size(); ++k)
        {
          const auto &E = elem[k];
          const auto &t = malla.tri[k];
          for (const auto &Q : E.q)
            {
              const double     Tq = interp(Tk, k, Q);
              const Transporte tr = transporte(Q.n, Tq, Q.B);
              const double     S  = tr.eta_par * Q.C2B2 + Q.S_ecrh - bremsstrahlung(Q.n, Tq);
              const double     dk = std::min(tr.k_par, par.anisotropia_max * tr.k_perp) - tr.k_perp;
              for (int i = 0; i < 3; ++i)
                {
                  const double bgi = Q.bR * E.g[i][0] + Q.bZ * E.g[i][1];
                  b[t[i]] += S * Q.phi[i] * Q.dV;
                  for (int j = 0; j < 3; ++j)
                    {
                      const double bgj = Q.bR * E.g[j][0] + Q.bZ * E.g[j][1];
                      A.sumar(t[i], t[j], (tr.k_perp * (E.g[i][0] * E.g[j][0] + E.g[i][1] * E.g[j][1]) + dk * bgi * bgj) * Q.dV);
                    }
                }
            }
        }
      for (const auto &r : robin)
        {
          A.sumar(r.i0, r.i0, r.peso * r.w0 * r.w0);
          A.sumar(r.i0, r.i1, r.peso * r.w0 * r.w1);
          A.sumar(r.i1, r.i0, r.peso * r.w1 * r.w0);
          A.sumar(r.i1, r.i1, r.peso * r.w1 * r.w1);
        }
      for (std::size_t i = 0; i < T.size(); ++i)
        {
          A.sumar(int(i), int(i), masa[i] / par.dt);
          b[i] += masa[i] / par.dt * T[i];
        }
    }
  };
}
