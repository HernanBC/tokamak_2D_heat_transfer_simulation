
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

namespace gs
{
  constexpr double mu0  = 1.25663706212e-6;
  constexpr double pi   = 3.14159265358979323846;
  constexpr double nanv = std::numeric_limits<double>::quiet_NaN();

  struct P2
  {
    double r, z;
  };
  inline double distancia(P2 a, P2 b) { return std::hypot(a.r - b.r, a.z - b.z); }
  inline double cruz(double a, double b, double c, double d) { return a * d - b * c; }

  struct Malla
  {
    std::vector<P2>                 nodos;    
    std::vector<std::array<int, 3>> celdas;   
    std::vector<int>                material; 
    std::vector<int>                borde;    
  };

  class ProblemaLineal
  {
  public:
    virtual ~ProblemaLineal() = default;

    virtual void resolver(const std::vector<double> &carga,
                          const std::vector<double> &valores_borde,
                          std::vector<double>       &psi) = 0;
  };


  inline std::vector<std::vector<double>> leer_csv(const std::string &ruta, std::size_t columnas)
  {
    std::ifstream in(ruta);
    if (!in)
      throw std::runtime_error("No se pudo abrir " + ruta);
    std::string linea;
    std::getline(in, linea);
    std::vector<std::vector<double>> filas;
    while (std::getline(in, linea))
      {
        if (linea.find_first_not_of(" \t\r") == std::string::npos)
          continue;
        std::replace(linea.begin(), linea.end(), ',', ' ');
        std::istringstream  s(linea);
        std::vector<double> f(columnas);
        for (auto &v : f)
          if (!(s >> v))
            throw std::runtime_error("Fila inválida en " + ruta);
        filas.push_back(f);
      }
    if (filas.empty())
      throw std::runtime_error("Archivo vacío: " + ruta);
    return filas;
  }


  inline std::vector<double> valores_en_borde(const Malla &malla, const std::string &ruta)
  {
    const auto filas = leer_csv(ruta, 4);
    std::multimap<long long, std::size_t> indice; 
    for (std::size_t i = 0; i < filas.size(); ++i)
      indice.emplace(std::llround(filas[i][1] * 1e9), i);
    std::vector<double> out(malla.borde.size(), nanv);
    std::vector<bool>   usado(filas.size(), false);
    for (std::size_t k = 0; k < malla.borde.size(); ++k)
      {
        const P2 p     = malla.nodos[malla.borde[k]];
        const long long c = std::llround(p.r * 1e9);
        int encontrados = 0;
        for (long long d = c - 2; d <= c + 2; ++d)
          for (auto [it, fin] = indice.equal_range(d); it != fin; ++it)
            {
              const auto &f = filas[it->second];
              if (std::abs(f[1] - p.r) <= 1e-9 && std::abs(f[2] - p.z) <= 1e-9)
                {
                  out[k] = f[3];
                  usado[it->second] = true;
                  ++encontrados;
                }
            }
        if (encontrados != 1)
          throw std::runtime_error(ruta + ": nodo de borde sin correspondencia única en (" +
                                   std::to_string(p.r) + ", " + std::to_string(p.z) + ")");
      }
    if (std::count(usado.begin(), usado.end(), false) != 0)
      throw std::runtime_error(ruta + ": hay filas que no son nodos de borde de la malla");
    return out;
  }


  struct Perfiles
  {
    std::vector<double> s, dpds, ffp;
    double              dpsi_tabla = 0;

    explicit Perfiles(const std::string &ruta)
    {
      const auto f = leer_csv(ruta, 6);
      dpsi_tabla   = f.back()[0] - f.front()[0];
      for (const auto &v : f)
        {
          if (!s.empty() && v[1] <= s.back())
            throw std::runtime_error("psi_norm no creciente en " + ruta);
          s.push_back(v[1]);
          dpds.push_back(v[4] * dpsi_tabla);
          ffp.push_back(v[5]);
        }
      if (s.front() != 0 || s.back() != 1)
        throw std::runtime_error("psi_norm debe ir de 0 a 1 en " + ruta);
    }

    static double interpolar(const std::vector<double> &x, const std::vector<double> &y, double v)
    {
      if (v <= x.front())
        return y.front();
      if (v >= x.back())
        return y.back();
      const auto   hi = std::upper_bound(x.begin(), x.end(), v) - x.begin();
      const auto   lo = hi - 1;
      const double w  = (v - x[lo]) / (x[hi] - x[lo]);
      return y[lo] + w * (y[hi] - y[lo]);
    }
    double dp_ds(double v) const { return interpolar(s, dpds, v); }
    double ffp_forma(double v) const { return interpolar(s, ffp, v); }
  };


  class Localizador
  {
  public:
    std::vector<std::array<P2, 3>> tri;

    void construir()
    {
      cajas.clear();
      for (std::size_t k = 0; k < tri.size(); ++k)
        {
          const auto &t = tri[k];
          const auto [r0, r1] = std::minmax({t[0].r, t[1].r, t[2].r});
          const auto [z0, z1] = std::minmax({t[0].z, t[1].z, t[2].z});
          for (int i = caja(r0); i <= caja(r1); ++i)
            for (int j = caja(z0); j <= caja(z1); ++j)
              cajas[clave(i, j)].push_back(int(k));
        }
    }

    int buscar(double r, double z, double &u, double &w) const
    {
      const auto it = cajas.find(clave(caja(r), caja(z)));
      if (it == cajas.end())
        return -1;
      for (int k : it->second)
        {
          const auto  &t   = tri[k];
          const double det = cruz(t[1].r - t[0].r, t[1].z - t[0].z, t[2].r - t[0].r, t[2].z - t[0].z);
          u = cruz(r - t[0].r, z - t[0].z, t[2].r - t[0].r, t[2].z - t[0].z) / det;
          w = cruz(t[1].r - t[0].r, t[1].z - t[0].z, r - t[0].r, z - t[0].z) / det;
          if (u >= -1e-12 && w >= -1e-12 && u + w <= 1 + 1e-12)
            return k;
        }
      return -1;
    }
    bool contiene(double r, double z) const
    {
      double u, w;
      return buscar(r, z, u, w) >= 0;
    }

  private:
    std::unordered_map<long long, std::vector<int>> cajas;
    static int       caja(double x) { return int(std::floor(x / 0.1)); }
    static long long clave(int i, int j) { return (long long)(i) * 1000003LL + j; }
  };


  struct Zona
  {
    std::vector<int>                celdas;    
    std::vector<int>                nodos;     
    std::vector<std::array<int, 3>> local;     
    std::vector<P2>                 xy, centroide;
    std::vector<double>             area;
    std::vector<int>                nodos_borde, nodos_interiores;
    Localizador                     loc;
    double rmin = 1e30, rmax = -1e30, zmin = 1e30, zmax = -1e30;

    Zona(const Malla &malla, const std::string &region1_csv)
    {
      Localizador region;
      for (const auto &f : leer_csv(region1_csv, 6))
        region.tri.push_back({{P2{f[0], f[1]}, P2{f[2], f[3]}, P2{f[4], f[5]}}});
      region.construir();
      std::vector<char> dentro(malla.nodos.size());
      for (std::size_t i = 0; i < malla.nodos.size(); ++i)
        dentro[i] = region.contiene(malla.nodos[i].r, malla.nodos[i].z);
      std::vector<int> global_a_local(malla.nodos.size(), -1);
      for (std::size_t c = 0; c < malla.celdas.size(); ++c)
        {
          const auto &v = malla.celdas[c];
          if ((malla.material[c] != 1 && malla.material[c] != 8) || !dentro[v[0]] || !dentro[v[1]] || !dentro[v[2]])
            continue;
          celdas.push_back(int(c));
          std::array<int, 3> t;
          for (int i = 0; i < 3; ++i)
            {
              if (global_a_local[v[i]] < 0)
                {
                  global_a_local[v[i]] = int(nodos.size());
                  nodos.push_back(v[i]);
                }
              t[i] = global_a_local[v[i]];
            }
          local.push_back(t);
        }
      if (celdas.empty())
        throw std::runtime_error("Zona de búsqueda vacía");
      for (int g : nodos)
        {
          xy.push_back(malla.nodos[g]);
          rmin = std::min(rmin, xy.back().r);
          rmax = std::max(rmax, xy.back().r);
          zmin = std::min(zmin, xy.back().z);
          zmax = std::max(zmax, xy.back().z);
        }
      std::map<std::pair<int, int>, int> lados;
      for (const auto &t : local)
        {
          const P2 a = xy[t[0]], b = xy[t[1]], c = xy[t[2]];
          centroide.push_back({(a.r + b.r + c.r) / 3, (a.z + b.z + c.z) / 3});
          area.push_back(std::abs(cruz(b.r - a.r, b.z - a.z, c.r - a.r, c.z - a.z)) / 2);
          loc.tri.push_back({{a, b, c}});
          for (int i = 0; i < 3; ++i)
            ++lados[std::minmax(t[i], t[(i + 1) % 3])];
        }
      loc.construir();
      std::vector<char> es_borde(nodos.size(), 0);
      for (const auto &[l, n] : lados)
        if (n == 1)
          es_borde[l.first] = es_borde[l.second] = 1;
      for (std::size_t i = 0; i < nodos.size(); ++i)
        (es_borde[i] ? nodos_borde : nodos_interiores).push_back(int(i));
    }
  };


  struct CampoZona
  {
    const Zona         *zona;
    std::vector<double> v; 

    double operator()(double r, double z) const
    {
      double     u, w;
      const int  k = zona->loc.buscar(r, z, u, w);
      if (k < 0)
        return nanv;
      const auto &t = zona->local[k];
      return v[t[0]] + u * (v[t[1]] - v[t[0]]) + w * (v[t[2]] - v[t[0]]);
    }
  };


  struct Ajuste
  {
    double gr, gz, rr, rz, zz;
    double det() const { return rr * zz - rz * rz; }
  };


  inline Ajuste ajustar(const CampoZona &f, P2 p, double h = 0.02)
  {
    double a[6][7]{};
    for (int i = -2; i <= 2; ++i)
      for (int j = -2; j <= 2; ++j)
        {
          const double val = f(p.r + i * h, p.z + j * h);
          if (!std::isfinite(val))
            continue;
          const double x = i, y = j, b[] = {1, x, y, x * x, x * y, y * y};
          for (int l = 0; l < 6; ++l)
            {
              for (int k = 0; k < 6; ++k)
                a[l][k] += b[l] * b[k];
              a[l][6] += b[l] * val;
            }
        }
    for (int i = 0; i < 6; ++i)
      {
        int piv = i;
        for (int k = i + 1; k < 6; ++k)
          if (std::abs(a[k][i]) > std::abs(a[piv][i]))
            piv = k;
        if (std::abs(a[piv][i]) < 1e-12)
          return {nanv, nanv, nanv, nanv, nanv};
        std::swap(a[i], a[piv]);
        const double d = a[i][i];
        for (int j = i; j < 7; ++j)
          a[i][j] /= d;
        for (int k = 0; k < 6; ++k)
          if (k != i)
            {
              const double m = a[k][i];
              for (int j = i; j < 7; ++j)
                a[k][j] -= m * a[i][j];
            }
      }
    return {a[1][6] / h, a[2][6] / h, 2 * a[3][6] / (h * h), a[4][6] / (h * h), 2 * a[5][6] / (h * h)};
  }


  inline std::optional<P2> newton_critico(const CampoZona &f, P2 x)
  {
    for (int i = 0; i < 12; ++i)
      {
        const auto a = ajustar(f, x);
        if (!std::isfinite(a.det()) || std::abs(a.det()) < 1e-12)
          return std::nullopt;
        double dr = (a.rz * a.gz - a.zz * a.gr) / a.det(), dz = (a.rz * a.gr - a.rr * a.gz) / a.det();
        const double n = std::hypot(dr, dz);
        if (n > 0.1)
          dr *= 0.1 / n, dz *= 0.1 / n;
        x.r += dr;
        x.z += dz;
        if (std::hypot(dr, dz) < 1e-6)
          break;
      }
    if (!std::isfinite(f(x.r, x.z)))
      return std::nullopt;
    return x;
  }

  struct PuntoX
  {
    double r, z, psi;
  };

  struct PuntosCriticos
  {
    P2                  eje;
    double              psi_eje = nanv, psi_borde = nanv;
    std::vector<PuntoX> x;
    PuntoX              contacto{nanv, nanv, nanv};
    bool                desviado = false;
  };

  inline std::vector<PuntoX> buscar_sillas(const CampoZona &f, const Zona &zona, P2 eje)
  {
    constexpr double h  = 0.04;
    const int        nr = int(std::ceil((zona.rmax - zona.rmin) / h));
    const int        nz = int(std::ceil((zona.zmax - zona.zmin) / h));
    std::vector<double> v(std::size_t(nr) * nz), g(v.size(), nanv), det(v.size(), nanv), muestra;
    for (int j = 0; j < nz; ++j)
      for (int i = 0; i < nr; ++i)
        v[std::size_t(j) * nr + i] = f(zona.rmin + i * h, zona.zmin + j * h);
    for (int j = 1; j < nz - 1; ++j)
      for (int i = 1; i < nr - 1; ++i)
        {
          const std::size_t k  = std::size_t(j) * nr + i;
          const double      gr = (v[k + 1] - v[k - 1]) / (2 * h), gz = (v[k + nr] - v[k - nr]) / (2 * h);
          g[k] = gr * gr + gz * gz;
          if (std::isfinite(g[k]))
            muestra.push_back(g[k]);
          const double rr = v[k + 1] - 2 * v[k] + v[k - 1], zz = v[k + nr] - 2 * v[k] + v[k - nr];
          const double rz = (v[k + nr + 1] - v[k + nr - 1] - v[k - nr + 1] + v[k - nr - 1]) / 4;
          det[k] = rr * zz - rz * rz;
        }
    if (muestra.empty())
      throw std::runtime_error("Rejilla sin gradientes");
    std::sort(muestra.begin(), muestra.end());
    const double u = .9 * (muestra.size() - 1);
    const std::size_t lo = std::size_t(std::floor(u)), hi = std::size_t(std::ceil(u));
    const double tipico = std::sqrt(muestra[lo] + (u - lo) * (muestra[hi] - muestra[lo]));
    std::vector<PuntoX> xs;
    for (int j = 2; j < nz - 2; ++j)
      for (int i = 2; i < nr - 2; ++i)
        {
          const std::size_t k = std::size_t(j) * nr + i;
          if (!(det[k] < 0 && std::sqrt(g[k]) < .05 * tipico))
            continue;
          double vecino = std::numeric_limits<double>::infinity();
          for (int a = -1; a <= 1; ++a)
            for (int b = -1; b <= 1; ++b)
              if (a || b)
                {
                  const double gv = g[k + std::ptrdiff_t(a) * nr + b];
                  if (std::isfinite(gv))
                    vecino = std::min(vecino, gv);
                }
          if (g[k] > vecino || !std::isfinite(vecino))
            continue;
          const auto x = newton_critico(f, {zona.rmin + i * h, zona.zmin + j * h});
          if (!x || distancia(*x, eje) < .3)
            continue;
          const auto a = ajustar(f, *x);
          if (!(a.det() < 0 && std::hypot(a.gr, a.gz) <= .01 * tipico))
            continue;
          if (std::none_of(xs.begin(), xs.end(), [&](const PuntoX &q) { return std::hypot(x->r - q.r, x->z - q.z) < .1; }))
            xs.push_back({x->r, x->z, f(x->r, x->z)});
        }
    return xs;
  }

  inline bool lado_nucleo(double z, double xz, double eje_z) { return xz < eje_z ? z > xz : z < xz; }


  inline void elegir_borde(PuntosCriticos &cp, const CampoZona &f, const Zona &zona)
  {
    double mejor = -std::numeric_limits<double>::infinity();
    int    ib    = -1;
    for (int n : zona.nodos_borde)
      {
        bool ok = true;
        for (const auto &x : cp.x)
          ok = ok && lado_nucleo(zona.xy[n].z, x.z, cp.eje.z);
        if (ok && f.v[n] > mejor)
          mejor = f.v[n], ib = n;
      }
    if (ib < 0)
      throw std::runtime_error("Sin contacto admisible con el limitador");
    cp.contacto = {zona.xy[ib].r, zona.xy[ib].z, f.v[ib]};
    const PuntoX *x_activo = nullptr;
    for (const auto &x : cp.x)
      if (x.psi < cp.psi_eje && (!x_activo || x.psi > x_activo->psi))
        x_activo = &x;
    cp.desviado  = x_activo && x_activo->psi > cp.contacto.psi;
    cp.psi_borde = cp.desviado ? x_activo->psi : cp.contacto.psi;
  }

  inline PuntosCriticos puntos_criticos(const CampoZona &f, const Zona &zona)
  {
    PuntosCriticos cp;
    int            imax = -1;
    for (int n : zona.nodos_interiores)
      if (imax < 0 || f.v[n] > f.v[imax])
        imax = n;
    const auto e = newton_critico(f, zona.xy[imax]);
    cp.eje       = e ? *e : zona.xy[imax];
    cp.psi_eje   = f(cp.eje.r, cp.eje.z);
    cp.x         = buscar_sillas(f, zona, cp.eje);
    elegir_borde(cp, f, zona);
    return cp;
  }


  inline double green(P2 x, P2 xp)
  {
    const double m = 4 * x.r * xp.r / ((x.r + xp.r) * (x.r + xp.r) + (x.z - xp.z) * (x.z - xp.z));
    const double k = std::sqrt(m);
    return mu0 * std::sqrt(x.r * xp.r) / (2 * pi * k) * ((2 - m) * std::comp_ellint_1(k) - 2 * std::comp_ellint_2(k));
  }

  class CacheGreen
  {
  public:
    CacheGreen(std::vector<P2> destinos, std::vector<P2> fuentes)
      : dest(std::move(destinos)), fuente(std::move(fuentes)), columna(fuente.size(), -1)
    {}

    std::vector<double> aplicar(const std::vector<double> &corriente)
    {
      std::vector<double> out(dest.size(), 0.0);
      for (std::size_t c = 0; c < fuente.size(); ++c)
        {
          if (corriente[c] == 0)
            continue;
          if (columna[c] < 0)
            {
              columna[c] = int(datos.size() / dest.size());
              for (const auto &d : dest)
                datos.push_back(float(green(d, fuente[c])));
            }
          const float *g = datos.data() + std::size_t(columna[c]) * dest.size();
          for (std::size_t i = 0; i < dest.size(); ++i)
            out[i] += corriente[c] * double(g[i]);
        }
      return out;
    }
    std::size_t columnas() const { return datos.size() / dest.size(); }

  private:
    std::vector<P2>    dest, fuente;
    std::vector<int>   columna;
    std::vector<float> datos;
  };


  struct Parametros
  {
    std::string datos  = "datos";
    std::string salida = "resultados";
    std::string malla  = "";         
    double      ip         = 15.6e6;  
    double      z_objetivo = 0.52;    
    double      relax      = 0.7;     
    double      tol        = 1e-7;
    int         max_iter   = 700;
    double      vs_gain    = 4e-6;    
    double      kp         = 10;      
    bool        seguir_x   = true;
    int         iter_finales = 6;     
  };

  struct Fila
  {
    std::string fase;
    int         it;
    double      cambio, psi_a, psi_b, r_eje, z_eje, delta, i_vs, lambda, psi_x, psi_contacto;
    bool        desviado;
    int         n_x, celdas;
  };

  class Equilibrio
  {
  public:
    const Malla    &malla;
    ProblemaLineal &lineal;
    Parametros      par;
    Perfiles        perfiles;
    Zona            zona;
    CampoZona       campo;
    std::vector<double> psi;            
    std::vector<double> jtor;          
    std::vector<double> s_celda;
    std::vector<char>   en_plasma;
    std::vector<double> flujo_bobinas, flujo_vs, borde_plasma;
    double              i_vs = 0, lambda = 0;
    std::optional<P2>   x_previo;
    int                 x_recuperados = 0;
    std::vector<Fila>   historial;
    PuntosCriticos      cp;
    bool                convergido = false;

    Equilibrio(const Malla &m, ProblemaLineal &l, const Parametros &p)
      : malla(m), lineal(l), par(p), perfiles(p.datos + "/perfiles_magneticos.csv"),
        zona(m, p.datos + "/region1_h5.csv"), campo{&zona, {}},
        cache(destinos_borde(m), zona.centroide)
    {
      flujo_bobinas = valores_en_borde(malla, par.datos + "/flujo_bobinas.csv");
      flujo_vs      = valores_en_borde(malla, par.datos + "/flujo_vs_unitario.csv");
      jtor.assign(zona.celdas.size(), 0.0);
      s_celda.assign(zona.celdas.size(), nanv);
      en_plasma.assign(zona.celdas.size(), 0);
      psi.assign(malla.nodos.size(), 0.0);
      std::cout << "Malla: " << malla.nodos.size() << " nodos, " << malla.celdas.size() << " celdas; zona: "
                << zona.nodos.size() << " nodos, " << zona.celdas.size() << " celdas; borde: "
                << malla.borde.size() << " nodos" << std::endl;
    }

    
    std::vector<double> corriente_inicial() const
    {
      std::vector<double> j(zona.celdas.size(), 0.0);
      double              suma = 0;
      for (std::size_t c = 0; c < j.size(); ++c)
        {
          const double x = std::pow((zona.centroide[c].r - 6.2) / 2.0, 2) +
                           std::pow((zona.centroide[c].z - 0.5) / (1.7 * 2.0), 2);
          j[c] = x < 1 ? 1 - x : 0.0;
          suma += j[c] * zona.area[c];
        }
      for (auto &v : j)
        v *= par.ip / suma;
      return j;
    }

    void fijar_corriente(const std::vector<double> &j)
    {
      jtor = j;
      std::vector<double> corriente(j.size());
      carga.assign(malla.nodos.size(), 0.0);
      for (std::size_t c = 0; c < j.size(); ++c)
        {
          corriente[c] = j[c] * zona.area[c];
          for (int n : malla.celdas[zona.celdas[c]])
            carga[n] += mu0 * corriente[c] / 3; 
        }
      borde_plasma = cache.aplicar(corriente);
    }

    void resolver_lineal()
    {
      std::vector<double> b(malla.borde.size());
      for (std::size_t k = 0; k < b.size(); ++k)
        b[k] = flujo_bobinas[k] + borde_plasma[k] + i_vs * flujo_vs[k];
      lineal.resolver(carga, b, psi);
      campo.v.resize(zona.nodos.size());
      for (std::size_t i = 0; i < zona.nodos.size(); ++i)
        campo.v[i] = psi[zona.nodos[i]];
    }


    void seguir_x(PuntosCriticos &p)
    {
      const PuntoX *abajo = nullptr;
      for (const auto &x : p.x)
        if (x.z < p.eje.z && (!abajo || x.z < abajo->z))
          abajo = &x;
      if (abajo)
        {
          x_previo = P2{abajo->r, abajo->z};
          return;
        }
      if (!par.seguir_x || !x_previo)
        return;
      const auto x = newton_critico(campo, *x_previo);
      if (!x || distancia(*x, *x_previo) > 0.3 || distancia(*x, p.eje) < 0.3)
        return;
      const auto a = ajustar(campo, *x);
      if (!std::isfinite(a.det()) || a.det() >= 0)
        return;
      p.x.push_back({x->r, x->z, campo(x->r, x->z)});
      x_previo = *x;
      ++x_recuperados;
      elegir_borde(p, campo, zona);
    }


    void actualizar_dominio(const PuntosCriticos &p, double shift)
    {
      const double inf = std::numeric_limits<double>::infinity();
      for (std::size_t c = 0; c < zona.celdas.size(); ++c)
        {
          const auto  &t  = zona.local[c];
          const double zc = zona.centroide[c].z + shift;
          double       pc;
          if (shift == 0.0)
            pc = (campo.v[t[0]] + campo.v[t[1]] + campo.v[t[2]]) / 3;
          else
            {
              pc = campo(zona.centroide[c].r, zc);
              if (!std::isfinite(pc))
                pc = p.psi_eje > p.psi_borde ? -inf : inf;
            }
          const double s  = (pc - p.psi_eje) / (p.psi_borde - p.psi_eje);
          bool         in = s >= 0 && s < 1;
          for (const auto &x : p.x)
            if (x.psi >= p.psi_borde - 1e-9 * std::abs(p.psi_eje - p.psi_borde))
              in = in && lado_nucleo(zc, x.z, p.eje.z);
          s_celda[c]   = s;
          en_plasma[c] = in;
        }
    }


    std::vector<double> densidad_corriente(const PuntosCriticos &p)
    {
      const double dpsi = p.psi_borde - p.psi_eje;
      double       sp = 0, sf = 0;
      std::vector<double> jp(zona.celdas.size(), 0.0), jf(zona.celdas.size(), 0.0), j(zona.celdas.size(), 0.0);
      for (std::size_t c = 0; c < j.size(); ++c)
        if (en_plasma[c])
          {
            const double s = std::clamp(s_celda[c], 0.0, 1.0), r = zona.centroide[c].r;
            jp[c] = r * perfiles.dp_ds(s) / dpsi;
            jf[c] = perfiles.ffp_forma(s) / (mu0 * r);
            sp += jp[c] * zona.area[c];
            sf += jf[c] * zona.area[c];
          }
      if (sf == 0)
        throw std::runtime_error("Dominio del plasma vacío");
      lambda = (par.ip - sp) / sf;
      for (std::size_t c = 0; c < j.size(); ++c)
        if (en_plasma[c])
          j[c] = jp[c] + lambda * jf[c];
      return j;
    }

    double cambio_relativo(const std::vector<double> &prev, const PuntosCriticos &p) const
    {
      const double mc = *std::max_element(campo.v.begin(), campo.v.end());
      const double mp = *std::max_element(prev.begin(), prev.end());
      double       c  = 0;
      for (std::size_t i = 0; i < prev.size(); ++i)
        c = std::max(c, std::abs((campo.v[i] - mc) - (prev[i] - mp)));
      return c / std::max(std::abs(p.psi_eje - p.psi_borde), 1e-30);
    }


    bool picard(int max_iter, bool con_control, const std::string &fase)
    {
      std::vector<double> prev   = campo.v;
      double              d_prev = nanv;
      for (int it = 1; it <= max_iter; ++it)
        {
          PuntosCriticos p = puntos_criticos(campo, zona);
          seguir_x(p);
          const double delta = con_control ? p.eje.z - par.z_objetivo : 0.0;
          actualizar_dominio(p, delta);
          const auto jn = densidad_corriente(p);
          std::vector<double> j(jn.size());
          for (std::size_t c = 0; c < j.size(); ++c)
            j[c] = par.relax * jn[c] + (1 - par.relax) * jtor[c];
          if (con_control)
            {
              i_vs -= 0.7 * delta / par.vs_gain;                         
              if (par.kp != 0 && std::isfinite(d_prev))
                i_vs -= par.kp * (delta - d_prev) / par.vs_gain;         
              d_prev = delta;
            }
          fijar_corriente(j);
          resolver_lineal();
          const double cambio = cambio_relativo(prev, p);
          prev                = campo.v;
          double psi_x = nanv;
          for (const auto &x : p.x)
            if (x.psi < p.psi_eje && !(x.psi <= psi_x))
              psi_x = x.psi;
          int n = 0;
          for (char e : en_plasma)
            n += e;
          historial.push_back({fase, it, cambio, p.psi_eje, p.psi_borde, p.eje.r, p.eje.z, delta, i_vs, lambda,
                               psi_x, p.contacto.psi, p.desviado, int(p.x.size()), n});
          if (it % 25 == 0 || it == 1)
            std::cout << fase << " it " << std::setw(4) << it << ": cambio " << std::scientific << std::setprecision(2)
                      << cambio << std::defaultfloat << std::setprecision(6) << ", eje (" << p.eje.r << ", " << p.eje.z
                      << "), δ " << delta << ", I_VS " << i_vs << " A, " << (p.desviado ? "desviado" : "limitado")
                      << std::endl;
          if (cambio < par.tol && it > 2 && (!con_control || std::abs(delta) < 1e-5))
            return true;
        }
      return false;
    }

    void resolver()
    {
      fijar_corriente(corriente_inicial());
      resolver_lineal();
      convergido = picard(par.max_iter, true, "vs");
      picard(par.iter_finales, false, "fin");
      cp = puntos_criticos(campo, zona);
      seguir_x(cp);
      actualizar_dominio(cp, 0.0);
    }

    double corriente_total() const
    {
      double ip = 0;
      for (std::size_t c = 0; c < jtor.size(); ++c)
        ip += jtor[c] * zona.area[c];
      return ip;
    }


    double corriente_perfiles_csv() const
    {
      double ip = 0;
      for (std::size_t c = 0; c < jtor.size(); ++c)
        if (en_plasma[c])
          {
            const double s = std::clamp(s_celda[c], 0.0, 1.0), r = zona.centroide[c].r;
            ip += (r * perfiles.dp_ds(s) / perfiles.dpsi_tabla + perfiles.ffp_forma(s) / (mu0 * r)) * zona.area[c];
          }
      return ip;
    }


    std::pair<P2, double> eje_suavizado(double radio = 0.8) const
    {
      double a[6][7]{};
      for (std::size_t i = 0; i < malla.nodos.size(); ++i)
        {
          const double x = malla.nodos[i].r - cp.eje.r, y = malla.nodos[i].z - cp.eje.z;
          if (std::hypot(x, y) >= radio)
            continue;
          const double b[] = {1, x, y, x * x, x * y, y * y};
          for (int l = 0; l < 6; ++l)
            {
              for (int k = 0; k < 6; ++k)
                a[l][k] += b[l] * b[k];
              a[l][6] += b[l] * psi[i];
            }
        }
      for (int i = 0; i < 6; ++i)
        {
          int piv = i;
          for (int k = i + 1; k < 6; ++k)
            if (std::abs(a[k][i]) > std::abs(a[piv][i]))
              piv = k;
          std::swap(a[i], a[piv]);
          const double d = a[i][i];
          for (int j = i; j < 7; ++j)
            a[i][j] /= d;
          for (int k = 0; k < 6; ++k)
            if (k != i)
              {
                const double m = a[k][i];
                for (int j = i; j < 7; ++j)
                  a[k][j] -= m * a[i][j];
              }
        }
      const double c0 = a[0][6], gr = a[1][6], gz = a[2][6], rr = 2 * a[3][6], rz = a[4][6], zz = 2 * a[5][6];
      const double det = rr * zz - rz * rz;
      const double dr = (rz * gz - zz * gr) / det, dz = (rz * gr - rr * gz) / det;
      return {P2{cp.eje.r + dr, cp.eje.z + dz}, c0 + 0.5 * (gr * dr + gz * dz)};
    }

    void escribir() const
    {
      namespace fs = std::filesystem;
      const fs::path d = par.salida;
      fs::create_directories(d);
      auto abrir = [&](const std::string &n) {
        std::ofstream f(d / n);
        if (!f)
          throw std::runtime_error("No se pudo escribir " + (d / n).string());
        f << std::setprecision(17);
        return f;
      };
      {
        auto f = abrir("historial.csv");
        f << "fase,it,cambio,psi_a,psi_b,R_eje,Z_eje,delta,I_VS,lambda,psi_X,psi_contacto,desviado,n_X,celdas\n";
        for (const auto &h : historial)
          f << h.fase << ',' << h.it << ',' << h.cambio << ',' << h.psi_a << ',' << h.psi_b << ',' << h.r_eje << ','
            << h.z_eje << ',' << h.delta << ',' << h.i_vs << ',' << h.lambda << ',' << h.psi_x << ','
            << h.psi_contacto << ',' << h.desviado << ',' << h.n_x << ',' << h.celdas << '\n';
      }
      {
        auto f = abrir("puntos.csv");
        f << "tipo,R_m,Z_m,psi_Wb_rad\n";
        f << "eje," << cp.eje.r << ',' << cp.eje.z << ',' << cp.psi_eje << '\n';
        for (const auto &x : cp.x)
          f << "X," << x.r << ',' << x.z << ',' << x.psi << '\n';
        f << "contacto," << cp.contacto.r << ',' << cp.contacto.z << ',' << cp.contacto.psi << '\n';
      }
      {
        auto f = abrir("psi_nodos.csv");
        f << "R_m,Z_m,psi_Wb_rad\n";
        for (std::size_t i = 0; i < psi.size(); ++i)
          f << malla.nodos[i].r << ',' << malla.nodos[i].z << ',' << psi[i] << '\n';
      }
      {

        auto f = abrir("zona.dat");
        f << zona.nodos.size() << ' ' << zona.celdas.size() << '\n';
        for (std::size_t i = 0; i < zona.nodos.size(); ++i)
          f << zona.xy[i].r << ' ' << zona.xy[i].z << ' ' << campo.v[i] << '\n';
        for (const auto &t : zona.local)
          f << t[0] << ' ' << t[1] << ' ' << t[2] << '\n';
      }
      {
        auto f = abrir("plasma_celdas.csv");
        f << "celda_zona,R_centroide_m,Z_centroide_m,area_m2,s,interior,J_A_m2\n";
        for (std::size_t c = 0; c < jtor.size(); ++c)
          f << c << ',' << zona.centroide[c].r << ',' << zona.centroide[c].z << ',' << zona.area[c] << ','
            << s_celda[c] << ',' << int(en_plasma[c]) << ',' << jtor[c] << '\n';
      }
      double area = 0, zmin = 1e30;
      int    n    = 0;
      for (std::size_t c = 0; c < jtor.size(); ++c)
        if (en_plasma[c])
          area += zona.area[c], ++n, zmin = std::min(zmin, zona.centroide[c].z);
      const auto [eje_s, psi_s] = eje_suavizado();
      const Fila &u = historial.back();
      const auto vs_hist = std::find_if(historial.rbegin(), historial.rend(), [](const Fila &h) { return h.fase == "vs"; });
      auto f = abrir("diagnostico.json");
      f << "{\n";
      auto par_json = [&](const std::string &k, auto v, bool coma = true) { f << "  \"" << k << "\": " << v << (coma ? ",\n" : "\n"); };
      par_json("convergido", convergido ? "true" : "false");
      par_json("iteraciones_con_control", vs_hist->it);
      par_json("cambio_ultima_con_control", vs_hist->cambio);
      par_json("delta_ultima_con_control_m", vs_hist->delta);
      double cmax_fin = 0;
      bool   fin_desv = true;
      for (const auto &h : historial)
        if (h.fase == "fin")
          cmax_fin = std::max(cmax_fin, h.cambio), fin_desv = fin_desv && h.desviado;
      par_json("cambio_max_iteraciones_finales", cmax_fin);
      par_json("iteraciones_finales_siempre_desviado", fin_desv ? "true" : "false");
      par_json("tipo_frontera", cp.desviado ? "\"desviado\"" : "\"limitado\"");
      par_json("ip_A", corriente_total());
      par_json("ip_perfiles_csv_sin_escalar_A", corriente_perfiles_csv());
      par_json("lambda_ffp", lambda);
      par_json("psi_eje", cp.psi_eje);
      par_json("psi_borde", cp.psi_borde);
      par_json("dpsi", cp.psi_borde - cp.psi_eje);
      par_json("dpsi_referencia_modelo", -14.986926409);
      par_json("R_eje", cp.eje.r);
      par_json("Z_eje", cp.eje.z);
      par_json("R_eje_suavizado", eje_s.r);
      par_json("Z_eje_suavizado", eje_s.z);
      par_json("psi_eje_suavizado", psi_s);
      for (std::size_t i = 0; i < cp.x.size(); ++i)
        f << "  \"punto_X_" << i << "\": [" << cp.x[i].r << ", " << cp.x[i].z << ", " << cp.x[i].psi << "],\n";
      f << "  \"contacto\": [" << cp.contacto.r << ", " << cp.contacto.z << ", " << cp.contacto.psi << "],\n";
      par_json("I_VS_A", i_vs);
      par_json("celdas_plasma", n);
      par_json("area_plasma_m2", area);
      par_json("Z_min_centroides_plasma", zmin);
      par_json("x_recuperados_por_seguimiento", x_recuperados);
      par_json("columnas_cache_green", cache.columnas());
      par_json("vs_gain", par.vs_gain);
      par_json("kp", par.kp);
      par_json("relax", par.relax);
      par_json("z_objetivo", par.z_objetivo);
      par_json("tol", par.tol, false);
      f << "}\n";
      (void)u;
    }

  private:
    CacheGreen          cache;
    std::vector<double> carga;

    static std::vector<P2> destinos_borde(const Malla &m)
    {
      std::vector<P2> d;
      for (int n : m.borde)
        d.push_back(m.nodos[n]);
      return d;
    }
  };


  inline Parametros leer_argumentos(int argc, char **argv)
  {
    Parametros p;
    for (int i = 1; i < argc; ++i)
      {
        const std::string a = argv[i];
        auto valor = [&]() -> std::string {
          if (i + 1 >= argc)
            throw std::runtime_error("Falta el valor de " + a);
          return argv[++i];
        };
        if (a == "--datos") p.datos = valor();
        else if (a == "--salida") p.salida = valor();
        else if (a == "--malla") p.malla = valor();
        else if (a == "--ip") p.ip = std::stod(valor());
        else if (a == "--z-objetivo") p.z_objetivo = std::stod(valor());
        else if (a == "--relax") p.relax = std::stod(valor());
        else if (a == "--tol") p.tol = std::stod(valor());
        else if (a == "--max-iter") p.max_iter = std::stoi(valor());
        else if (a == "--vs-gain") p.vs_gain = std::stod(valor());
        else if (a == "--kp") p.kp = std::stod(valor());
        else if (a == "--sin-seguir-x") p.seguir_x = false;
        else if (a == "--ayuda" || a == "-h")
          {
            std::cout << "Opciones: --datos DIR --salida DIR --malla ARCHIVO.msh --ip A --z-objetivo m --relax r --tol t --max-iter n\n"
                         "          --vs-gain m/A --kp k --sin-seguir-x\n";
            std::exit(0);
          }
        else
          throw std::runtime_error("Opción desconocida: " + a);
      }
    if (p.malla.empty())
      p.malla = p.datos + "/tokamak_malla_gruesa_corregida.msh";
    return p;
  }
} 
