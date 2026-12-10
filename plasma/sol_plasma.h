
#pragma once

#include "campos_plasma.h"

#include <set>

namespace plasma
{

  struct MallaMsh
  {
    std::vector<std::array<double, 2>> xy;
    std::vector<std::array<int, 3>>    tri;
  };
  inline MallaMsh leer_msh_materiales(const std::string &ruta, double escala, const std::set<int> &materiales)
  {
    std::ifstream in(ruta);
    if (!in)
      throw std::runtime_error("No se pudo abrir " + ruta);
    MallaMsh                      m;
    std::vector<std::array<double, 2>> todos;
    std::unordered_map<long, int> indice;
    std::string                   linea;
    std::vector<std::array<int, 3>> crudos;
    while (std::getline(in, linea))
      if (linea.rfind("$Nodes", 0) == 0)
        {
          long n;
          in >> n;
          for (long i = 0; i < n; ++i)
            {
              long   id;
              double x, y, z;
              in >> id >> x >> y >> z;
              indice[id] = int(todos.size());
              todos.push_back({{x * escala, y * escala}});
            }
        }
      else if (linea.rfind("$Elements", 0) == 0)
        {
          long n;
          in >> n;
          std::getline(in, linea);
          for (long i = 0; i < n; ++i)
            {
              std::getline(in, linea);
              std::istringstream s(linea);
              long id, tipo, nt, fisico = -1;
              s >> id >> tipo >> nt;
              for (long k = 0, t; k < nt; ++k)
                {
                  s >> t;
                  if (k == 0)
                    fisico = t;
                }
              if (tipo != 2 || !materiales.count(int(fisico)))
                continue;
              std::array<int, 3> c;
              for (auto &v : c)
                {
                  long k;
                  s >> k;
                  v = indice.at(k);
                }
              crudos.push_back(c);
            }
        }
    std::vector<int> local(todos.size(), -1);
    for (auto c : crudos)
      {
        for (auto &v : c)
          {
            if (local[v] < 0)
              local[v] = int(m.xy.size()), m.xy.push_back(todos[v]);
            v = local[v];
          }
        m.tri.push_back(c);
      }
    return m;
  }


  struct Faceta
  {
    int         receptor; 
    int         arista;  
    double      R0, Z0, R1, Z1, longitud, area, ell0; 
  };
  inline const std::vector<std::string> &nombres_receptores()
  {
    static const std::vector<std::string> n = {"FW", "IVT", "conector_interior", "domo", "conector_exterior", "OVT"};
    return n;
  }
  inline std::vector<Faceta> leer_facetas(const std::string &pared, const std::string &divertor)
  {
    std::vector<Faceta> f;
    auto agregar = [&](const std::vector<std::vector<double>> &v, int a, int b, int receptor) {
      double ell = 0;
      for (int k = a; k < b; ++k) 
        {
          Faceta x{receptor, k, v[k - 1][0], v[k - 1][1], v[k][0], v[k][1], 0, 0, ell};
          x.longitud = std::hypot(x.R1 - x.R0, x.Z1 - x.Z0);
          x.area     = pi * (x.R0 + x.R1) * x.longitud;
          ell += x.longitud;
          f.push_back(x);
        }
    };
    const auto P = leer_csv(pared, 2), D = leer_csv(divertor, 2);
    agregar(P, 1, int(P.size()), 0);
    agregar(D, 1, 17, 1);
    agregar(D, 17, 18, 2);
    agregar(D, 18, 30, 3);
    agregar(D, 30, 31, 4);
    agregar(D, 31, 42, 5);
    if (D.size() != 42)
      throw std::runtime_error("geometria_divertor.csv debe tener 42 vértices");
    return f;
  }

  struct Impacto
  {
    bool        ok = false;
    int         faceta = -1;
    double      R = nanv, Z = nanv, ell = nanv; 
    double      longitud_poloidal = 0;
    std::string motivo;
  };

  class TrazadorSOL
  {
  public:
    std::vector<Faceta> facetas;

    TrazadorSOL(const MallaMsh &m, const std::string &psi_nodos_csv, std::vector<Faceta> f)
      : facetas(std::move(f)), xy(m.xy), tri(m.tri)
    {

      std::map<std::pair<long long, long long>, double> mapa;
      for (const auto &r : leer_csv(psi_nodos_csv, 3))
        mapa[{std::llround(r[0] * 1e8), std::llround(r[1] * 1e8)}] = r[2];
      psi.resize(xy.size());
      for (std::size_t i = 0; i < xy.size(); ++i)
        {
          const auto it = mapa.find({std::llround(xy[i][0] * 1e8), std::llround(xy[i][1] * 1e8)});
          if (it == mapa.end())
            throw std::runtime_error("Nodo sin ψ en psi_nodos.csv: ¿la malla no es la del equilibrio?");
          psi[i] = it->second;
        }

      std::map<std::pair<int, int>, std::pair<int, int>> lados;
      vecino.assign(tri.size(), {{-1, -1, -1}});
      for (std::size_t k = 0; k < tri.size(); ++k)
        for (int i = 0; i < 3; ++i)
          {
            auto  clave = std::minmax(tri[k][i], tri[k][(i + 1) % 3]);
            auto  it    = lados.find(clave);
            if (it == lados.end())
              lados[clave] = {int(k), i};
            else
              {
                vecino[k][i]                               = it->second.first;
                vecino[it->second.first][it->second.second] = int(k);
              }
          }
      for (std::size_t k = 0; k < tri.size(); ++k)
        {
          const auto &t = tri[k];
          const auto [r0, r1] = std::minmax({xy[t[0]][0], xy[t[1]][0], xy[t[2]][0]});
          const auto [z0, z1] = std::minmax({xy[t[0]][1], xy[t[1]][1], xy[t[2]][1]});
          for (int i = caja(r0); i <= caja(r1); ++i)
            for (int j = caja(z0); j <= caja(z1); ++j)
              cajas[clave(i, j)].push_back(int(k));
        }
    }

    int localizar(double R, double Z) const
    {
      const auto it = cajas.find(clave(caja(R), caja(Z)));
      if (it == cajas.end())
        return -1;
      for (int k : it->second)
        {
          double u, w;
          bary(k, R, Z, u, w);
          if (u >= -1e-12 && w >= -1e-12 && u + w <= 1 + 1e-12)
            return k;
        }
      return -1;
    }
    double psi_en(double R, double Z) const
    {
      const int k = localizar(R, Z);
      if (k < 0)
        return nanv;
      double u, w;
      bary(k, R, Z, u, w);
      const auto &t = tri[k];
      return (1 - u - w) * psi[t[0]] + u * psi[t[1]] + w * psi[t[2]];
    }

    std::array<double, 2> grad_en(double R, double Z) const
    {
      const int k = localizar(R, Z);
      if (k < 0)
        return {{nanv, nanv}};
      return grad(k);
    }


    Impacto trazar(double R, double Z, int eps, int max_pasos = 2000000) const
    {
      Impacto     imp;
      int         k = localizar(R, Z);
      if (k < 0)
        {
          imp.motivo = "punto de lanzamiento fuera de la malla";
          return imp;
        }
      int entrada = -1; 
      for (int paso = 0; paso < max_pasos; ++paso)
        {
          const auto g = grad(k);
          double     dR = -eps * g[1], dZ = eps * g[0];
          const double n = std::hypot(dR, dZ);
          if (n == 0)
            {
              imp.motivo = "gradiente nulo (punto crítico)";
              return imp;
            }
          dR /= n, dZ /= n;

          double tmin = std::numeric_limits<double>::infinity();
          int    salida = -1;
          for (int i = 0; i < 3; ++i)
            {
              if (i == entrada)
                continue;
              const auto &a = xy[tri[k][i]], &b = xy[tri[k][(i + 1) % 3]];
              const double eR = b[0] - a[0], eZ = b[1] - a[1];
              const double den = dR * eZ - dZ * eR;
              if (std::abs(den) < 1e-300)
                continue;
              const double t = ((a[0] - R) * eZ - (a[1] - Z) * eR) / den;
              const double u = ((a[0] - R) * dZ - (a[1] - Z) * dR) / den;
              if (t > -1e-14 && u >= -1e-9 && u <= 1 + 1e-9 && t < tmin)
                tmin = t, salida = i;
            }
          if (salida < 0)
            {
              imp.motivo = "sin arista de salida";
              return imp;
            }
          tmin = std::max(tmin, 0.0);
          R += tmin * dR, Z += tmin * dZ;
          imp.longitud_poloidal += tmin;
          const int sig = vecino[k][salida];
          if (sig < 0)
            { 
              imp.ok     = true;
              imp.R      = R;
              imp.Z      = Z;
              imp.faceta = faceta_mas_cercana(R, Z, imp.ell);
              if (imp.faceta < 0)
                imp.ok = false, imp.motivo = "borde sin superficie del modelo";
              return imp;
            }

          const int a = tri[k][salida], b = tri[k][(salida + 1) % 3];
          entrada = -1;
          for (int i = 0; i < 3; ++i)
            if (std::minmax(tri[sig][i], tri[sig][(i + 1) % 3]) == std::minmax(a, b))
              entrada = i;
          k = sig;
        }
      imp.motivo = "demasiados pasos (¿curva cerrada?)";
      return imp;
    }

  private:
    std::vector<std::array<double, 2>> xy;
    std::vector<std::array<int, 3>>    tri;
    std::vector<std::array<int, 3>>    vecino;
    std::vector<double>                psi;
    std::unordered_map<long long, std::vector<int>> cajas;
    static int       caja(double x) { return int(std::floor(x / 0.05)); }
    static long long clave(int i, int j) { return (long long)(i) * 1000003LL + j; }

    void bary(int k, double R, double Z, double &u, double &w) const
    {
      const auto  &t = tri[k];
      const auto  &a = xy[t[0]], &b = xy[t[1]], &c = xy[t[2]];
      const double det = (b[0] - a[0]) * (c[1] - a[1]) - (c[0] - a[0]) * (b[1] - a[1]);
      u = ((R - a[0]) * (c[1] - a[1]) - (c[0] - a[0]) * (Z - a[1])) / det;
      w = ((b[0] - a[0]) * (Z - a[1]) - (R - a[0]) * (b[1] - a[1])) / det;
    }
    std::array<double, 2> grad(int k) const
    {
      const auto  &t = tri[k];
      const auto  &a = xy[t[0]], &b = xy[t[1]], &c = xy[t[2]];
      const double x1 = b[0] - a[0], y1 = b[1] - a[1], x2 = c[0] - a[0], y2 = c[1] - a[1], det = x1 * y2 - x2 * y1;
      const double d1 = psi[t[1]] - psi[t[0]], d2 = psi[t[2]] - psi[t[0]];
      return {{(d1 * y2 - d2 * y1) / det, (x1 * d2 - x2 * d1) / det}};
    }
    int faceta_mas_cercana(double R, double Z, double &ell) const
    {
      int    mejor = -1;
      double dmin  = 1e-6; 
      for (std::size_t f = 0; f < facetas.size(); ++f)
        {
          const auto  &x = facetas[f];
          const double eR = x.R1 - x.R0, eZ = x.Z1 - x.Z0;
          const double t  = std::clamp(((R - x.R0) * eR + (Z - x.Z0) * eZ) / (eR * eR + eZ * eZ), 0.0, 1.0);
          const double d  = std::hypot(R - (x.R0 + t * eR), Z - (x.Z0 + t * eZ));
          if (d < dmin)
            dmin = d, mejor = int(f), ell = x.ell0 + t * x.longitud;
        }
      return mejor;
    }
  };

  struct ParametrosSOL
  {
    double lambda_q = 0.003; 
    int    bandas   = 2400;
    double tramo    = 0.005; 
  };


  struct RepartoSOL
  {
    double R_u0 = nanv, Z_u = nanv, r_max = nanv, F_vac = nanv;
    std::vector<double> fraccion_faceta;       
    std::vector<double> fraccion_receptor;     
    double fraccion_sin_destino = 0;
    std::vector<std::string> motivos_sin_destino;
    
    std::vector<std::vector<double>> huella_fraccion, huella_R; 

    std::array<Impacto, 2> strike;
    std::array<double, 2>  expansion{{nanv, nanv}};
    std::vector<double> r, rho_q; 
    std::array<std::vector<Impacto>, 2> impactos;

    std::array<std::vector<double>, 2> q_puntual;
  };

  inline RepartoSOL repartir_sol(const TrazadorSOL &tr, double psi_b, double R_eje, double Z_eje, double F_vac,
                                 const ParametrosSOL &par)
  {
    RepartoSOL out;
    out.F_vac = F_vac;
    out.Z_u   = Z_eje;

    double a = R_eje, b = R_eje;
    while (tr.localizar(b + 0.01, Z_eje) >= 0 && tr.psi_en(b + 0.01, Z_eje) > psi_b)
      b += 0.01;
    b += 0.01;
    if (!(tr.psi_en(b, Z_eje) <= psi_b))
      throw std::runtime_error("No se encontró el cruce exterior de la LCFS");
    for (int i = 0; i < 100; ++i)
      {
        const double m = 0.5 * (a + b);
        (tr.psi_en(m, Z_eje) > psi_b ? a : b) = m;
      }
    out.R_u0 = 0.5 * (a + b);

    double Rw = out.R_u0;
    while (tr.localizar(Rw + 1e-4, Z_eje) >= 0)
      Rw += 1e-4;
    out.r_max = Rw - out.R_u0;
    const int N = par.bandas;
    const double dr = out.r_max / N;
    std::vector<double> w(N);
    double suma = 0;
    out.r.resize(N);
    for (int k = 0; k < N; ++k)
      {
        const double r = (k + 0.5) * dr, R = out.R_u0 + r;
        const auto   g = tr.grad_en(R, Z_eje);
        const double BR = -g[1] / R, BZ = g[0] / R, Bphi = F_vac / R;
        const double B = std::sqrt(BR * BR + BZ * BZ + Bphi * Bphi);
        w[k] = 2 * pi * R * std::abs(BZ) / B * std::exp(-r / par.lambda_q) * dr;
        suma += w[k];
        out.r[k] = r;
      }
    out.rho_q.resize(N);
    for (int k = 0; k < N; ++k)
      out.rho_q[k] = w[k] / suma / dr;
    const auto &F = tr.facetas;
    out.fraccion_faceta.assign(F.size(), 0.0);
    out.fraccion_receptor.assign(nombres_receptores().size(), 0.0);
    out.huella_fraccion.assign(nombres_receptores().size(), {});
    out.huella_R.assign(nombres_receptores().size(), {});
    std::vector<double> largo_receptor(nombres_receptores().size(), 0.0);
    for (const auto &f : F)
      largo_receptor[f.receptor] = std::max(largo_receptor[f.receptor], f.ell0 + f.longitud);
    for (std::size_t j = 0; j < largo_receptor.size(); ++j)
      {
        const int n = int(std::ceil(largo_receptor[j] / par.tramo));
        out.huella_fraccion[j].assign(n, 0.0);
        out.huella_R[j].assign(n, 0.0);
      }
    for (int s = 0; s < 2; ++s)
      {
        const int eps = s == 0 ? +1 : -1;
        for (int k = 0; k < N; ++k)
          {
            const Impacto imp = tr.trazar(out.R_u0 + out.r[k], Z_eje, eps);
            out.impactos[s].push_back(imp);
            const double frac = 0.5 * w[k] / suma;
            if (!imp.ok)
              {
                out.fraccion_sin_destino += frac;
                if (out.motivos_sin_destino.size() < 10)
                  out.motivos_sin_destino.push_back(imp.motivo + " (r = " + std::to_string(out.r[k]) + " m)");
                continue;
              }
            const auto &f = F[imp.faceta];
            out.fraccion_faceta[imp.faceta] += frac;
            out.fraccion_receptor[f.receptor] += frac;
            const int t = std::min(int(imp.ell / par.tramo), int(out.huella_fraccion[f.receptor].size()) - 1);
            out.huella_fraccion[f.receptor][t] += frac;
          }
        out.strike[s] = out.impactos[s][0];
        const auto &Ip = out.impactos[s];
        out.q_puntual[s].assign(N, nanv);
        for (int k = 0; k < N; ++k)
          {
            const int a0 = std::max(k - 1, 0), a1 = std::min(k + 1, N - 1);
            if (!Ip[a0].ok || !Ip[a1].ok || !Ip[k].ok || F[Ip[a0].faceta].receptor != F[Ip[k].faceta].receptor ||
                F[Ip[a1].faceta].receptor != F[Ip[k].faceta].receptor)
              continue;
            const double dldr = std::abs(Ip[a1].ell - Ip[a0].ell) / (out.r[a1] - out.r[a0]);
            if (dldr > 0)
              out.q_puntual[s][k] = 0.5 * out.rho_q[k] / (2 * pi * Ip[k].R * dldr);
          }

        const auto &I = out.impactos[s];
        if (I[0].ok && I[4].ok && F[I[0].faceta].receptor == F[I[4].faceta].receptor)
          out.expansion[s] = std::abs(I[4].ell - I[0].ell) / (out.r[4] - out.r[0]);
      }

    for (std::size_t j = 0; j < out.huella_R.size(); ++j)
      for (std::size_t t = 0; t < out.huella_R[j].size(); ++t)
        {
          const double ell = (t + 0.5) * par.tramo;
          for (const auto &f : F)
            if (f.receptor == int(j) && ell >= f.ell0 && ell <= f.ell0 + f.longitud)
              {
                out.huella_R[j][t] = f.R0 + (ell - f.ell0) / f.longitud * (f.R1 - f.R0);
                break;
              }
        }
    return out;
  }
} 
