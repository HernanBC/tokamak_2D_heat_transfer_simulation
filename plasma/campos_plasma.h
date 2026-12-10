#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iterator>
#include <iostream>
#include <limits>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

namespace plasma
{
  constexpr double mu0  = 1.25663706212e-6;
  constexpr double kB   = 1.380649e-23;
  constexpr double qe   = 1.602176634e-19;
  constexpr double pi   = 3.14159265358979323846;
  constexpr double nanv = std::numeric_limits<double>::quiet_NaN();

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

  inline double valor_json(const std::string &ruta, const std::string &clave)
  {
    std::ifstream in(ruta);
    if (!in)
      throw std::runtime_error("No se pudo abrir " + ruta);
    const std::string texto((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    const auto p = texto.find("\"" + clave + "\"");
    if (p == std::string::npos)
      throw std::runtime_error("Falta la clave " + clave + " en " + ruta);
    return std::stod(texto.substr(texto.find(':', p) + 1));
  }

  inline double interpolar(const std::vector<double> &x, const std::vector<double> &y, double v)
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


  struct Perfiles
  {
    std::vector<double> s, p, F, pprima, ffprima, sn, n;
    double              dpsi_tabla = 0;

    Perfiles(const std::string &magneticos, const std::string &densidad)
    {
      const auto m = leer_csv(magneticos, 6);
      dpsi_tabla   = m.back()[0] - m.front()[0];
      for (const auto &f : m)
        s.push_back(f[1]), p.push_back(f[2]), F.push_back(f[3]), pprima.push_back(f[4]), ffprima.push_back(f[5]);
      for (const auto &f : leer_csv(densidad, 2))
        sn.push_back(f[0]), n.push_back(f[1]);
      if (s.front() != 0 || s.back() != 1 || sn.front() != 0 || sn.back() != 1)
        throw std::runtime_error("Los perfiles deben cubrir s de 0 a 1");
    }
  };


  class CampoGS
  {
  public:
    explicit CampoGS(const std::string &zona_dat)
    {
      std::ifstream in(zona_dat);
      std::size_t   n, m;
      if (!(in >> n >> m))
        throw std::runtime_error("zona.dat ilegible: " + zona_dat);
      r.resize(n), z.resize(n), psi.resize(n);
      for (std::size_t i = 0; i < n; ++i)
        in >> r[i] >> z[i] >> psi[i];
      tri.resize(m);
      for (auto &t : tri)
        in >> t[0] >> t[1] >> t[2];
      if (!in)
        throw std::runtime_error("zona.dat incompleto: " + zona_dat);

      std::vector<double> peso(n, 0.0);
      gr.assign(n, 0.0), gz.assign(n, 0.0);
      for (const auto &t : tri)
        {
          const double x1 = r[t[1]] - r[t[0]], y1 = z[t[1]] - z[t[0]], x2 = r[t[2]] - r[t[0]], y2 = z[t[2]] - z[t[0]];
          const double det = x1 * y2 - x2 * y1, a = std::abs(det) / 2;
          const double d1 = psi[t[1]] - psi[t[0]], d2 = psi[t[2]] - psi[t[0]];
          const double g_r = (d1 * y2 - d2 * y1) / det, g_z = (x1 * d2 - x2 * d1) / det;
          for (int v : t)
            gr[v] += a * g_r, gz[v] += a * g_z, peso[v] += a;
        }
      for (std::size_t i = 0; i < n; ++i)
        gr[i] /= peso[i], gz[i] /= peso[i];
      for (std::size_t k = 0; k < m; ++k)
        {
          const auto &t = tri[k];
          for (int i = caja(std::min({r[t[0]], r[t[1]], r[t[2]]})); i <= caja(std::max({r[t[0]], r[t[1]], r[t[2]]})); ++i)
            for (int j = caja(std::min({z[t[0]], z[t[1]], z[t[2]]})); j <= caja(std::max({z[t[0]], z[t[1]], z[t[2]]})); ++j)
              cajas[clave(i, j)].push_back(int(k));
        }
    }

    struct Valor
    {
      double psi, dpsi_dr, dpsi_dz;          
      double dpsi_dr_celda, dpsi_dz_celda;   
    };


    bool evaluar(double R, double Z, Valor &v) const
    {
      const auto it = cajas.find(clave(caja(R), caja(Z)));
      if (it == cajas.end())
        return false;
      for (int k : it->second)
        {
          const auto  &t   = tri[k];
          const double x1 = r[t[1]] - r[t[0]], y1 = z[t[1]] - z[t[0]], x2 = r[t[2]] - r[t[0]], y2 = z[t[2]] - z[t[0]];
          const double det = x1 * y2 - x2 * y1;
          const double u   = ((R - r[t[0]]) * y2 - x2 * (Z - z[t[0]])) / det;
          const double w   = (x1 * (Z - z[t[0]]) - (R - r[t[0]]) * y1) / det;
          if (u < -1e-12 || w < -1e-12 || u + w > 1 + 1e-12)
            continue;
          const double l0 = 1 - u - w;
          v.psi     = l0 * psi[t[0]] + u * psi[t[1]] + w * psi[t[2]];
          v.dpsi_dr = l0 * gr[t[0]] + u * gr[t[1]] + w * gr[t[2]];
          v.dpsi_dz = l0 * gz[t[0]] + u * gz[t[1]] + w * gz[t[2]];
          const double d1 = psi[t[1]] - psi[t[0]], d2 = psi[t[2]] - psi[t[0]];
          v.dpsi_dr_celda = (d1 * y2 - d2 * y1) / det;
          v.dpsi_dz_celda = (x1 * d2 - x2 * d1) / det;
          return true;
        }
      return false;
    }

  private:
    std::vector<double>             r, z, psi, gr, gz;
    std::vector<std::array<int, 3>> tri;
    std::unordered_map<long long, std::vector<int>> cajas;
    static int       caja(double x) { return int(std::floor(x / 0.1)); }
    static long long clave(int i, int j) { return (long long)(i) * 1000003LL + j; }
  };


  struct Estado
  {
    double R, Z, psi, s, s_sin_recortar, BR, BZ, Bphi, Bpol, B, n, p, F, T0_K, T0_eV, J;
  };

  class Equilibrio
  {
  public:
    Perfiles            perfiles;
    CampoGS             campo;
    double              psi_a, psi_b, lambda, R_eje, Z_eje;
    std::vector<double> F_eq; 

    Equilibrio(const std::string &dir_equilibrio, const std::string &dir_datos)
      : perfiles(dir_datos + "/perfiles_magneticos.csv", dir_datos + "/perfil_densidad.csv")
      , campo(dir_equilibrio + "/zona.dat")
    {
      const std::string j = dir_equilibrio + "/diagnostico.json";
      psi_a  = valor_json(j, "psi_eje");
      psi_b  = valor_json(j, "psi_borde");
      lambda = valor_json(j, "lambda_ffp");
      R_eje  = valor_json(j, "R_eje");
      Z_eje  = valor_json(j, "Z_eje");

      const auto &S = perfiles.s;
      F_eq.assign(S.size(), 0.0);
      double integral = 0;
      F_eq.back() = perfiles.F.back();
      for (std::size_t k = S.size() - 1; k-- > 0;)
        {
          integral += 0.5 * (perfiles.ffprima[k] + perfiles.ffprima[k + 1]) * (S[k + 1] - S[k]);
          F_eq[k] = std::sqrt(perfiles.F.back() * perfiles.F.back() + 2 * (psi_a - psi_b) * lambda * integral);
        }
    }


    double F(double s) const { return interpolar(perfiles.s, F_eq, std::clamp(s, 0.0, 1.0)); }
    double FFprima(double s) const { return lambda * interpolar(perfiles.s, perfiles.ffprima, std::clamp(s, 0.0, 1.0)); }
    double pprima(double s) const 
    {
      return interpolar(perfiles.s, perfiles.pprima, std::clamp(s, 0.0, 1.0)) * perfiles.dpsi_tabla / (psi_b - psi_a);
    }

    Estado evaluar(double R, double Z) const
    {
      CampoGS::Valor v;
      if (!campo.evaluar(R, Z, v))
        throw std::runtime_error("Punto (" + std::to_string(R) + ", " + std::to_string(Z) +
                                 ") fuera del campo de Grad–Shafranov");
      Estado e;
      e.R = R, e.Z = Z, e.psi = v.psi;
      e.s_sin_recortar = (v.psi - psi_a) / (psi_b - psi_a);
      e.s              = std::clamp(e.s_sin_recortar, 0.0, 1.0);
      const auto &P    = perfiles;
      e.F    = F(e.s);
      e.p    = interpolar(P.s, P.p, e.s);
      e.n    = interpolar(P.sn, P.n, e.s);
      e.BR   = -v.dpsi_dz / R;
      e.BZ   = v.dpsi_dr / R;
      e.Bphi = e.F / R;
      e.Bpol = std::hypot(e.BR, e.BZ);
      e.B    = std::sqrt(e.BR * e.BR + e.BZ * e.BZ + e.Bphi * e.Bphi);
      e.T0_K  = e.p / (2 * e.n * kB);
      e.T0_eV = kB * e.T0_K / qe;
      e.J = R * pprima(e.s) + FFprima(e.s) / (mu0 * R);
      return e;
    }
  };


  struct Integrales
  {
    double area = 0, volumen = 0, energia_J = 0, particulas = 0, corriente_A = 0, flujo_toroidal_Wb = 0;
    double s_max = -1e30, s_min = 1e30;
    double Bpol_dif_max = 0, Bpol_ref = 0; 
    double longitud_lcfs = 0, area_lcfs = 0; 

    void sumar_arista_borde(double R0, double Z0, double R1, double Z1)
    {
      const double l = std::hypot(R1 - R0, Z1 - Z0);
      longitud_lcfs += l;
      area_lcfs += pi * (R0 + R1) * l;
    }

    void sumar(const Estado &e, double peso_area, double Bpol_celda)
    {
      const double dV = 2 * pi * e.R * peso_area;
      area += peso_area;
      volumen += dV;
      energia_J += 1.5 * e.p * dV; 
      particulas += 2 * e.n * dV;  
      corriente_A += e.J * peso_area;
      flujo_toroidal_Wb += e.Bphi * peso_area;
      s_max = std::max(s_max, e.s_sin_recortar);
      s_min = std::min(s_min, e.s_sin_recortar);
      Bpol_dif_max = std::max(Bpol_dif_max, std::abs(e.Bpol - Bpol_celda));
      Bpol_ref     = std::max(Bpol_ref, e.Bpol);
    }
  };


  inline const std::array<std::array<double, 3>, 3> &cuadratura_3()
  {
    static const std::array<std::array<double, 3>, 3> b = {{{{2. / 3, 1. / 6, 1. / 6}},
                                                             {{1. / 6, 2. / 3, 1. / 6}},
                                                             {{1. / 6, 1. / 6, 2. / 3}}}};
    return b;
  }

  inline double bpol_celda(const Equilibrio &eq, double R, double Z)
  {
    CampoGS::Valor v;
    eq.campo.evaluar(R, Z, v);
    return std::hypot(v.dpsi_dr_celda, v.dpsi_dz_celda) / R;
  }


  inline void escribir_nodos(const std::string &ruta, const std::vector<Estado> &nodos, const std::vector<char> &en_lcfs)
  {
    std::ofstream f(ruta);
    if (!f)
      throw std::runtime_error("No se pudo escribir " + ruta);
    f << std::setprecision(12)
      << "R_m,Z_m,psi_Wb_rad,s,BR_T,BZ_T,Bphi_T,B_T,n_m3,p_Pa,F_Tm,T0_K,T0_eV,Jphi_A_m2,en_LCFS\n";
    for (std::size_t i = 0; i < nodos.size(); ++i)
      {
        const auto &e = nodos[i];
        f << e.R << ',' << e.Z << ',' << e.psi << ',' << e.s << ',' << e.BR << ',' << e.BZ << ',' << e.Bphi << ','
          << e.B << ',' << e.n << ',' << e.p << ',' << e.F << ',' << e.T0_K << ',' << e.T0_eV << ',' << e.J << ','
          << int(en_lcfs[i]) << '\n';
      }
  }

  inline void escribir_resumen(const std::string &ruta, const Equilibrio &eq, const Integrales &I,
                               const Estado &en_eje, double T_borde_min, double T_borde_max, std::size_t nodos,
                               std::size_t celdas, std::size_t nodos_borde)
  {
    std::ofstream f(ruta);
    if (!f)
      throw std::runtime_error("No se pudo escribir " + ruta);
    f << std::setprecision(10) << "{\n";
    auto c = [&](const std::string &k, double v, bool coma = true) { f << "  \"" << k << "\": " << v << (coma ? ",\n" : "\n"); };
    c("nodos", double(nodos));
    c("celdas", double(celdas));
    c("nodos_LCFS", double(nodos_borde));
    c("area_m2", I.area);
    c("volumen_m3", I.volumen);
    c("energia_termica_inicial_J", I.energia_J);
    c("particulas_totales", I.particulas);
    c("corriente_equilibrio_A", I.corriente_A);
    c("flujo_toroidal_Wb", I.flujo_toroidal_Wb);
    c("longitud_LCFS_m", I.longitud_lcfs);
    c("area_LCFS_revolucion_m2", I.area_lcfs);
    c("s_min", I.s_min);
    c("s_max", I.s_max);
    c("T0_eje_eV", en_eje.T0_eV);
    c("T0_eje_K", en_eje.T0_K);
    c("n_eje_m3", en_eje.n);
    c("Bphi_eje_T", en_eje.Bphi);
    c("Bpol_eje_T", en_eje.Bpol);
    c("T0_LCFS_min_eV", T_borde_min);
    c("T0_LCFS_max_eV", T_borde_max);
    c("Bpol_max_T", I.Bpol_ref);
    c("Bpol_dif_max_recuperado_vs_celda_T", I.Bpol_dif_max);
    c("R_eje_m", eq.R_eje);
    c("Z_eje_m", eq.Z_eje, false);
    f << "}\n";
  }
} 
