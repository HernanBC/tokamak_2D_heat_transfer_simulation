#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <limits>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace solidos
{
  constexpr double pi = 3.14159265358979323846;


  constexpr int n_piezas = 4;
  inline const std::array<std::string, n_piezas> &nombres_piezas()
  {
    static const std::array<std::string, n_piezas> n{{"FW", "IVT", "domo", "OVT"}};
    return n;
  }
  inline int pieza_de_receptor(const std::string &r)
  {
    const auto &n = nombres_piezas();
    for (int j = 0; j < n_piezas; ++j)
      if (n[j] == r)
        return j;
    return -1; 
  }


  struct CaraExpuesta
  {
    int    a, b;
    double Ra, Za, Rb, Zb;
    int    pieza;
    double longitud() const { return std::hypot(Rb - Ra, Zb - Za); }
    double area() const { return pi * (Ra + Rb) * longitud(); }

    std::array<double, 2> integral_forma() const
    {
      const double l = longitud();
      return {{2 * pi * l * (2 * Ra + Rb) / 6, 2 * pi * l * (Ra + 2 * Rb) / 6}};
    }
  };


  struct TablaCSV
  {
    std::vector<std::string>              columnas;
    std::vector<std::vector<std::string>> filas;
    int col(const std::string &c) const
    {
      for (std::size_t i = 0; i < columnas.size(); ++i)
        if (columnas[i] == c)
          return int(i);
      throw std::runtime_error("Falta la columna " + c);
    }
  };
  inline TablaCSV leer_tabla(const std::string &ruta)
  {
    std::ifstream in(ruta);
    if (!in)
      throw std::runtime_error("No se pudo abrir " + ruta);
    TablaCSV    t;
    std::string linea;
    const auto  partir = [](const std::string &l) {
      std::vector<std::string> v;
      std::stringstream        s(l);
      std::string              c;
      while (std::getline(s, c, ','))
        {
          if (!c.empty() && c.back() == '\r')
            c.pop_back();
          v.push_back(c);
        }
      return v;
    };
    std::getline(in, linea);
    t.columnas = partir(linea);
    while (std::getline(in, linea))
      if (!linea.empty())
        t.filas.push_back(partir(linea));
    return t;
  }

  struct SerieCargas
  {
    std::vector<double> t, P_SOL, P_br;
    double t_final() const { return t.back(); }
    std::array<double, 2> en(double tt) const
    {
      if (tt < t.front() - 1e-12 || tt > t.back() + 1e-9)
        throw std::runtime_error("t = " + std::to_string(tt) + " s fuera de la serie de cargas [" +
                                 std::to_string(t.front()) + ", " + std::to_string(t.back()) + "] s");
      if (tt >= t.back())
        return {{P_SOL.back(), P_br.back()}};
      const std::size_t i = std::max<std::size_t>(
        1, std::size_t(std::upper_bound(t.begin(), t.end(), tt) - t.begin()));
      const double x = (tt - t[i - 1]) / (t[i] - t[i - 1]);
      return {{P_SOL[i - 1] + x * (P_SOL[i] - P_SOL[i - 1]), P_br[i - 1] + x * (P_br[i] - P_br[i - 1])}};
    }
  };
  inline SerieCargas leer_serie(const std::string &ruta)
  {
    const TablaCSV T = leer_tabla(ruta);
    const int      ct = T.col("t_s"), cs = T.col("P_SOL_W"), cb = T.col("P_br_W");
    SerieCargas    s;
    for (const auto &f : T.filas)
      {
        s.t.push_back(std::stod(f[ct]));
        s.P_SOL.push_back(std::stod(f[cs]));
        s.P_br.push_back(std::stod(f[cb]));
      }
    if (s.t.size() < 2)
      throw std::runtime_error("Serie de cargas vacía en " + ruta);
    return s;
  }

  enum class ModoSOL
  {
    impactos,
    facetas
  };

  struct Cargas
  {
    std::vector<double> F_SOL, F_rad;          
    std::array<double, n_piezas> f_SOL{}, f_rad{}; 
    double f_SOL_otros = 0, f_rad_otros = 0;   
    double area_rad = 0;                       
    std::array<double, n_piezas> area_malla{}; 
    double distancia_max = 0;                  
    int    impactos = 0;
  };


  inline std::pair<double, double> proyectar(const CaraExpuesta &c, double R, double Z)
  {
    const double dx = c.Rb - c.Ra, dz = c.Zb - c.Za, l2 = dx * dx + dz * dz;
    double       s  = ((R - c.Ra) * dx + (Z - c.Za) * dz) / l2;
    s               = std::clamp(s, 0.0, 1.0);
    return {std::hypot(c.Ra + s * dx - R, c.Za + s * dz - Z), s};
  }


  inline Cargas construir_cargas(const std::vector<CaraExpuesta> &caras, std::size_t n_nodos,
                                 const std::string &dir_sol, ModoSOL modo)
  {
    Cargas c;
    c.F_SOL.assign(n_nodos, 0.0);
    c.F_rad.assign(n_nodos, 0.0);
    for (const auto &e : caras)
      c.area_malla[e.pieza] += e.area();


    const TablaCSV TF = leer_tabla(dir_sol + "/facetas.csv");
    const int      cR0 = TF.col("R0_m"), cZ0 = TF.col("Z0_m"), cR1 = TF.col("R1_m"), cZ1 = TF.col("Z1_m"),
              cA = TF.col("area_m2"), cf = TF.col("fraccion_P_SOL"), cr = TF.col("receptor");
    struct Faceta
    {
      CaraExpuesta g;
      double       area, frac;
      int          pieza;
    };
    std::vector<Faceta> facetas;
    for (const auto &f : TF.filas)
      {
        Faceta x;
        x.g     = {-1, -1, std::stod(f[cR0]), std::stod(f[cZ0]), std::stod(f[cR1]), std::stod(f[cZ1]), -1};
        x.area  = std::stod(f[cA]);
        x.frac  = std::stod(f[cf]);
        x.pieza = pieza_de_receptor(f[cr]);
        c.area_rad += x.area;
        facetas.push_back(x);
      }


    for (const auto &e : caras)
      {
        const auto I = e.integral_forma();
        c.F_rad[e.a] += I[0] / c.area_rad;
        c.F_rad[e.b] += I[1] / c.area_rad;
      }

    if (modo == ModoSOL::impactos)
      {
        const TablaCSV TB = leer_tabla(dir_sol + "/bandas.csv");
        const int      crr = TB.col("r_m"), crho = TB.col("rho_q_1_m"), cok = TB.col("ok"),
                  crec = TB.col("receptor"), cRR = TB.col("R_m"), cZZ = TB.col("Z_m"), cse = TB.col("sentido");

        std::vector<double> r;
        for (const auto &f : TB.filas)
          if (f[cse] == TB.filas.front()[cse])
            r.push_back(std::stod(f[crr]));
        if (r.size() < 2)
          throw std::runtime_error("bandas.csv necesita al menos dos bandas");
        const double dr = (r.back() - r.front()) / double(r.size() - 1);
        double       total = 0;
        for (const auto &f : TB.filas)
          total += 0.5 * std::stod(f[crho]) * dr;
        for (const auto &f : TB.filas)
          {
            const double w = 0.5 * std::stod(f[crho]) * dr / total; 
            const int    j = f[cok] == "1" ? pieza_de_receptor(f[crec]) : -1;
            if (j < 0)
              {
                c.f_SOL_otros += w;
                continue;
              }
            const double R = std::stod(f[cRR]), Z = std::stod(f[cZZ]);
            double       dmin = std::numeric_limits<double>::max(), smin = 0;
            const CaraExpuesta *mejor = nullptr;
            for (const auto &e : caras)
              if (e.pieza == j)
                {
                  const auto [d, s] = proyectar(e, R, Z);
                  if (d < dmin)
                    dmin = d, smin = s, mejor = &e;
                }
            if (!mejor)
              throw std::runtime_error("La pieza " + nombres_piezas()[j] + " no tiene caras expuestas");
            c.distancia_max = std::max(c.distancia_max, dmin);
            c.F_SOL[mejor->a] += w * (1 - smin);
            c.F_SOL[mejor->b] += w * smin;
            ++c.impactos;
          }
      }
    else
      {

        std::vector<double> area_E(facetas.size(), 0.0);
        std::vector<int>    faceta_de(caras.size(), -1);
        for (std::size_t i = 0; i < caras.size(); ++i)
          {
            const auto  &e = caras[i];
            const double Rm = 0.5 * (e.Ra + e.Rb), Zm = 0.5 * (e.Za + e.Zb);
            double       dmin = std::numeric_limits<double>::max();
            for (std::size_t k = 0; k < facetas.size(); ++k)
              if (facetas[k].pieza == e.pieza)
                {
                  const double d = proyectar(facetas[k].g, Rm, Zm).first;
                  if (d < dmin)
                    dmin = d, faceta_de[i] = int(k);
                }
            if (faceta_de[i] < 0)
              throw std::runtime_error("Cara expuesta sin faceta en la pieza " + nombres_piezas()[e.pieza]);
            c.distancia_max = std::max(c.distancia_max, dmin);
            area_E[faceta_de[i]] += e.area();
          }
        for (std::size_t i = 0; i < caras.size(); ++i)
          {
            const auto  &e = caras[i];
            const int    k = faceta_de[i];
            const auto   I = e.integral_forma();
            const double q = facetas[k].frac / area_E[k];
            c.F_SOL[e.a] += q * I[0];
            c.F_SOL[e.b] += q * I[1];
          }
        for (std::size_t k = 0; k < facetas.size(); ++k)
          if (facetas[k].pieza < 0)
            c.f_SOL_otros += facetas[k].frac;
          else if (area_E[k] == 0 && facetas[k].frac > 0)
            throw std::runtime_error("Faceta " + std::to_string(k) + " con carga y sin caras de malla");
      }


    std::vector<int> pieza_nodo(n_nodos, -1);
    for (const auto &e : caras)
      pieza_nodo[e.a] = pieza_nodo[e.b] = e.pieza;
    for (std::size_t a = 0; a < n_nodos; ++a)
      if (pieza_nodo[a] >= 0)
        {
          c.f_SOL[pieza_nodo[a]] += c.F_SOL[a];
          c.f_rad[pieza_nodo[a]] += c.F_rad[a];
        }
    double suma = 0;
    for (const double f : c.f_rad)
      suma += f;
    c.f_rad_otros = 1 - suma;
    return c;
  }
} 
