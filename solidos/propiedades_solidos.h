#pragma once

#include <array>
#include <cmath>
#include <stdexcept>
#include <string>

namespace solidos
{
  constexpr double T_agua = 343.15; 

  enum class Ley
  {
    W,
    Cu,
    CuCrZr,
    Acero
  };

  inline bool es_solido(int id) { return id >= 2 && id <= 7; }

  inline Ley ley_de(int id)
  {
    switch (id)
      {
        case 2: return Ley::Cu;
        case 3:
        case 4:
        case 7: return Ley::CuCrZr;
        case 5: return Ley::W;
        case 6: return Ley::Acero;
        default: throw std::invalid_argument("ID sin propiedades de sólido: " + std::to_string(id));
      }
  }

  inline std::string nombre_material(int id)
  {
    switch (id)
      {
        case 2: return "Cu";
        case 3: return "CuCrZr (blancos)";
        case 4: return "CuCrZr (domo)";
        case 5: return "W";
        case 6: return "acero 316L(N)-IG";
        case 7: return "CuCrZr (primera pared)";
        default: return "ID " + std::to_string(id);
      }
  }

  namespace detalle
  {

    namespace tungsteno
    {
      constexpr double M        = 0.18384; 
      constexpr double T_tramo  = 3080;    
      constexpr double T_fusion = 3695;    

      inline double k(double T)
      {
        return 149.441 + T * (-45.466e-3 + T * (13.193e-6 - 1.484e-9 * T)) + 3.866e6 / (T * T);
      }
      inline double cp(double T)
      {
        if (T <= T_tramo)
          return (21.868372 + T * (8.068661e-3 + T * (-3.756196e-6 + 1.075862e-9 * T)) + 1.406637e4 / (T * T)) / M;
        return (2.022 + 1.315e-2 * T) / M;
      }

      inline double primitiva_bajo(double T)
      {
        return (T * (21.868372 + T * (8.068661e-3 / 2 + T * (-3.756196e-6 / 3 + 1.075862e-9 / 4 * T))) -
                1.406637e4 / T) /
               M;
      }
      inline double primitiva_alto_sin_desplazar(double T) { return T * (2.022 + 1.315e-2 / 2 * T) / M; }
      inline double primitiva(double T)
      {
        if (T <= T_tramo)
          return primitiva_bajo(T);
        return primitiva_alto_sin_desplazar(T) - primitiva_alto_sin_desplazar(T_tramo) + primitiva_bajo(T_tramo);
      }
    } 

    struct FilaAcero
    {
      double T, k, cp; 
    };
    constexpr double C = 273.15;
    constexpr std::array<FilaAcero, 16> acero{{{20 + C, 13.94, 470},  {50 + C, 14.37, 476},  {100 + C, 15.08, 486},
                                               {150 + C, 15.80, 497}, {200 + C, 16.52, 508}, {250 + C, 17.24, 518},
                                               {300 + C, 17.95, 529}, {350 + C, 18.67, 539}, {400 + C, 19.39, 550},
                                               {450 + C, 20.10, 560}, {500 + C, 20.82, 571}, {550 + C, 21.54, 582},
                                               {600 + C, 22.25, 592}, {650 + C, 22.97, 603}, {700 + C, 23.69, 613},
                                               {800 + C, 25.12, 634}}};


    inline double tabla_acero(double T, bool conductividad)
    {
      const auto v = [&](const FilaAcero &f) { return conductividad ? f.k : f.cp; };
      if (T <= acero.front().T)
        return v(acero.front());
      if (T >= acero.back().T)
        return v(acero.back());
      std::size_t i = 1;
      while (T > acero[i].T)
        ++i;
      const double x = (T - acero[i - 1].T) / (acero[i].T - acero[i - 1].T);
      return v(acero[i - 1]) + x * (v(acero[i]) - v(acero[i - 1]));
    }


    inline double primitiva_cp_acero(double T)
    {
      const auto &a = acero;
      if (T <= a.front().T)
        return a.front().cp * (T - a.front().T);
      double s = 0;
      for (std::size_t i = 1; i < a.size(); ++i)
        {
          const double hi = std::min(T, a[i].T), lo = a[i - 1].T;
          if (hi <= lo)
            break;
          const double cp_hi = tabla_acero(hi, false);
          s += 0.5 * (a[i - 1].cp + cp_hi) * (hi - lo);
          if (T <= a[i].T)
            return s;
        }
      return s + a.back().cp * (T - a.back().T);
    }

    inline double primitiva_cp(Ley ley, double T)
    {
      switch (ley)
        {
          case Ley::W:
            return tungsteno::primitiva(T);
          case Ley::Cu: return T * (316 + T * (0.318 / 2 + T * (-3.49e-4 / 3 + T * 1.66e-7 / 4)));
          case Ley::CuCrZr: return 390 * T;
          case Ley::Acero: return primitiva_cp_acero(T);
        }
      return 0;
    }
  } 

  inline double densidad(int id)
  {
    switch (ley_de(id))
      {
        case Ley::W: return 19300;
        case Ley::Cu: return 8960;
        case Ley::CuCrZr: return 8900;
        case Ley::Acero: return 7942.2;
      }
    return 0;
  }


  inline double conductividad(int id, double T)
  {
    switch (ley_de(id))
      {
        case Ley::W: return detalle::tungsteno::k(T);
        case Ley::Cu: return 421 - 0.0685 * T;
        case Ley::CuCrZr: return 387 - 0.128 * T;
        case Ley::Acero: return detalle::tabla_acero(T, true);
      }
    return 0;
  }


  inline double calor_especifico(int id, double T)
  {
    switch (ley_de(id))
      {
        case Ley::W: return detalle::tungsteno::cp(T);
        case Ley::Cu: return 316 + T * (0.318 + T * (-3.49e-4 + T * 1.66e-7));
        case Ley::CuCrZr: return 390;
        case Ley::Acero: return detalle::tabla_acero(T, false);
      }
    return 0;
  }


  inline double energia_especifica(int id, double T)
  {
    const Ley l = ley_de(id);
    return detalle::primitiva_cp(l, T) - detalle::primitiva_cp(l, T_agua);
  }

  struct Intervalo
  {
    double min, max;
    bool   cerrado; 
  };

  inline Intervalo intervalo_validez(int id)
  {
    switch (ley_de(id))
      {
        case Ley::W: return {293, detalle::tungsteno::T_fusion, false}; 
        case Ley::Cu: return {293, 873, false};
        case Ley::CuCrZr: return {293, 927, false};
        case Ley::Acero: return {293.15, 1073.15, true};
      }
    return {0, 0, false};
  }

  inline bool dentro_de_rango(int id, double T)
  {
    const Intervalo v = intervalo_validez(id);
    return v.cerrado ? (T >= v.min && T <= v.max) : (T > v.min && T < v.max);
  }
} 
