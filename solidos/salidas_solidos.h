#pragma once

#include "cargas_solidos.h"
#include "propiedades_solidos.h"

#include <cmath>
#include <iomanip>
#include <map>
#include <ostream>

namespace solidos
{
  struct CadenaExpuesta
  {
    int                 pieza = -1;
    std::vector<int>    nodos;  
    std::vector<double> s;      
  };

  struct HuellaPieza
  {
    double T_max = 0, s_max = 0, R_max = 0, Z_max = 0, ancho = 0; 
  };

  class PerfilesExpuestos
  {
  public:
    PerfilesExpuestos() = default;
    PerfilesExpuestos(const std::vector<CaraExpuesta> &caras, std::size_t n_nodos)
      : area_nodo(n_nodos, 0.0)
    {
      std::map<int, std::vector<std::pair<int, int>>> ady; 
      std::map<int, std::array<double, 2>>             pos;
      for (std::size_t k = 0; k < caras.size(); ++k)
        {
          const auto &c = caras[k];
          const auto  I = c.integral_forma();
          area_nodo[c.a] += I[0], area_nodo[c.b] += I[1];
          area[c.pieza] += c.area();
          ady[c.a].push_back({c.b, int(k)}), ady[c.b].push_back({c.a, int(k)});
          pos[c.a] = {c.Ra, c.Za}, pos[c.b] = {c.Rb, c.Zb};
        }

      std::map<int, bool> usado;
      const auto recorrer = [&](int inicio, int pieza) {
        CadenaExpuesta ch;
        ch.pieza = pieza;
        int prev = -1, a = inicio;
        double s = 0;
        while (true)
          {
            ch.nodos.push_back(a), ch.s.push_back(s);
            usado[a] = true;
            int sig = -1;
            for (const auto &[b, k] : ady[a])
              if (b != prev && !usado[b])
                {
                  sig = b;
                  break;
                }
            if (sig < 0)
              break;
            s += std::hypot(pos[sig][0] - pos[a][0], pos[sig][1] - pos[a][1]);
            prev = a, a = sig;
          }
        cadenas.push_back(std::move(ch));
      };
      std::map<int, int> pieza_nodo;
      for (const auto &c : caras)
        pieza_nodo[c.a] = c.pieza, pieza_nodo[c.b] = c.pieza;
      for (const auto &[a, v] : ady)
        if (v.size() == 1 && !usado[a])
          recorrer(a, pieza_nodo[a]);
      for (const auto &[a, v] : ady)
        if (!usado[a])
          recorrer(a, pieza_nodo[a]);
      R.assign(n_nodos, 0), Z.assign(n_nodos, 0);
      for (const auto &[a, p] : pos)
        R[a] = p[0], Z[a] = p[1];
    }

    std::vector<CadenaExpuesta>  cadenas;
    std::vector<double>          area_nodo; 
    std::array<double, n_piezas> area{};    
    std::vector<double>          R, Z;

    bool vacio() const { return cadenas.empty(); }

   
    std::array<double, n_piezas> media(const std::vector<double> &T) const
    {
      std::array<double, n_piezas> m{};
      for (const auto &ch : cadenas)
        for (const int a : ch.nodos)
          m[ch.pieza] += T[a] * area_nodo[a];
      for (int j = 0; j < n_piezas; ++j)
        m[j] = area[j] > 0 ? m[j] / area[j] : 0;
      return m;
    }


    std::array<HuellaPieza, n_piezas> huellas(const std::vector<double> &T) const
    {
      std::array<HuellaPieza, n_piezas> h{};
      for (auto &x : h)
        x.T_max = -1;
      for (const auto &ch : cadenas)
        {
          std::size_t im = 0;
          for (std::size_t i = 0; i < ch.nodos.size(); ++i)
            if (T[ch.nodos[i]] > T[ch.nodos[im]])
              im = i;
          auto &x = h[ch.pieza];
          if (T[ch.nodos[im]] <= x.T_max)
            continue;
          x.T_max = T[ch.nodos[im]], x.s_max = ch.s[im], x.R_max = R[ch.nodos[im]], x.Z_max = Z[ch.nodos[im]];
          const double mitad = T_agua + 0.5 * (x.T_max - T_agua);
          if (x.T_max - T_agua < 1e-9)
            {
              x.ancho = 0;
              continue;
            }
          const auto borde = [&](int paso) {
            std::size_t i = im;
            while (true)
              {
                const long j = long(i) + paso;
                if (j < 0 || j >= long(ch.nodos.size()))
                  return ch.s[i];
                const double Ti = T[ch.nodos[i]], Tj = T[ch.nodos[j]];
                if (Tj < mitad)
                  return ch.s[i] + (ch.s[j] - ch.s[i]) * (Ti - mitad) / (Ti - Tj);
                i = std::size_t(j);
              }
          };
          x.ancho = borde(+1) - borde(-1);
        }
      return h;
    }


    void escribir(std::ostream &o, double t, const std::vector<double> &T, const std::vector<double> &q_in) const
    {
      o << std::setprecision(10) << "t_s,pieza,s_m,R_m,Z_m,T_K,q_in_MW_m2\n";
      for (const auto &ch : cadenas)
        for (std::size_t i = 0; i < ch.nodos.size(); ++i)
          {
            const int a = ch.nodos[i];
            o << t << ',' << nombres_piezas()[ch.pieza] << ',' << ch.s[i] << ',' << R[a] << ',' << Z[a] << ','
              << T[a] << ',' << (q_in.empty() ? 0.0 : q_in[a] / 1e6) << '\n';
          }
    }
  };
}
