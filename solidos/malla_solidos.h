#pragma once

#include "cargas_solidos.h"

#include <map>
#include <set>

namespace solidos
{
  struct MallaSolidos
  {
    std::vector<std::array<double, 2>> xy;          
    std::vector<int>                   pieza_vertice;
    std::vector<std::array<int, 3>>    tri;         
    std::vector<int>                   material;
    std::vector<int>                   pieza_celda;
    std::vector<std::array<int, 2>>    expuestas;   
    std::array<int, n_piezas>          celdas{}, vertices{};
    int                                vertices_duplicados = 0;
  };

  inline MallaSolidos extraer_solidos(const std::vector<std::array<double, 2>> &xy,
                                      const std::vector<std::array<int, 3>> &tri, const std::vector<int> &mat)
  {
    const std::size_t nc = tri.size();
   
    std::map<std::pair<int, int>, std::vector<int>> lados;
    for (std::size_t c = 0; c < nc; ++c)
      for (int i = 0; i < 3; ++i)
        lados[std::minmax(tri[c][i], tri[c][(i + 1) % 3])].push_back(int(c));
    const auto vecina = [&](int c, int i) {
      const auto &v = lados.at(std::minmax(tri[c][i], tri[c][(i + 1) % 3]));
      for (const int o : v)
        if (o != c)
          return o;
      return -1;
    };


    std::vector<int> comp(nc, -1);
    std::vector<std::vector<int>> grupos;
    for (std::size_t c0 = 0; c0 < nc; ++c0)
      if (es_solido(mat[c0]) && comp[c0] < 0)
        {
          std::vector<int> g{int(c0)};
          comp[c0] = int(grupos.size());
          for (std::size_t k = 0; k < g.size(); ++k)
            for (int i = 0; i < 3; ++i)
              {
                const int o = vecina(g[k], i);
                if (o >= 0 && es_solido(mat[o]) && comp[o] < 0)
                  comp[o] = comp[c0], g.push_back(o);
              }
          grupos.push_back(std::move(g));
        }


    std::vector<int> pieza_grupo(grupos.size(), -1);
    std::vector<std::pair<double, int>> blancos;
    for (std::size_t g = 0; g < grupos.size(); ++g)
      {
        std::set<int> m;
        double        Rm = 0;
        for (const int c : grupos[g])
          {
            m.insert(mat[c]);
            for (const int v : tri[c])
              Rm += xy[v][0];
          }
        Rm /= 3.0 * grupos[g].size();
        if (m == std::set<int>{2, 5, 6, 7})
          pieza_grupo[g] = 0;
        else if (m == std::set<int>{2, 4, 5})
          pieza_grupo[g] = 2;
        else if (m == std::set<int>{2, 3, 5})
          blancos.push_back({Rm, int(g)});
        else
          throw std::runtime_error("Grupo de materiales sólidos inesperado");
      }
    if (blancos.size() != 2)
      throw std::runtime_error("Se esperaban dos blancos (IVT y OVT)");
    std::sort(blancos.begin(), blancos.end());
    pieza_grupo[blancos[0].second] = 1;
    pieza_grupo[blancos[1].second] = 3;
    std::array<int, n_piezas> cuenta{};
    for (const int p : pieza_grupo)
      ++cuenta[p];
    for (const int k : cuenta)
      if (k != 1)
        throw std::runtime_error("No se identificaron las cuatro piezas (FW, IVT, domo, OVT)");


    MallaSolidos s;
    std::map<std::pair<int, int>, int> nuevo; 
    std::map<int, std::set<int>>       piezas_de_vertice;
    for (std::size_t c = 0; c < nc; ++c)
      if (es_solido(mat[c]))
        {
          const int p = pieza_grupo[comp[c]];
          std::array<int, 3> t;
          for (int i = 0; i < 3; ++i)
            {
              const int v = tri[c][i];
              piezas_de_vertice[v].insert(p);
              const auto [it, insertado] = nuevo.emplace(std::make_pair(v, p), int(s.xy.size()));
              if (insertado)
                {
                  s.xy.push_back(xy[v]);
                  s.pieza_vertice.push_back(p);
                  ++s.vertices[p];
                }
              t[i] = it->second;
            }
          for (int i = 0; i < 3; ++i)
            {
              const int o = vecina(int(c), i);
              if (o >= 0 && !es_solido(mat[o]))
                {
                  if (mat[c] != 5)
                    throw std::runtime_error("Cara expuesta fuera del tungsteno");
                  s.expuestas.push_back({{t[i], t[(i + 1) % 3]}});
                }
            }

          const auto  &A = s.xy[t[0]], &B = s.xy[t[1]], &C = s.xy[t[2]];
          const double det = (B[0] - A[0]) * (C[1] - A[1]) - (C[0] - A[0]) * (B[1] - A[1]);
          if (det < 0)
            std::swap(t[1], t[2]);
          s.tri.push_back(t);
          s.material.push_back(mat[c]);
          s.pieza_celda.push_back(p);
          ++s.celdas[p];
        }
    for (const auto &[v, ps] : piezas_de_vertice)
      if (ps.size() > 1)
        ++s.vertices_duplicados;
    return s;
  }
} 
