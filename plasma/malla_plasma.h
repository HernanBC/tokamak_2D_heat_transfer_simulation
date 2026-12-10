#pragma once
#include "termico_plasma.h"

namespace plasma
{

  inline MallaPlasma construir_malla_plasma(const std::vector<std::array<double, 2>> &nodos,
                                            const std::vector<std::array<int, 3>> &tri, const std::string &anillos_csv,
                                            std::vector<int> &anillo)
  {
    MallaPlasma m;
    m.nodos = nodos;
    m.tri   = tri;
    std::map<std::pair<long long, long long>, int> clave;
    for (const auto &f : leer_csv(anillos_csv, 4))
      clave[{std::llround(f[0] * 1e8), std::llround(f[1] * 1e8)}] = int(f[2]); 
    anillo.assign(nodos.size(), -1);
    for (std::size_t i = 0; i < nodos.size(); ++i)
      {
        const auto it = clave.find({std::llround(nodos[i][0] * 1e8), std::llround(nodos[i][1] * 1e8)});
        if (it == clave.end())
          throw std::runtime_error("Nodo del plasma sin anillo en " + anillos_csv + ": ¿la malla no es la alineada?");
        anillo[i] = it->second;
      }
    std::map<std::pair<int, int>, int> lados;
    for (const auto &t : tri)
      {
        int al = -1;
        for (int i = 0; i < 3; ++i)
          {
            ++lados[std::minmax(t[i], t[(i + 1) % 3])];
            if (anillo[t[i]] == anillo[t[(i + 1) % 3]] && anillo[t[i]] > 0)
              {
                if (al >= 0)
                  throw std::runtime_error("Triángulo con más de una arista sobre un anillo");
                al = i;
              }
          }
        if (al < 0)
          throw std::runtime_error("Triángulo sin arista sobre un anillo");
        m.arista_alineada.push_back(al);
      }
    for (const auto &[l, k] : lados)
      if (k == 1)
        m.lcfs.push_back({{l.first, l.second}});
    return m;
  }
} 
