#pragma once

#include "propiedades_solidos.h"
#include "malla_solidos.h"

#include <algorithm>

#include <cmath>
#include <iomanip>
#include <sstream>

namespace solidos
{
  namespace agua
  {

    constexpr double T_f   = 343.15;      
    constexpr double rho   = 979.488;     
    constexpr double cp    = 4179.64;     
    constexpr double mu    = 4.04568e-4;  
    constexpr double k     = 0.661824;    
    constexpr double T_sat = 523.508;     

    inline double Re(double v, double D) { return rho * v * D / mu; }
    inline double Pr() { return mu * cp / k; }
    inline double Nu_base(double v, double D) { return 0.023 * std::pow(Re(v, D), 0.8) * std::pow(Pr(), 0.4); }
    
    inline double h_dittus_boelter(double v, double D) { return k * Nu_base(v, D) / D; }

  
    constexpr double D_frontal = 0.010, v_frontal = 1.4;
    constexpr double D_posterior = 0.022, v_posterior = 0.7;
    inline double h_canal_frontal() { return h_dittus_boelter(v_frontal, D_frontal); }
    inline double h_canal_posterior() { return h_dittus_boelter(v_posterior, D_posterior); }


    constexpr double D_i = 0.012, Y = 2, b_exp = 0.028, v_IVT = 10.4, v_OVT = 8.4;
    inline double h_mojado_cinta(double v) { return k * Nu_base(v, D_i) * 2.26 * std::pow(Y, -0.248) / D_i; }
    inline double h_A_cinta(double v) { return pi * D_i / b_exp * h_mojado_cinta(v); }


    constexpr double a_diente = 0.004, b_diente = 0.003, P_diente = 0.0071;
    inline double h0_domo(double T_w)
    {
      if (T_w < T_f)
        return 21000;
      return 21000 + 3500 * (T_w - T_f) / (T_sat - T_f);
    }
    inline double h_A_domo(double T_w)
    {
      const double h0  = h0_domo(T_w);
      const double L_c = a_diente + b_diente / 2;
      const double m_f = std::sqrt(2 * h0 / (conductividad(4, T_w) * b_diente));
      const double eta = std::tanh(m_f * L_c) / (m_f * L_c);
      return h0 * (P_diente - b_diente + eta * (b_diente + 2 * a_diente)) / P_diente;
    }
  } 


  enum class TipoFria
  {
    canal_frontal = 0, 
    canal_posterior,   
    blanco_IVT,
    domo,
    blanco_OVT
  };
  constexpr int n_tipos_fria = 5;
  inline const std::array<std::string, n_tipos_fria> &nombres_tipos_fria()
  {
    static const std::array<std::string, n_tipos_fria> n{
      {"canal_frontal_FW", "canal_posterior_FW", "cara_fria_IVT", "cara_fria_domo", "cara_fria_OVT"}};
    return n;
  }
  inline bool es_divertor(TipoFria t) { return t == TipoFria::blanco_IVT || t == TipoFria::domo || t == TipoFria::blanco_OVT; }


  struct TramoFrio
  {
    int                   pieza;
    std::array<double, 2> C0, C1, H0, H1;
    double L_f() const { return std::hypot(C1[0] - C0[0], C1[1] - C0[1]); }
    double L_h() const { return std::hypot(H1[0] - H0[0], H1[1] - H0[1]); }

    std::pair<double, double> proyectar(double R, double Z) const
    {
      const double dx = C1[0] - C0[0], dz = C1[1] - C0[1], L2 = dx * dx + dz * dz;
      const double xi = ((R - C0[0]) * dx + (Z - C0[1]) * dz) / L2;
      const double xc = std::clamp(xi, 0.0, 1.0);
      return {xi, std::hypot(R - C0[0] - xc * dx, Z - C0[1] - xc * dz)};
    }
  };


  struct CaraFria
  {
    int      a, b;
    double   Ra, Za, Rb, Zb;
    int      pieza;
    TipoFria tipo;
    double   xi_a = 0, xi_b = 0, Rh0 = 0, Rh1 = 0, razon_L = 1; 

    double longitud() const { return std::hypot(Rb - Ra, Zb - Za); }

    double coeficiente(double T_w) const
    {
      switch (tipo)
        {
          case TipoFria::canal_frontal: return agua::h_canal_frontal();
          case TipoFria::canal_posterior: return agua::h_canal_posterior();
          case TipoFria::blanco_IVT: return agua::h_A_cinta(agua::v_IVT);
          case TipoFria::blanco_OVT: return agua::h_A_cinta(agua::v_OVT);
          case TipoFria::domo: return agua::h_A_domo(T_w);
        }
      return 0;
    }
    double peso(double lambda) const
    {
      if (!es_divertor(tipo))
        return 2 * pi * (Ra + lambda * (Rb - Ra)) * longitud();
      const double xi = xi_a + lambda * (xi_b - xi_a);
      return 2 * pi * (Rh0 + xi * (Rh1 - Rh0)) * razon_L * longitud();
    }

    double J_A(double lambda) const
    {
      if (!es_divertor(tipo))
        return 1;
      const double xi = xi_a + lambda * (xi_b - xi_a);
      return (Ra + lambda * (Rb - Ra)) / ((Rh0 + xi * (Rh1 - Rh0)) * razon_L);
    }


    std::array<double, 4> matriz(double Ta, double Tb) const
    {
      static const double g[2] = {0.5 - 0.5 / std::sqrt(3.0), 0.5 + 0.5 / std::sqrt(3.0)};
      std::array<double, 4> M{};
      for (const double l : g)
        {
          const double Na = 1 - l, Nb = l, Tw = Na * Ta + Nb * Tb;
          const double s  = 0.5 * coeficiente(Tw) * peso(l);
          M[0] += s * Na * Na, M[1] += s * Na * Nb, M[2] += s * Nb * Na, M[3] += s * Nb * Nb;
        }
      return M;
    }

    double area_equivalente() const
    {
      static const double g[2] = {0.5 - 0.5 / std::sqrt(3.0), 0.5 + 0.5 / std::sqrt(3.0)};
      return 0.5 * (peso(g[0]) + peso(g[1]));
    }
  };

  struct GeometriaFria
  {
    std::vector<TramoFrio>          tramos;    
    std::vector<std::array<int, 2>> aristas;    
    std::vector<TipoFria>           tipos;
    std::array<int, n_piezas>       huecos{};   
    std::array<int, n_tipos_fria>   n_aristas{};
  };

  namespace detalle
  {
    inline double giro_grados(const std::array<double, 2> &p, const std::array<double, 2> &q,
                              const std::array<double, 2> &r)
    {
      const double a = std::atan2(q[1] - p[1], q[0] - p[0]), b = std::atan2(r[1] - q[1], r[0] - q[0]);
      double       d = b - a;
      while (d > pi)
        d -= 2 * pi;
      while (d < -pi)
        d += 2 * pi;
      return d * 180 / pi;
    }

    inline std::vector<std::pair<int, double>> esquinas(const std::vector<std::array<double, 2>> &p, double umbral)
    {
      std::vector<std::pair<int, double>> e;
      for (std::size_t i = 1; i + 1 < p.size(); ++i)
        {
          const double g = giro_grados(p[i - 1], p[i], p[i + 1]);
          if (std::abs(g) > umbral)
            e.push_back({int(i), g});
        }
      return e;
    }
  } 

  inline GeometriaFria identificar_caras_frias(const MallaSolidos &m)
  {

    std::map<std::pair<int, int>, std::vector<int>> lados;
    for (std::size_t c = 0; c < m.tri.size(); ++c)
      for (int i = 0; i < 3; ++i)
        lados[std::minmax(m.tri[c][i], m.tri[c][(i + 1) % 3])].push_back(int(c));
    std::set<std::pair<int, int>> expuesta;
    for (const auto &e : m.expuestas)
      expuesta.insert(std::minmax(e[0], e[1]));

    struct Borde
    {
      int a, b, material;
      bool exp;
    };
    std::array<std::map<int, Borde>, n_piezas> siguiente; 
    for (const auto &[k, cs] : lados)
      if (cs.size() == 1)
        {
          const int c = cs[0];
          const auto &t = m.tri[c];
          int a = k.first, b = k.second;
          for (int i = 0; i < 3; ++i)
            if (t[i] == b && t[(i + 1) % 3] == a)
              std::swap(a, b);
          if (!siguiente[m.pieza_celda[c]].emplace(a, Borde{a, b, m.material[c], expuesta.count(k) > 0}).second)
            throw std::runtime_error("Borde de sólido no simple (vértice con dos aristas salientes)");
        }

    GeometriaFria g;
    for (int p = 0; p < n_piezas; ++p)
      {

        std::vector<std::vector<Borde>> lazos;
        std::set<int>                   visto;
        for (const auto &[a0, e0] : siguiente[p])
          if (!visto.count(a0))
            {
              std::vector<Borde> l;
              for (int a = a0; !visto.count(a);)
                {
                  visto.insert(a);
                  const Borde &e = siguiente[p].at(a);
                  l.push_back(e);
                  a = e.b;
                }
              lazos.push_back(std::move(l));
            }
        int exterior = -1;
        for (std::size_t i = 0; i < lazos.size(); ++i)
          for (const auto &e : lazos[i])
            if (e.exp)
              {
                if (exterior >= 0 && exterior != int(i))
                  throw std::runtime_error("Caras expuestas en más de un lazo de la pieza " + nombres_piezas()[p]);
                exterior = int(i);
              }
        if (exterior < 0)
          throw std::runtime_error("Pieza sin cara expuesta");

        if (p == 0)
          {

            for (std::size_t i = 0; i < lazos.size(); ++i)
              if (int(i) != exterior)
                {
                  const int mat = lazos[i].front().material;
                  for (const auto &e : lazos[i])
                    if (e.material != mat)
                      throw std::runtime_error("Canal de la FW que toca dos materiales");
                  if (mat != 7 && mat != 6)
                    throw std::runtime_error("Canal de la FW fuera del CuCrZr y del acero");
                  const TipoFria t = mat == 7 ? TipoFria::canal_frontal : TipoFria::canal_posterior;
                  for (const auto &e : lazos[i])
                    g.aristas.push_back({{e.a, e.b}}), g.tipos.push_back(t), ++g.n_aristas[int(t)];
                  ++g.huecos[p];
                }
            continue;
          }

        if (lazos.size() != 1)
          throw std::runtime_error("El divertor no debería tener huecos");
        const auto &L = lazos[0];
        const int   mat_frio = p == 2 ? 4 : 3;
        const int   n = int(L.size());
        const auto racha = [&](auto pred) {
          int i0 = -1;
          for (int i = 0; i < n; ++i)
            if (pred(L[i]) && !pred(L[(i + n - 1) % n]))
              {
                if (i0 >= 0)
                  throw std::runtime_error("Racha de borde partida en la pieza " + nombres_piezas()[p]);
                i0 = i;
              }
          if (i0 < 0)
            throw std::runtime_error("No se encontró la racha de borde en la pieza " + nombres_piezas()[p]);
          std::vector<Borde> r;
          for (int i = i0; pred(L[i % n]); ++i)
            r.push_back(L[i % n]);
          return r;
        };
        const auto exp  = racha([](const Borde &e) { return e.exp; });
        const auto fria = racha([&](const Borde &e) { return e.material == mat_frio && !e.exp; });
        const auto puntos = [&](const std::vector<Borde> &r) {
          std::vector<std::array<double, 2>> v{m.xy[r.front().a]};
          for (const auto &e : r)
            v.push_back(m.xy[e.b]);
          return v;
        };
        const auto Ph = puntos(exp), Pf = puntos(fria);
        const auto Eh = detalle::esquinas(Ph, 0.05), Ef = detalle::esquinas(Pf, 0.05);

        if (Ef.size() != Eh.size() + 2 || std::abs(std::abs(Ef.front().second) - 90) > 5 ||
            std::abs(std::abs(Ef.back().second) - 90) > 5)
          throw std::runtime_error("La cara fría de " + nombres_piezas()[p] +
                                   " no tiene las esquinas esperadas frente a la cara expuesta");
        const std::size_t ne = Eh.size();
        for (std::size_t i = 0; i < ne; ++i)
          if (std::abs(Ef[i + 1].second + Eh[ne - 1 - i].second) > 0.5)
            throw std::runtime_error("Las esquinas de la cara fría y la expuesta no se corresponden en " +
                                     nombres_piezas()[p]);

        std::vector<int> cf{Ef.front().first}, ch{0};
        for (std::size_t i = 0; i < ne; ++i)
          cf.push_back(Ef[i + 1].first), ch.push_back(Eh[i].first);
        cf.push_back(Ef.back().first), ch.push_back(int(Ph.size()) - 1);
        for (std::size_t i = 0; i + 1 < cf.size(); ++i)
          {

            const std::size_t k = ne - i;
            g.tramos.push_back({p, Pf[cf[i]], Pf[cf[i + 1]], Ph[ch[k + 1]], Ph[ch[k]]});
          }
        const TipoFria t = p == 1 ? TipoFria::blanco_IVT : p == 2 ? TipoFria::domo : TipoFria::blanco_OVT;
        for (int i = cf.front(); i < cf.back(); ++i)
          g.aristas.push_back({{fria[i].a, fria[i].b}}), g.tipos.push_back(t), ++g.n_aristas[int(t)];
      }
    return g;
  }


  inline void emparejar(CaraFria &c, const std::vector<TramoFrio> &tramos)
  {
    if (!es_divertor(c.tipo))
      return;
    const double Rm = 0.5 * (c.Ra + c.Rb), Zm = 0.5 * (c.Za + c.Zb);
    const TramoFrio *mejor = nullptr;
    double           d_min = 1e300;
    for (const auto &t : tramos)
      if (t.pieza == c.pieza)
        {
          const auto [xi, d] = t.proyectar(Rm, Zm);
          if (d < d_min)
            d_min = d, mejor = &t;
        }
    if (!mejor || d_min > 1e-7)
      throw std::runtime_error("Arista fría fuera de los tramos de su pieza");
    c.xi_a    = mejor->proyectar(c.Ra, c.Za).first;
    c.xi_b    = mejor->proyectar(c.Rb, c.Zb).first;
    c.Rh0     = mejor->H0[0];
    c.Rh1     = mejor->H1[0];
    c.razon_L = mejor->L_h() / mejor->L_f();
  }


  inline std::string resumen_coeficientes()
  {
    std::ostringstream s;
    s << std::fixed << std::setprecision(1) << "Agua (§10): Pr = " << std::setprecision(4) << agua::Pr()
      << std::setprecision(1) << "; canal delantero Re = " << agua::Re(agua::v_frontal, agua::D_frontal)
      << ", h = " << agua::h_canal_frontal() << "; canal posterior Re = "
      << agua::Re(agua::v_posterior, agua::D_posterior) << ", h = " << agua::h_canal_posterior()
      << "; IVT h_mojado = " << agua::h_mojado_cinta(agua::v_IVT) << ", h_A = " << agua::h_A_cinta(agua::v_IVT)
      << "; OVT h_mojado = " << agua::h_mojado_cinta(agua::v_OVT) << ", h_A = " << agua::h_A_cinta(agua::v_OVT)
      << "; domo h_A(T_f) = " << agua::h_A_domo(agua::T_f) << ", h_A(T_sat⁻) = " << agua::h_A_domo(agua::T_sat - 1e-9)
      << " W/(m² K)";
    return s.str();
  }
} 
