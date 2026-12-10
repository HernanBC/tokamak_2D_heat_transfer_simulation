#pragma once

#include "cargas_solidos.h"
#include "propiedades_solidos.h"
#include "refrigeracion_solidos.h"
#include "salidas_solidos.h"

#include <iomanip>
#include <iostream>
#include <map>
#include <ostream>
#include <sstream>
#include <utility>

namespace solidos
{
  struct NodoSolido
  {
    double R = 0, Z = 0;
    int    pieza = -1;
    std::vector<std::pair<int, double>> peso; 

    double energia(double T) const
    {
      double u = 0;
      for (const auto &[id, w] : peso)
        u += densidad(id) * energia_especifica(id, T) * w;
      return u;
    }
    double capacidad(double T) const
    {
      double c = 0;
      for (const auto &[id, w] : peso)
        c += densidad(id) * calor_especifico(id, T) * w;
      return c;
    }

    double capacidad_cuerda(double T0, double T1) const
    {
      if (std::abs(T1 - T0) < 1e-3)
        return capacidad(0.5 * (T0 + T1));
      return (energia(T1) - energia(T0)) / (T1 - T0);
    }
  };

  class Operador
  {
  public:
    virtual ~Operador() = default;

    virtual void ensamblar(const std::vector<double> &T, const std::vector<CaraFria> &frias,
                           const std::vector<std::array<double, 4>> &M) = 0;

    virtual void resolver(const std::vector<double> &d, const std::vector<double> &b, std::vector<double> &x) = 0;
  };

  struct ParametrosSolidos
  {
    double dt          = 0.05;  
    double t_final     = -1;    
    double t_inicio    = 0;     
    double tol_picard  = 1e-6;  
    int    max_picard  = 40;
  };

  struct Registro
  {
    double t = 0, P_SOL = 0, P_br = 0;
    std::array<double, n_piezas> P_b{}, P_rad{}, U{}, E_in{}, T_max{}, R_max{}, Z_max{};
    std::array<double, n_piezas> P_agua{}, E_agua{};   
    std::array<double, n_tipos_fria> T_w_max{};       

    std::array<double, n_piezas> T_med_vol{}, T_med_exp{}, ancho_huella{}, s_huella{};
    std::array<double, n_tipos_fria> T_med_fria{};
    std::map<int, double> T_med_material;
    double residuo = 0; 
    int    iteraciones = 0;
    std::map<int, double> T_max_material;
  };

  struct FueraDeRango
  {
    bool        ocurrio = false;
    double      t = 0, T = 0, R = 0, Z = 0;
    int         id = 0, pieza = -1;
    bool        agua = false; 
    std::string texto() const
    {
      if (agua)
        {
          std::ostringstream s;
          s << std::setprecision(6) << "En t = " << t << " s, la cara fría del domo llegaría a T_w = " << T
            << " K en (R, Z) = (" << R << ", " << Z << ") m, por encima de T_sat = " << agua::T_sat
            << " K, donde termina la ley h_0(T_w) de §10.3 (no se predice ebullición).";
          return s.str();
        }
      if (ley_de(id) == Ley::W)
        {
          std::ostringstream s;
          s << std::setprecision(6) << "En t = " << t << " s, el W de la pieza " << nombres_piezas()[pieza]
            << " llegaría a T = " << T << " K en (R, Z) = (" << R << ", " << Z << ") m: alcanza la fusión (T_m = "
            << detalle::tungsteno::T_fusion << " K), límite de la ley de §9. El modelo no incluye cambio de fase.";
          return s.str();
        }
      const Intervalo v = intervalo_validez(id);
      std::ostringstream s;
      s << std::setprecision(6) << "En t = " << t << " s, " << nombre_material(id) << " de la pieza "
        << nombres_piezas()[pieza] << " llegaría a T = " << T << " K en (R, Z) = (" << R << ", " << Z
        << ") m, fuera del intervalo de validez " << (v.cerrado ? "[" : "(") << v.min << ", " << v.max
        << (v.cerrado ? "]" : ")") << " K de §9.";
      return s.str();
    }
  };


  struct AvisoSaturacion
  {
    bool   ocurrio = false;
    double t = 0, T = 0, R = 0, Z = 0; 
    int    pieza = -1;
    double T_max = 0, t_max = 0;      
    std::string texto() const
    {
      std::ostringstream s;
      s << std::setprecision(6) << "AVISO: en t = " << t << " s la cara fría de " << nombres_piezas()[pieza]
        << " llegó a T_w = " << T << " K en (R, Z) = (" << R << ", " << Z << ") m, T_sat = " << agua::T_sat
        << " K: §10.2 supone agua monofásica (sin ebullición). Máximo " << T_max << " K en t = " << t_max
        << " s. El cálculo sigue.";
      return s.str();
    }
  };

  class ConduccionSolidos
  {
  public:
    ConduccionSolidos(std::vector<NodoSolido> nodos, Cargas cargas, SerieCargas serie, ParametrosSolidos par,
                      std::vector<CaraFria> frias = {}, const std::vector<CaraExpuesta> &expuestas = {})
      : nodos_(std::move(nodos))
      , cargas_(std::move(cargas))
      , serie_(std::move(serie))
      , par_(par)
      , frias_(std::move(frias))
      , perfiles_(expuestas, nodos_.size())
    {
      if (par_.t_final < 0)
        par_.t_final = serie_.t_final();
      if (par_.t_final > serie_.t_final() + 1e-9)
        throw std::runtime_error("t_final pasa del final de la serie de cargas de la pieza 4");
      if (par_.t_inicio < serie_.t.front() - 1e-12 || par_.t_inicio >= par_.t_final)
        throw std::runtime_error("t_inicio debe estar en la serie de cargas y antes de t_final");
      t = par_.t_inicio;
      T.assign(nodos_.size(), T_agua);
      M_.assign(frias_.size(), {});
      for (std::size_t e = 0; e < frias_.size(); ++e)
        M_[e] = frias_[e].matriz(T_agua, T_agua);
      Registro r = registro(0, 0);
      historial.push_back(r);
    }

    std::vector<double> T; 
    double              t = 0;
    std::vector<Registro> historial;
    FueraDeRango          fuera;
    AvisoSaturacion       aviso_saturacion;
    double                T_w_max_blancos = 0; 
    const ParametrosSolidos &parametros() const { return par_; }
    const std::vector<NodoSolido> &nodos() const { return nodos_; }
    const Cargas &cargas() const { return cargas_; }
    const std::vector<CaraFria> &frias() const { return frias_; }
    const PerfilesExpuestos     &perfiles() const { return perfiles_; }


    std::vector<double> q_in_nodal() const
    {
      const auto &r = historial.back();
      std::vector<double> q(nodos_.size(), 0.0);
      if (!perfiles_.vacio())
        for (std::size_t a = 0; a < q.size(); ++a)
          if (perfiles_.area_nodo[a] > 0)
            q[a] = (r.P_SOL * cargas_.F_SOL[a] + r.P_br * cargas_.F_rad[a]) / perfiles_.area_nodo[a];
      return q;
    }

    void escribir_huella(std::ostream &o) const { perfiles_.escribir(o, t, T, q_in_nodal()); }
    bool terminado() const { return fuera.ocurrio || t >= par_.t_final - 1e-9; }


    bool avanzar(Operador &op)
    {
      const double dt = std::min(par_.dt, par_.t_final - t), t1 = t + dt;
      const auto   P = serie_.en(t1);
      const std::size_t n = nodos_.size();
      std::vector<double> F(n), d(n), b(n), Tit = T, Tnuevo = T;
      for (std::size_t a = 0; a < n; ++a)
        F[a] = P[0] * cargas_.F_SOL[a] + P[1] * cargas_.F_rad[a];
      int k = 0;
      for (double cambio = 1e300; cambio > par_.tol_picard; ++k)
        {
          if (k == par_.max_picard)
            throw std::runtime_error("Picard no convergió en t = " + std::to_string(t1) + " s (cambio " +
                                     std::to_string(cambio) + " K)");
          for (std::size_t a = 0; a < n; ++a)
            {
              d[a] = nodos_[a].capacidad_cuerda(T[a], Tit[a]) / dt;
              b[a] = d[a] * T[a] + F[a];
            }

          for (std::size_t e = 0; e < frias_.size(); ++e)
            {
              const auto &c = frias_[e];
              M_[e]         = c.matriz(Tit[c.a], Tit[c.b]);
              b[c.a] += (M_[e][0] + M_[e][1]) * agua::T_f;
              b[c.b] += (M_[e][2] + M_[e][3]) * agua::T_f;
            }
          op.ensamblar(Tit, frias_, M_);
          op.resolver(d, b, Tnuevo);
          cambio = 0;
          for (std::size_t a = 0; a < n; ++a)
            cambio = std::max(cambio, std::abs(Tnuevo[a] - Tit[a]));
          Tit = Tnuevo;
        }

      double exceso = 0;
      for (std::size_t a = 0; a < n; ++a)
        for (const auto &[id, w] : nodos_[a].peso)
          if (!dentro_de_rango(id, Tit[a]))
            {
              const Intervalo v = intervalo_validez(id);
              const double    e = std::max(Tit[a] - v.max, v.min - Tit[a]);
              if (!fuera.ocurrio || e > exceso)
                fuera = {true, t1, Tit[a], nodos_[a].R, nodos_[a].Z, id, nodos_[a].pieza}, exceso = e;
            }

      if (!fuera.ocurrio)
        for (const auto &c : frias_)
          if (c.tipo == TipoFria::domo)
            for (const int a : {c.a, c.b})
              if (Tit[a] >= agua::T_sat && (!fuera.ocurrio || Tit[a] - agua::T_sat > exceso))
                {
                  fuera = {true, t1, Tit[a], nodos_[a].R, nodos_[a].Z, 4, nodos_[a].pieza, true};
                  exceso = Tit[a] - agua::T_sat;
                }
      if (fuera.ocurrio)
        return false;

      for (const auto &c : frias_)
        if (c.tipo == TipoFria::blanco_IVT || c.tipo == TipoFria::blanco_OVT)
          for (const int a : {c.a, c.b})
            {
              T_w_max_blancos = std::max(T_w_max_blancos, Tit[a]);
              if (Tit[a] >= agua::T_sat && !aviso_saturacion.ocurrio)
                aviso_saturacion = {true, t1, Tit[a], nodos_[a].R, nodos_[a].Z, nodos_[a].pieza, Tit[a], t1};
            }
      if (aviso_saturacion.ocurrio && T_w_max_blancos > aviso_saturacion.T_max)
        aviso_saturacion.T_max = T_w_max_blancos, aviso_saturacion.t_max = t1;
      T = Tit;
      t = t1;
      historial.push_back(registro(dt, k));
      return true;
    }


    std::array<double, n_piezas> potencia_agua(const std::vector<double> &Tn) const
    {
      std::array<double, n_piezas> P{};
      for (std::size_t e = 0; e < frias_.size(); ++e)
        {
          const auto &c = frias_[e];
          const auto &M = M_[e];
          P[c.pieza] += (M[0] + M[2]) * (Tn[c.a] - agua::T_f) + (M[1] + M[3]) * (Tn[c.b] - agua::T_f);
        }
      return P;
    }


    std::array<double, n_piezas> energia(const std::vector<double> &Tn) const
    {
      std::array<double, n_piezas> U{};
      for (std::size_t a = 0; a < nodos_.size(); ++a)
        U[nodos_[a].pieza] += nodos_[a].energia(Tn[a]);
      return U;
    }

    void escribir_historial(std::ostream &o) const
    {
      const auto &N = nombres_piezas();
      o << std::setprecision(10) << "t_s,P_SOL_W,P_br_W";
      for (const auto &x : {"Pb", "Prad", "Pagua", "U", "Ein", "Eagua", "Tmax"})
        for (const auto &p : N)
          o << ',' << x << '_' << p
            << (std::string(x) == "U" || std::string(x) == "Ein" || std::string(x) == "Eagua" ? "_J" :
                std::string(x) == "Tmax"                                                    ? "_K" : "_W");
      for (const auto &x : nombres_tipos_fria())
        o << ",Tw_max_" << x << "_K";
      for (const auto &x : {"Tmed_vol", "Tmed_exp", "ancho_huella", "s_huella"})
        for (const auto &p : N)
          o << ',' << x << '_' << p << (std::string(x)[0] == 'T' ? "_K" : "_m");
      for (const auto &x : nombres_tipos_fria())
        o << ",Tmed_" << x << "_K";
      for (const auto &[id, Tm] : historial.front().T_med_material)
        o << ",Tmed_id" << id << "_K";
      for (const auto &[id, Tm] : historial.front().T_max_material)
        o << ",Tmax_id" << id << "_K";
      o << ",residuo_J,iter_picard\n";
      for (const auto &r : historial)
        {
          o << r.t << ',' << r.P_SOL << ',' << r.P_br;
          for (const auto *v : {&r.P_b, &r.P_rad, &r.P_agua, &r.U, &r.E_in, &r.E_agua, &r.T_max})
            for (const double x : *v)
              o << ',' << x;
          for (const double x : r.T_w_max)
            o << ',' << x;
          for (const auto *v : {&r.T_med_vol, &r.T_med_exp, &r.ancho_huella, &r.s_huella})
            for (const double x : *v)
              o << ',' << x;
          for (const double x : r.T_med_fria)
            o << ',' << x;
          for (const auto &[id, Tm] : r.T_med_material)
            o << ',' << Tm;
          for (const auto &[id, Tm] : r.T_max_material)
            o << ',' << Tm;
          o << ',' << r.residuo << ',' << r.iteraciones << '\n';
        }
    }

  private:
    std::vector<NodoSolido> nodos_;
    Cargas                  cargas_;
    SerieCargas             serie_;
    ParametrosSolidos       par_;
    std::vector<CaraFria>   frias_;
    std::vector<std::array<double, 4>> M_; 
    PerfilesExpuestos                  perfiles_;

    Registro registro(double dt, int iter) const
    {
      Registro r;
      r.t = t;
      const auto P = serie_.en(t);
      r.P_SOL = P[0], r.P_br = P[1];
      for (int j = 0; j < n_piezas; ++j)
        {
          r.P_b[j]   = P[0] * cargas_.f_SOL[j];
          r.P_rad[j] = P[1] * cargas_.f_rad[j];
          r.T_max[j] = -1;
        }
      r.U = energia(T);
      r.P_agua = potencia_agua(T);
      r.iteraciones = iter;
      r.T_w_max.fill(0);

      {
        std::array<double, n_piezas> V{};
        std::map<int, double>        Vm;
        for (std::size_t a = 0; a < nodos_.size(); ++a)
          for (const auto &[id, w] : nodos_[a].peso)
            {
              r.T_med_vol[nodos_[a].pieza] += T[a] * w, V[nodos_[a].pieza] += w;
              r.T_med_material[id] += T[a] * w, Vm[id] += w;
            }
        for (int j = 0; j < n_piezas; ++j)
          r.T_med_vol[j] = V[j] > 0 ? r.T_med_vol[j] / V[j] : 0;
        for (auto &[id, x] : r.T_med_material)
          x /= Vm[id];
        std::array<double, n_tipos_fria> A{};
        for (const auto &c : frias_)
          {
            const double l = c.longitud();
            r.T_med_fria[int(c.tipo)] += 2 * pi * l * ((2 * c.Ra + c.Rb) * T[c.a] + (c.Ra + 2 * c.Rb) * T[c.b]) / 6;
            A[int(c.tipo)] += pi * (c.Ra + c.Rb) * l;
          }
        for (int k = 0; k < n_tipos_fria; ++k)
          r.T_med_fria[k] = A[k] > 0 ? r.T_med_fria[k] / A[k] : 0;
        if (!perfiles_.vacio())
          {
            r.T_med_exp = perfiles_.media(T);
            const auto h = perfiles_.huellas(T);
            for (int j = 0; j < n_piezas; ++j)
              r.ancho_huella[j] = h[j].ancho, r.s_huella[j] = h[j].s_max;
          }
      }
      for (const auto &c : frias_)
        for (const int a : {c.a, c.b})
          r.T_w_max[int(c.tipo)] = std::max(r.T_w_max[int(c.tipo)], T[a]);
      if (!historial.empty())
        {
          const Registro &prev = historial.back();
          for (int j = 0; j < n_piezas; ++j)
            {
              r.E_in[j]   = prev.E_in[j] + dt * (r.P_b[j] + r.P_rad[j]);
              r.E_agua[j] = prev.E_agua[j] + dt * r.P_agua[j];
              r.residuo   = std::max(r.residuo, std::abs((r.U[j] - prev.U[j]) -
                                                         dt * (r.P_b[j] + r.P_rad[j] - r.P_agua[j])));
            }
        }
      for (std::size_t a = 0; a < nodos_.size(); ++a)
        {
          const int j = nodos_[a].pieza;
          if (T[a] > r.T_max[j])
            r.T_max[j] = T[a], r.R_max[j] = nodos_[a].R, r.Z_max[j] = nodos_[a].Z;
          for (const auto &[id, w] : nodos_[a].peso)
            {
              auto it = r.T_max_material.find(id);
              if (it == r.T_max_material.end())
                r.T_max_material[id] = T[a];
              else
                it->second = std::max(it->second, T[a]);
            }
        }
      return r;
    }
  };
} 
