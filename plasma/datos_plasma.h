
#pragma once

#include "campos_plasma.h"

#include <numeric>

namespace plasma
{
  struct PuntoCuad
  {
    double R, Z, w; 
  };
  struct Arista
  {
    double R0, Z0, R1, Z1; 
  };

  struct ParametrosDatos
  {
    int    capas  = 60;
    double P_ecrh = 20e6; 
    double rho0   = 0.4;
    double sigma  = 0.1;
    double q_ref  = 18e6 / 557.0; 
  };

  class DatosPlasma
  {
  public:
 
    std::vector<double> s, V, Phi, rho, B2, F, Fp, pp, C, JB;
   
    double I_g = 0, S0 = 0;

    double R_u0 = nanv, D_u = nanv, grad_medio = nanv, A_c = 0, longitud = 0, gc_min = nanv, gc_max = nanv;
    std::vector<double> gc_arista_q; 
    ParametrosDatos par;

    DatosPlasma(const Equilibrio &eq, const std::vector<PuntoCuad> &qp, const std::vector<Arista> &lcfs,
                ParametrosDatos p = {})
      : par(p), equilibrio(eq)
    {
      superficies(qp);
      ecrh(qp);
      robin(lcfs);
    }

    double C_de_s(double v) const { return interpolar(s, C, std::clamp(v, 0.0, 1.0)); }
    double rho_de_s(double v) const { return interpolar(s, rho, std::clamp(v, 0.0, 1.0)); }
    double g_ecrh(double v) const
    {
      const double x = rho_de_s(v) - par.rho0;
      return std::exp(-x * x / (2 * par.sigma * par.sigma));
    }
    double S_ecrh(double v) const { return S0 * g_ecrh(v); }


    double grad_psi(double R, double Z) const
    {
      CampoGS::Valor v;
      if (!equilibrio.campo.evaluar(R, Z, v))
        throw std::runtime_error("Punto de Γ_c fuera del campo");
      return std::hypot(v.dpsi_dr, v.dpsi_dz);
    }
    double g_c(double R, double Z) const { return grad_psi(R, Z) / grad_medio; }


    double potencia_ecrh(const std::vector<PuntoCuad> &puntos) const
    {
      double P = 0;
      for (const auto &q : puntos)
        P += S_ecrh(equilibrio.evaluar(q.R, q.Z).s) * 2 * pi * q.R * q.w;
      return P;
    }

  private:
    const Equilibrio &equilibrio;

    static double extrapolar(double x0, double y0, double x1, double y1, double x)
    {
      return y0 + (y1 - y0) * (x - x0) / (x1 - x0);
    }

    void superficies(const std::vector<PuntoCuad> &qp)
    {
      const std::size_t n = qp.size();
      std::vector<double> sq(n), dv(n), b2(n), bphi_w(n);
      for (std::size_t i = 0; i < n; ++i)
        {
          const Estado e = equilibrio.evaluar(qp[i].R, qp[i].Z);
          sq[i]     = e.s;
          dv[i]     = 2 * pi * qp[i].R * qp[i].w;
          b2[i]     = e.B * e.B;
          bphi_w[i] = e.Bphi * qp[i].w;
        }

      std::vector<std::size_t> orden(n);
      std::iota(orden.begin(), orden.end(), 0);
      std::sort(orden.begin(), orden.end(), [&](std::size_t a, std::size_t b) { return sq[a] < sq[b]; });
      const int    N     = par.capas;
      const double Vtot  = std::accumulate(dv.begin(), dv.end(), 0.0);
      std::vector<int> capa(n);
      std::vector<double> bordes(N + 1, 0.0), Vc(N, 0), B2c(N, 0), Phic(N, 0);
      double acum = 0;
      int    k    = 0;
      bordes[0] = 0.0, bordes[N] = 1.0;
      for (std::size_t j = 0; j < n; ++j)
        {
          const std::size_t i = orden[j];
          while (k < N - 1 && acum >= Vtot * (k + 1) / N)
            bordes[++k] = sq[i];
          capa[i] = k;
          acum += dv[i];
        }
      for (std::size_t i = 0; i < n; ++i)
        {
          Vc[capa[i]] += dv[i];
          B2c[capa[i]] += b2[i] * dv[i];
          Phic[capa[i]] += bphi_w[i];
        }
      std::vector<double> smid(N), b2mid(N);
      for (int c = 0; c < N; ++c)
        {
          if (Vc[c] <= 0)
            throw std::runtime_error("Capa de superficies vacía: reducir el número de capas");
          smid[c]  = 0.5 * (bordes[c] + bordes[c + 1]);
          b2mid[c] = B2c[c] / Vc[c];
        }
      s = bordes;
      V.assign(N + 1, 0.0), Phi.assign(N + 1, 0.0);
      for (int c = 0; c < N; ++c)
        V[c + 1] = V[c] + Vc[c], Phi[c + 1] = Phi[c] + Phic[c];
      rho.resize(N + 1);
      for (int c = 0; c <= N; ++c)
        rho[c] = std::sqrt(Phi[c] / Phi[N]);

      B2.resize(N + 1);
      for (int c = 1; c < N; ++c)
        B2[c] = interpolar(smid, b2mid, s[c]);
      B2[0] = extrapolar(smid[0], b2mid[0], smid[1], b2mid[1], 0.0);
      B2[N] = extrapolar(smid[N - 2], b2mid[N - 2], smid[N - 1], b2mid[N - 1], 1.0);
      F.resize(N + 1), Fp.resize(N + 1), pp.resize(N + 1), C.resize(N + 1), JB.resize(N + 1);
      for (int c = 0; c <= N; ++c)
        {
          F[c]  = equilibrio.F(s[c]);
          Fp[c] = equilibrio.FFprima(s[c]) / F[c];
          pp[c] = equilibrio.pprima(s[c]);
          C[c]  = Fp[c] / mu0 + F[c] * pp[c] / B2[c];
          JB[c] = C[c] * B2[c];
        }
    }

    void ecrh(const std::vector<PuntoCuad> &qp)
    {
      I_g = 0;
      for (const auto &q : qp)
        I_g += g_ecrh(equilibrio.evaluar(q.R, q.Z).s) * 2 * pi * q.R * q.w;
      S0 = par.P_ecrh / I_g;
    }

    void robin(const std::vector<Arista> &lcfs)
    {
      if (lcfs.empty())
        throw std::runtime_error("Γ_c vacía");
      const double t[2] = {0.5 - 0.5 / std::sqrt(3.0), 0.5 + 0.5 / std::sqrt(3.0)}; 
      double suma = 0;
      std::vector<double> g;
      for (const auto &a : lcfs)
        {
          const double l = std::hypot(a.R1 - a.R0, a.Z1 - a.Z0);
          longitud += l;
          for (double ti : t)
            {
              const double R = a.R0 + ti * (a.R1 - a.R0), Z = a.Z0 + ti * (a.Z1 - a.Z0);
              const double dA = 2 * pi * R * 0.5 * l;
              const double gp = grad_psi(R, Z);
              g.push_back(gp);
              suma += gp * dA;
              A_c += dA;
            }
        }
      grad_medio  = suma / A_c;
      gc_arista_q = g;
      for (auto &v : gc_arista_q)
        v /= grad_medio;
      gc_min = *std::min_element(gc_arista_q.begin(), gc_arista_q.end());
      gc_max = *std::max_element(gc_arista_q.begin(), gc_arista_q.end());

      for (const auto &a : lcfs)
        if ((a.Z0 - equilibrio.Z_eje) * (a.Z1 - equilibrio.Z_eje) <= 0 && a.Z0 != a.Z1)
          {
            const double R = a.R0 + (equilibrio.Z_eje - a.Z0) * (a.R1 - a.R0) / (a.Z1 - a.Z0);
            if (R > equilibrio.R_eje && !(R <= R_u0))
              R_u0 = R;
          }
      CampoGS::Valor v;
      if (!std::isfinite(R_u0) || !equilibrio.campo.evaluar(R_u0, equilibrio.Z_eje, v))
        throw std::runtime_error("No se encontró el cruce exterior u0 de Γ_c");
      D_u = std::abs(v.dpsi_dr);
    }
  };


  inline void escribir_superficies(const std::string &ruta, const DatosPlasma &d)
  {
    std::ofstream f(ruta);
    if (!f)
      throw std::runtime_error("No se pudo escribir " + ruta);
    f << std::setprecision(12)
      << "s,V_m3,Phi_tor_Wb,rho_tor,B2_prom_T2,F_Tm,Fprima_T,pprima_Pa_por_Wb_rad,C_A_m2_T,JB_prom_A_T_m2,g_ecrh,S_ecrh_W_m3\n";
    for (std::size_t k = 0; k < d.s.size(); ++k)
      f << d.s[k] << ',' << d.V[k] << ',' << d.Phi[k] << ',' << d.rho[k] << ',' << d.B2[k] << ',' << d.F[k] << ','
        << d.Fp[k] << ',' << d.pp[k] << ',' << d.C[k] << ',' << d.JB[k] << ',' << d.g_ecrh(d.s[k]) << ','
        << d.S_ecrh(d.s[k]) << '\n';
  }


  inline void escribir_nodos_paso2(const std::string &ruta, const DatosPlasma &d, const std::vector<Estado> &nodos,
                                   const std::vector<char> &en_lcfs)
  {
    std::ofstream f(ruta);
    if (!f)
      throw std::runtime_error("No se pudo escribir " + ruta);
    f << std::setprecision(12)
      << "R_m,Z_m,s,rho_tor,C_A_m2_T,JohmR_A_m2,JohmZ_A_m2,Johmphi_A_m2,S_ecrh_W_m3,en_LCFS,g_c\n";
    for (std::size_t i = 0; i < nodos.size(); ++i)
      {
        const auto  &e = nodos[i];
        const double c = d.C_de_s(e.s);
        f << e.R << ',' << e.Z << ',' << e.s << ',' << d.rho_de_s(e.s) << ',' << c << ',' << c * e.BR << ','
          << c * e.BZ << ',' << c * e.Bphi << ',' << d.S_ecrh(e.s) << ',' << int(en_lcfs[i]) << ',';
        if (en_lcfs[i])
          f << d.g_c(e.R, e.Z);
        f << '\n';
      }
  }

  inline void escribir_resumen_paso2(const std::string &ruta, const DatosPlasma &d, double P_ecrh_centroide,
                                     double P_ecrh_cuad)
  {
    std::ofstream f(ruta);
    if (!f)
      throw std::runtime_error("No se pudo escribir " + ruta);
    f << std::setprecision(10) << "{\n";
    auto c = [&](const std::string &k, double v, bool coma = true) { f << "  \"" << k << "\": " << v << (coma ? ",\n" : "\n"); };
    const std::size_t N = d.s.size() - 1;
    c("capas", double(N));
    c("volumen_m3", d.V[N]);
    c("Phi_tor_total_Wb", d.Phi[N]);
    c("B2_eje_T2", d.B2[0]);
    c("B2_separatriz_T2", d.B2[N]);
    c("C_eje_A_m2_T", d.C[0]);
    c("C_separatriz_A_m2_T", d.C[N]);
    c("JB_eje_A_T_m2", d.JB[0]);
    c("rho_tor_en_s_0p5", d.rho_de_s(0.5));
    c("I_g_m3", d.I_g);
    c("S_ecrh_max_W_m3", d.S0);
    c("P_ecrh_cuadratura_ensamblaje_W", P_ecrh_cuad);
    c("P_ecrh_regla_centroide_W", P_ecrh_centroide);
    c("R_u0_m", d.R_u0);
    c("D_u_Wb_rad_m", d.D_u);
    c("grad_psi_medio_Wb_rad_m", d.grad_medio);
    c("mu_medio", d.grad_medio / d.D_u);
    c("A_c_m2", d.A_c);
    c("longitud_LCFS_m", d.longitud);
    c("g_c_min", d.gc_min);
    c("g_c_max", d.gc_max);
    c("P_SOL_inicial_W", d.par.q_ref * d.A_c, false);
    f << "}\n";
  }
} 
