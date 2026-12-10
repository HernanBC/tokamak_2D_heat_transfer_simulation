#pragma once
#include <cmath>
#include <stdexcept>
#include <string>

namespace plasma
{
  namespace cte
  {
    constexpr double kB   = 1.380649e-23;
    constexpr double e    = 1.602176634e-19;
    constexpr double me   = 9.1093837139e-31;
    constexpr double mD   = 3.3435837768e-27;
    constexpr double eps0 = 8.8541878188e-12;
    constexpr double pi   = 3.14159265358979323846;
    constexpr double chi0 = 2.0 / 3.0;
  } 

  struct Transporte
  {
    double t_eV, l_ei, l_ii, tau_e, tau_i, x_e, x_i, A_e, A_i;
    double k_par, k_perp, k_perp_clasica, eta_par, CV;
    bool   valido;      
    bool   precision_reducida; 
  };


  inline Transporte transporte(double n, double T, double B)
  {
    using cte::e; using cte::me; using cte::mD; using cte::eps0; using cte::chi0;
    constexpr double kB = cte::kB, pi = cte::pi;
    Transporte r{};
    const double theta = kB * T;
    const double g     = e * e / (4 * pi * eps0);
    const double N     = n / 1e6;
    r.t_eV  = theta / e;
    r.l_ei  = 24 - std::log(std::sqrt(N) / r.t_eV);
    r.l_ii  = 23 - std::log(std::sqrt(2 * N) * std::pow(r.t_eV, -1.5));
    r.tau_e = 3 * std::sqrt(me) * std::pow(theta, 1.5) / (4 * std::sqrt(2 * pi) * n * g * g * r.l_ei);
    r.tau_i = 3 * std::sqrt(mD) * std::pow(theta, 1.5) / (4 * std::sqrt(pi) * n * g * g * r.l_ii);
    r.x_e   = e * B / me * r.tau_e;
    r.x_i   = e * B / mD * r.tau_i;
    r.A_e   = n * kB * theta * r.tau_e / me;
    r.A_i   = n * kB * theta * r.tau_i / mD;
    const double xe2 = r.x_e * r.x_e, xi2 = r.x_i * r.x_i;
    r.k_par          = 3.1616 * r.A_e + 3.906 * r.A_i;
    r.k_perp_clasica = r.A_e * (4.664 * xe2 + 11.92) / (xe2 * xe2 + 14.79 * xe2 + 3.7703) +
                       r.A_i * (2 * xi2 + 2.645) / (xi2 * xi2 + 2.70 * xi2 + 0.677);
    r.CV      = 3 * n * kB;
    r.k_perp  = r.k_perp_clasica + r.CV * chi0;
    r.eta_par = 0.51 * me / (n * e * e * r.tau_e);
    r.valido  = std::isfinite(n) && std::isfinite(T) && std::isfinite(B) && n > 0 && T > 0 && B > 0 &&
               r.t_eV >= 10 && r.t_eV < 10 * mD / me && r.l_ei > 1 && r.l_ii > 1;
    r.precision_reducida = r.l_ei < 10 || r.l_ii < 10;
    return r;
  }

  inline double bremsstrahlung(double n, double T)
  {
    return 1.69e-38 * n * n * std::sqrt(cte::kB * T / cte::e);
  }
} 
