#include <chrono>
#include <filesystem>

#include "sol_plasma.h"

using namespace plasma;

int main(int argc, char **argv)
{
  try
    {
      std::string malla = "../malla/tokamak_malla_alineada.msh", dir_eq = "equilibrio", dir_datos = "datos",
                  dir_termico = "resultados_termico", salida = "resultados_sol";
      double        escala = 0.001;
      ParametrosSOL par;
      for (int i = 1; i + 1 < argc; i += 2)
        {
          const std::string a = argv[i];
          if (a == "--malla") malla = argv[i + 1];
          else if (a == "--equilibrio") dir_eq = argv[i + 1];
          else if (a == "--datos") dir_datos = argv[i + 1];
          else if (a == "--termico") dir_termico = argv[i + 1];
          else if (a == "--salida") salida = argv[i + 1];
          else if (a == "--escala") escala = std::stod(argv[i + 1]);
          else if (a == "--bandas") par.bandas = std::stoi(argv[i + 1]);
          else if (a == "--lambda-q") par.lambda_q = std::stod(argv[i + 1]);
          else if (a == "--tramo") par.tramo = std::stod(argv[i + 1]);
          else throw std::runtime_error("Opción desconocida: " + a);
        }
      std::filesystem::create_directories(salida);
      const auto t0 = std::chrono::steady_clock::now();

      const MallaMsh m = leer_msh_materiales(malla, escala, {1, 8});
      TrazadorSOL    tr(m, dir_eq + "/psi_nodos.csv",
                        leer_facetas(dir_datos + "/geometria_pared.csv", dir_datos + "/geometria_divertor.csv"));
      const std::string diag  = dir_eq + "/diagnostico.json";
      const double      psi_b = valor_json(diag, "psi_borde"), R_eje = valor_json(diag, "R_eje"),
                   Z_eje = valor_json(diag, "Z_eje");
      const double F_vac = leer_csv(dir_datos + "/perfiles_magneticos.csv", 6).back()[3]; 
      const RepartoSOL rep = repartir_sol(tr, psi_b, R_eje, Z_eje, F_vac, par);
      const auto      &F   = tr.facetas;
      const auto      &nom = nombres_receptores();
      const std::size_t NJ = nom.size();

      double A_rad = 0;
      std::vector<double> area_rec(NJ, 0.0);
      for (const auto &f : F)
        A_rad += f.area, area_rec[f.receptor] += f.area;


      {
        std::ofstream o(salida + "/reparto_receptores.csv");
        o << std::setprecision(12) << "receptor,area_m2,fraccion_P_SOL,fraccion_P_br\n";
        for (std::size_t j = 0; j < NJ; ++j)
          o << nom[j] << ',' << area_rec[j] << ',' << rep.fraccion_receptor[j] << ',' << area_rec[j] / A_rad << '\n';
        o << "sin_destino,0," << rep.fraccion_sin_destino << ",0\n";
      }
      {
        std::ofstream o(salida + "/facetas.csv");
        o << std::setprecision(12)
          << "faceta,receptor,arista,R0_m,Z0_m,R1_m,Z1_m,longitud_m,area_m2,fraccion_P_SOL,fraccion_P_br,"
             "q_SOL_W_m2_por_W,q_rad_W_m2_por_W\n";
        for (std::size_t e = 0; e < F.size(); ++e)
          {
            const auto &f = F[e];
            o << e << ',' << nom[f.receptor] << ',' << f.arista << ',' << f.R0 << ',' << f.Z0 << ',' << f.R1 << ','
              << f.Z1 << ',' << f.longitud << ',' << f.area << ',' << rep.fraccion_faceta[e] << ',' << f.area / A_rad
              << ',' << rep.fraccion_faceta[e] / f.area << ',' << 1 / A_rad << '\n';
          }
      }
      std::vector<double> pico(NJ, 0.0), pico_ell(NJ, nanv), pico_tramo(NJ, 0.0);
      for (int s = 0; s < 2; ++s)
        for (std::size_t k = 0; k < rep.r.size(); ++k)
          {
            const auto &I = rep.impactos[s][k];
            const double q = rep.q_puntual[s][k];
            if (I.ok && std::isfinite(q) && q > pico[F[I.faceta].receptor])
              pico[F[I.faceta].receptor] = q, pico_ell[F[I.faceta].receptor] = I.ell;
          }
      {
        std::ofstream o(salida + "/huella.csv");
        o << std::setprecision(10) << "receptor,ell_m,R_m,fraccion_P_SOL,q_SOL_W_m2_por_W\n";
        for (std::size_t j = 0; j < NJ; ++j)
          for (std::size_t t = 0; t < rep.huella_fraccion[j].size(); ++t)
            {
              const double ell = (t + 0.5) * par.tramo, R = rep.huella_R[j][t];
              const double q   = R > 0 ? rep.huella_fraccion[j][t] / (2 * pi * R * par.tramo) : 0.0;
              pico_tramo[j] = std::max(pico_tramo[j], q);
              if (rep.huella_fraccion[j][t] > 0)
                o << nom[j] << ',' << ell << ',' << R << ',' << rep.huella_fraccion[j][t] << ',' << q << '\n';
            }
      }
      {
        std::ofstream o(salida + "/bandas.csv");
        o << std::setprecision(10)
          << "r_m,rho_q_1_m,sentido,ok,receptor,faceta,R_m,Z_m,ell_m,longitud_poloidal_m,q_puntual_W_m2_por_W\n";
        for (int s = 0; s < 2; ++s)
          for (std::size_t k = 0; k < rep.r.size(); ++k)
            {
              const auto &I = rep.impactos[s][k];
              o << rep.r[k] << ',' << rep.rho_q[k] << ',' << (s == 0 ? +1 : -1) << ',' << int(I.ok) << ','
                << (I.ok ? nom[F[I.faceta].receptor] : "-") << ',' << I.faceta << ',' << I.R << ',' << I.Z << ','
                << I.ell << ',' << I.longitud_poloidal << ',' << rep.q_puntual[s][k] << '\n';
            }
      }


      const auto hist = leer_csv(dir_termico + "/historial_termico.csv", 12); 
      double err_sol = 0, err_rad = 0, Psol_max = 0, t_pico = 0;
      {
        std::ofstream o(salida + "/cargas_receptores_t.csv"), q(salida + "/cargas_facetas_t.csv");
        o << std::setprecision(10) << "t_s,P_SOL_W,P_br_W";
        for (const auto &n : nom)
          o << ",Pb_" << n << "_W";
        for (const auto &n : nom)
          o << ",Prad_" << n << "_W";
        o << ",Pb_sin_destino_W\n";
        q << std::setprecision(8) << "t_s";
        for (std::size_t e = 0; e < F.size(); ++e)
          q << ",q_in_" << e << "_W_m2";
        q << '\n';
        for (const auto &h : hist)
          {
            const double t = h[0], Pbr = h[4], Psol = h[5];
            if (Psol > Psol_max)
              Psol_max = Psol, t_pico = t;
            double sb = Psol * rep.fraccion_sin_destino, sr = 0;
            o << t << ',' << Psol << ',' << Pbr;
            for (std::size_t j = 0; j < NJ; ++j)
              o << ',' << rep.fraccion_receptor[j] * Psol, sb += rep.fraccion_receptor[j] * Psol;
            for (std::size_t j = 0; j < NJ; ++j)
              o << ',' << area_rec[j] / A_rad * Pbr, sr += area_rec[j] / A_rad * Pbr;
            o << ',' << Psol * rep.fraccion_sin_destino << '\n';
            err_sol = std::max(err_sol, std::abs(sb - Psol) / std::max(1.0, Psol));
            err_rad = std::max(err_rad, std::abs(sr - Pbr) / std::max(1.0, Pbr));
            q << t;
            for (std::size_t e = 0; e < F.size(); ++e)
              q << ',' << (rep.fraccion_faceta[e] * Psol + F[e].area / A_rad * Pbr) / F[e].area;
            q << '\n';
          }
      }


      std::ofstream js(salida + "/resumen_reparto_sol.json");
      js << std::setprecision(10) << "{\n";
      auto c = [&](const std::string &k, double v) { js << "  \"" << k << "\": " << v << ",\n"; };
      c("R_u0_m", rep.R_u0);
      c("Z_u_m", rep.Z_u);
      c("r_max_m", rep.r_max);
      c("bandas", par.bandas);
      c("lambda_q_m", par.lambda_q);
      c("F_vac_Tm", F_vac);
      c("A_rad_m2", A_rad);
      for (std::size_t j = 0; j < NJ; ++j)
        c("fraccion_SOL_" + nom[j], rep.fraccion_receptor[j]);
      c("fraccion_SOL_sin_destino", rep.fraccion_sin_destino);
      for (std::size_t j = 0; j < NJ; ++j)
        if (pico[j] > 0)
          {
            c("q_pico_SOL_MW_m2_por_MW_" + nom[j], pico[j]);
            c("q_pico_tramos_MW_m2_por_MW_" + nom[j], pico_tramo[j]);
            c("q_pico_SOL_ell_m_" + nom[j], pico_ell[j]);
          }
      for (int s = 0; s < 2; ++s)
        {
          const auto       &I = rep.strike[s];
          const std::string e = s == 0 ? "mas" : "menos";
          if (I.ok)
            {
              js << "  \"strike_" << e << "\": {\"receptor\": \"" << nom[F[I.faceta].receptor] << "\", \"R_m\": "
                 << I.R << ", \"Z_m\": " << I.Z << "},\n";
              c("expansion_flujo_" + e, rep.expansion[s]);
            }
        }
      c("P_SOL_pico_W", Psol_max);
      c("t_pico_s", t_pico);
      c("error_conservacion_SOL", err_sol);
      js << "  \"error_conservacion_radiacion\": " << err_rad << "\n}\n";

      const double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
      std::cout << std::setprecision(5) << "u0 = (" << rep.R_u0 << ", " << rep.Z_u << ") m, r_max = " << rep.r_max * 1e3
                << " mm, " << par.bandas << " bandas, λ_q = " << par.lambda_q * 1e3 << " mm (" << s << " s)\n";
      for (std::size_t j = 0; j < NJ; ++j)
        std::cout << "  " << nom[j] << ": f_SOL = " << rep.fraccion_receptor[j] << ", f_rad = " << area_rec[j] / A_rad
                  << (pico[j] > 0 ? ", q_pico = " + std::to_string(pico[j]) + " (MW/m²)/(MW de P_SOL)" : "") << "\n";
      std::cout << "  sin destino: " << rep.fraccion_sin_destino << "\n";
      for (int s2 = 0; s2 < 2; ++s2)
        if (rep.strike[s2].ok)
          std::cout << "  strike point (ε = " << (s2 == 0 ? "+1" : "−1") << "): " << nom[F[rep.strike[s2].faceta].receptor]
                    << " en (" << rep.strike[s2].R << ", " << rep.strike[s2].Z << ") m, expansión de flujo "
                    << rep.expansion[s2] << "\n";
      for (const auto &mo : rep.motivos_sin_destino)
        std::cout << "  sin destino: " << mo << "\n";
      std::cout << "Conservación: Σ P_b = P_SOL con error " << err_sol << ", Σ P_rad = P_br con error " << err_rad
                << "; P_SOL pico " << Psol_max / 1e6 << " MW en t = " << t_pico << " s" << std::endl;
    }
  catch (const std::exception &e)
    {
      std::cerr << "Error: " << e.what() << std::endl;
      return 1;
    }
}
