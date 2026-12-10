
#include <deal.II/dofs/dof_handler.h>
#include <deal.II/fe/fe_simplex_p.h>
#include <deal.II/fe/mapping_fe.h>
#include <deal.II/grid/grid_in.h>
#include <deal.II/grid/grid_tools.h>
#include <deal.II/grid/tria.h>
#include <deal.II/lac/dynamic_sparsity_pattern.h>
#include <deal.II/lac/sparse_direct.h>
#include <deal.II/lac/sparse_matrix.h>
#include <deal.II/lac/vector.h>
#include <deal.II/numerics/data_out.h>

#include <chrono>
#include <filesystem>

#include "malla_plasma.h"

using namespace dealii;

int main(int argc, char **argv)
{
  try
    {
      std::string malla_msh = "../malla/tokamak_malla_alineada.msh", dir_eq = "equilibrio", dir_datos = "datos",
                  salida = "resultados_termico";
      double                    escala = 0.001;
      plasma::ParametrosTermico par;
      for (int i = 1; i + 1 < argc; i += 2)
        {
          const std::string a = argv[i];
          if (a == "--malla") malla_msh = argv[i + 1];
          else if (a == "--equilibrio") dir_eq = argv[i + 1];
          else if (a == "--datos") dir_datos = argv[i + 1];
          else if (a == "--salida") salida = argv[i + 1];
          else if (a == "--escala") escala = std::stod(argv[i + 1]);
          else if (a == "--dt") par.dt = std::stod(argv[i + 1]);
          else if (a == "--t-final") par.t_final = std::stod(argv[i + 1]);
          else if (a == "--anisotropia-max") par.anisotropia_max = std::stod(argv[i + 1]);
          else if (a == "--cada-foto") par.cada_foto = std::stoi(argv[i + 1]);
          else throw std::runtime_error("Opción desconocida: " + a);
        }
      std::filesystem::create_directories(salida);
      const auto t0 = std::chrono::steady_clock::now();

      Triangulation<2> malla;
      {
        std::ifstream msh(malla_msh);
        if (!msh)
          throw std::runtime_error("No se pudo abrir " + malla_msh);
        GridIn<2> lector;
        lector.attach_triangulation(malla);
        lector.read_msh(msh);
        if (escala != 1.0)
          GridTools::scale(escala, malla);
      }
      const FE_SimplexP<2> fe(1);
      const MappingFE<2>   mapeo(fe);
      DoFHandler<2>        dofs;
      dofs.reinit(malla);
      dofs.distribute_dofs(fe);


      std::vector<int>                   local(dofs.n_dofs(), -1);
      std::vector<unsigned int>          global;
      std::vector<std::array<double, 2>> nodos;
      std::vector<std::array<int, 3>>    tri;
      for (const auto &celda : dofs.active_cell_iterators())
        {
          if (celda->material_id() != 8)
            continue;
          std::array<int, 3> t{};
          for (unsigned int v = 0; v < 3; ++v)
            {
              const auto g = celda->vertex_dof_index(v, 0);
              if (local[g] < 0)
                {
                  local[g] = int(nodos.size());
                  global.push_back(g);
                  nodos.push_back({{celda->vertex(v)[0], celda->vertex(v)[1]}});
                }
              t[v] = local[g];
            }
          tri.push_back(t);
        }
      if (tri.empty())
        throw std::runtime_error("La malla no tiene celdas de plasma (ID 8)");
      std::vector<int>          anillo;
      const plasma::MallaPlasma m = plasma::construir_malla_plasma(nodos, tri, dir_eq + "/anillos_plasma.csv", anillo);
      plasma::Equilibrio        eq(dir_eq, dir_datos);
      plasma::TermicoPlasma     termico(eq, m, par, anillo);
      std::cout << "Plasma: " << nodos.size() << " nodos, " << tri.size() << " triángulos, " << m.lcfs.size()
                << " aristas en Γ_c" << std::endl;


      SparsityPattern      patron;
      SparseMatrix<double> A;
      bool                 armado = false; 
      int                  nfact = 0;
      plasma::Resolver     resolver = [&](const plasma::MatrizCSR &csr, const std::vector<double> &b,
                                      std::vector<double> &x) {
        if (!armado)
          {
            armado = true;
            DynamicSparsityPattern dsp(csr.n);
            for (int i = 0; i < csr.n; ++i)
              for (int k = csr.fila[i]; k < csr.fila[i + 1]; ++k)
                dsp.add(i, csr.col[k]);
            patron.copy_from(dsp);
            A.reinit(patron);
          }
        for (int i = 0; i < csr.n; ++i)
          for (int k = csr.fila[i]; k < csr.fila[i + 1]; ++k)
            A.set(i, csr.col[k], csr.val[k]);
        SparseDirectUMFPACK directo;
        directo.initialize(A);
        Vector<double> vb(b.begin(), b.end()), vx(csr.n);
        directo.vmult(vx, vb);
        x.assign(vx.begin(), vx.end());
        ++nfact;
      };


      auto foto = [&](double t, const std::vector<double> &T) {
        char base[64];
        std::snprintf(base, sizeof base, "T_%07.2f_s", t);
        std::ofstream f(salida + "/" + base + ".csv");
        f << std::setprecision(10) << "R_m,Z_m,anillo,T_eV\n";
        Vector<double> v(dofs.n_dofs());
        for (std::size_t i = 0; i < T.size(); ++i)
          {
            const double teV = T[i] * plasma::cte::kB / plasma::cte::e;
            f << nodos[i][0] << ',' << nodos[i][1] << ',' << anillo[i] << ',' << teV << '\n';
            v[global[i]] = teV;
          }
        DataOut<2> vtu;
        vtu.attach_dof_handler(dofs);
        vtu.add_data_vector(v, "T_eV");
        vtu.build_patches(mapeo);
        std::ofstream g(salida + "/" + base + ".vtu");
        vtu.write_vtu(g);
      };

      termico.avanzar(resolver, foto);

      std::ofstream h(salida + "/historial_termico.csv");
      h << std::setprecision(12) << "t_s,U_J,P_ohm_W,P_ECRH_W,P_br_W,P_SOL_W,residuo_balance_J,T_max_eV,T_LCFS_min_eV,"
                                    "T_LCFS_max_eV,var_T_anillo,iter_picard\n";
      for (const auto &r : termico.historial)
        h << r.t << ',' << r.U << ',' << r.P_ohm << ',' << r.P_ecrh << ',' << r.P_br << ',' << r.P_sol << ','
          << r.residuo << ',' << r.T_max_eV << ',' << r.T_lcfs_min_eV << ',' << r.T_lcfs_max_eV << ',' << r.var_anillo
          << ',' << r.picard << '\n';
      const auto  &z = termico.historial.back();
      const double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
      std::cout << std::setprecision(5) << "Fin: " << termico.motivo_fin << " (" << s << " s, " << nfact
                << " factorizaciones)\nt = " << z.t << " s: U " << z.U / 1e6 << " MJ, P_ohm " << z.P_ohm / 1e6
                << ", P_ECRH " << z.P_ecrh / 1e6 << ", P_br " << z.P_br / 1e6 << ", P_SOL " << z.P_sol / 1e6
                << " MW, T_eje " << z.T_max_eV / 1e3 << " keV, T_LCFS " << z.T_lcfs_min_eV << " eV" << std::endl;
      return termico.motivo_fin == "t_final alcanzado" ? 0 : 2;
    }
  catch (const std::exception &e)
    {
      std::cerr << "Error: " << e.what() << std::endl;
      return 1;
    }
}
