
#include <deal.II/base/quadrature.h>
#include <deal.II/dofs/dof_handler.h>
#include <deal.II/dofs/dof_tools.h>
#include <deal.II/fe/fe_simplex_p.h>
#include <deal.II/fe/fe_values.h>
#include <deal.II/fe/mapping_fe.h>
#include <deal.II/grid/grid_in.h>
#include <deal.II/grid/grid_tools.h>
#include <deal.II/grid/tria.h>
#include <deal.II/lac/dynamic_sparsity_pattern.h>
#include <deal.II/lac/full_matrix.h>
#include <deal.II/lac/precondition.h>
#include <deal.II/lac/solver_cg.h>
#include <deal.II/lac/solver_control.h>
#include <deal.II/lac/sparse_direct.h>
#include <deal.II/lac/sparse_matrix.h>
#include <deal.II/lac/vector.h>
#include <deal.II/numerics/data_out.h>

#include <chrono>

#include "nucleo_grad_shafranov.h"

using namespace dealii;

class ProblemaDealII : public gs::ProblemaLineal
{
public:
  explicit ProblemaDealII(const std::string &ruta_malla)
    : fe(1)
    , mapeo(fe)
  {
    std::ifstream msh(ruta_malla);
    if (!msh)
      throw std::runtime_error("No se pudo abrir " + ruta_malla);
    //lee la malla que viene de gmsh
    GridIn<2> lector;
    lector.attach_triangulation(malla);
    lector.read_msh(msh);
    GridTools::scale(0.001, malla); // La malla esta en milimetros por lo que se pasa a metros
    dofs.reinit(malla);
    dofs.distribute_dofs(fe);
    const unsigned int n = dofs.n_dofs();

    // Datos geométricos para el núcleo
    datos.nodos.assign(n, gs::P2{0, 0});
    std::vector<bool> es_borde(n, false);
    for (const auto &celda : dofs.active_cell_iterators())
      {
        std::array<int, 3> c{};
        for (unsigned int v = 0; v < celda->n_vertices(); ++v)
          {
            const auto i = celda->vertex_dof_index(v, 0);
            datos.nodos[i] = {celda->vertex(v)[0], celda->vertex(v)[1]};
            c[v] = int(i);
          }
        datos.celdas.push_back(c);
        datos.material.push_back(int(celda->material_id()));
        for (const auto &cara : celda->face_iterators())
          if (cara->at_boundary())
            for (unsigned int v = 0; v < cara->n_vertices(); ++v)
              es_borde[cara->vertex_dof_index(v, 0)] = true;
      }
    for (unsigned int i = 0; i < n; ++i)
      if (es_borde[i])
        datos.borde.push_back(int(i));

  
    DynamicSparsityPattern dsp(n);
    DoFTools::make_sparsity_pattern(dofs, dsp);
    patron.copy_from(dsp);
    operador.reinit(patron);
    const double                  u = 1.0 / 6, w = 2.0 / 3;
    const std::vector<Point<2>>   puntos = {Point<2>(u, u), Point<2>(u, w), Point<2>(w, u)};
    const Quadrature<2>           regla(puntos, std::vector<double>(3, u));
    FEValues<2>                   valores(mapeo, fe, regla, update_gradients | update_quadrature_points | update_JxW_values);
    FullMatrix<double>            local(fe.n_dofs_per_cell(), fe.n_dofs_per_cell());
    std::vector<types::global_dof_index> indices(fe.n_dofs_per_cell());
    for (const auto &celda : dofs.active_cell_iterators())
      {
        valores.reinit(celda);
        local = 0;
        for (unsigned int q = 0; q < regla.size(); ++q)
          {
            const double r = valores.quadrature_point(q)[0];
            if (r <= 0)
              throw std::runtime_error("Punto de cuadratura con R <= 0");
            for (unsigned int i = 0; i < indices.size(); ++i)
              for (unsigned int j = 0; j < indices.size(); ++j)
                local(i, j) += valores.shape_grad(i, q) * valores.shape_grad(j, q) * valores.JxW(q) / r;
          }
        celda->get_dof_indices(indices);
        operador.add(indices, local);
      }



    borde_mask = es_borde;
    sistema.reinit(patron);
    sistema.copy_from(operador);
    for (unsigned int i = 0; i < n; ++i)
      {
        for (auto it = sistema.begin(i); it != sistema.end(i); ++it)
          if (es_borde[i] || es_borde[it->column()])
            it->value() = 0.0;
        if (es_borde[i])
          sistema.set(i, i, 1.0);
      }
#ifdef DEAL_II_WITH_UMFPACK
    //Factoriza una vez con UMFPACK
    directo.initialize(sistema);
    std::cout << "Sistema factorizado con UMFPACK (" << n << " incógnitas)" << std::endl;
#else
    precondicionador.initialize(sistema, 1.2);
    std::cout << "deal.II sin UMFPACK: se usa CG + SSOR (más lento)" << std::endl;
#endif
    x.reinit(n);
  }

  const gs::Malla &malla_nucleo() const { return datos; }

  void resolver(const std::vector<double> &carga, const std::vector<double> &valores_borde,
                std::vector<double> &psi) override
  {
    const unsigned int n = dofs.n_dofs();
    Vector<double>     g(n), Ag(n), rhs(n);
    for (std::size_t k = 0; k < datos.borde.size(); ++k)
      g[datos.borde[k]] = valores_borde[k];
    operador.vmult(Ag, g);
    for (unsigned int i = 0; i < n; ++i)
      rhs[i] = borde_mask[i] ? g[i] : carga[i] - Ag[i];

#ifdef DEAL_II_WITH_UMFPACK
    directo.vmult(x, rhs);
#else
  //Si deal.II no tiene UMFPACK usa gradiente conjugado con SSOR
    SolverControl            control(50000, 1e-14 * rhs.l2_norm());
    SolverCG<Vector<double>> cg(control);
    cg.solve(sistema, x, rhs, precondicionador);
#endif
    psi.assign(x.begin(), x.end());
  }

  void escribir_vtu(const std::vector<double> &psi, const std::string &ruta) const
  {
    Vector<double> v(psi.begin(), psi.end());
    DataOut<2>     salida;
    salida.attach_dof_handler(dofs);
    salida.add_data_vector(v, "psi");
    salida.build_patches(mapeo);
    std::ofstream f(ruta);
    salida.write_vtu(f);
  }

private:
  Triangulation<2>     malla;
  FE_SimplexP<2>       fe;
  MappingFE<2>         mapeo;
  DoFHandler<2>        dofs;
  SparsityPattern      patron;
  SparseMatrix<double> operador, sistema;
  std::vector<bool>    borde_mask;
  Vector<double>       x;
  gs::Malla            datos;
#ifdef DEAL_II_WITH_UMFPACK
  SparseDirectUMFPACK directo;
#else
  PreconditionSSOR<SparseMatrix<double>> precondicionador;
#endif
};

int main(int argc, char **argv)
{
  try
    {
      const auto t0  = std::chrono::steady_clock::now();
      const auto par = gs::leer_argumentos(argc, argv);
      ProblemaDealII  lineal(par.malla);
      gs::Equilibrio  eq(lineal.malla_nucleo(), lineal, par);
      eq.resolver();
      eq.escribir();
      lineal.escribir_vtu(eq.psi, par.salida + "/psi.vtu");
      const double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
      std::cout << (eq.convergido ? "Convergido" : "NO convergido") << ", "
                << (eq.cp.desviado ? "desviado (punto X)" : "limitado") << ", psi_b - psi_a = "
                << eq.cp.psi_borde - eq.cp.psi_eje << " Wb/rad, I_VS = " << eq.i_vs << " A, " << s << " s" << std::endl;
      return eq.convergido ? 0 : 2;
    }
  catch (const std::exception &e)
    {
      std::cerr << "Error: " << e.what() << std::endl;
      return 1;
    }
}
