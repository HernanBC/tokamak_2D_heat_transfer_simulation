#include <deal.II/base/quadrature.h>
#include <deal.II/base/utilities.h>
#include <deal.II/dofs/dof_handler.h>
#include <deal.II/dofs/dof_tools.h>
#include <deal.II/fe/fe_simplex_p.h>
#include <deal.II/fe/fe_values.h>
#include <deal.II/fe/mapping_fe.h>
#include <deal.II/grid/grid_in.h>
#include <deal.II/grid/grid_tools.h>
#include <deal.II/grid/tria.h>
#include <deal.II/grid/tria_description.h>
#include <deal.II/lac/dynamic_sparsity_pattern.h>
#include <deal.II/lac/full_matrix.h>
#include <deal.II/lac/sparse_direct.h>
#include <deal.II/lac/sparse_matrix.h>
#include <deal.II/lac/sparsity_pattern.h>
#include <deal.II/lac/vector.h>
#include <deal.II/numerics/data_out.h>

#include <chrono>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <set>

#include "conduccion_solidos.h"
#include "rapido_dealii.h"
#include "malla_solidos.h"

using namespace dealii;


inline int material_de(const types::material_id m) { return int(m) % 10; }
inline int pieza_de(const types::material_id m) { return int(m) / 10; }

struct Opciones
{
  std::string                 malla = "../malla/tokamak_malla_canales.msh", dir_sol = "../plasma/resultados_sol",
              salida = "resultados_agua", agua = "todo";
  double                      escala    = 0.001;
  unsigned int                refinar   = 0;
  unsigned int                cada_foto = 2;
  unsigned int                hilos     = 0; 
  solidos::rapido::ParametrosResolvedor resolvedor; 
  solidos::ModoSOL            modo      = solidos::ModoSOL::impactos;
  solidos::ParametrosSolidos  par;
};

class ProblemaSolidos : public solidos::Operador
{
public:
  explicit ProblemaSolidos(const Opciones &op);
  void run();


  void ensamblar(const std::vector<double> &T, const std::vector<solidos::CaraFria> &frias,
                 const std::vector<std::array<double, 4>> &M) override;
  void resolver(const std::vector<double> &d, const std::vector<double> &b, std::vector<double> &x) override;

private:
  void make_grid();
  void setup_system();
  std::vector<solidos::NodoSolido>   nodos_lumped() const;
  std::vector<solidos::CaraExpuesta> caras_expuestas() const;
  std::vector<solidos::CaraFria>     caras_frias() const;
  void output_results(const solidos::ConduccionSolidos &sim, unsigned int paso);
  void escribir_resumen(const solidos::ConduccionSolidos &sim, double segundos) const;

  Opciones op;

  Triangulation<2>     triangulation;
  const FE_SimplexP<2> fe;
  const MappingFE<2>   mapping;
  const Quadrature<2>  quadrature;
  DoFHandler<2>        dof_handler;

  solidos::rapido::MotorSolidos motor; 
  unsigned int                  factorizaciones = 0;

  std::vector<double>                         carga_borde; 
  solidos::Cargas                             cargas;
  std::vector<std::pair<double, std::string>> serie_pvd;
  solidos::MallaSolidos                       info_malla;
  solidos::GeometriaFria                      geometria_fria;
  std::vector<double>                         area_mojada; 
};


static Quadrature<2> regla_3_puntos()
{
  return Quadrature<2>(std::vector<Point<2>>{Point<2>(1.0 / 6, 1.0 / 6), Point<2>(2.0 / 3, 1.0 / 6),
                                             Point<2>(1.0 / 6, 2.0 / 3)},
                       std::vector<double>{1.0 / 6, 1.0 / 6, 1.0 / 6});
}

ProblemaSolidos::ProblemaSolidos(const Opciones &o)
  : op(o)
  , fe(1)
  , mapping(fe)
  , quadrature(regla_3_puntos())
  , dof_handler(triangulation)
{}

void ProblemaSolidos::make_grid()
{

  Triangulation<2> completa;
  {
    std::ifstream msh(op.malla);
    if (!msh)
      throw std::runtime_error("No se pudo abrir " + op.malla);
    GridIn<2> grid_in;
    grid_in.attach_triangulation(completa);
    grid_in.read_msh(msh);
    if (op.escala != 1.0)
      GridTools::scale(op.escala, completa); 
  }
  std::vector<std::array<double, 2>> xy;
  for (const auto &p : completa.get_vertices())
    xy.push_back({{p[0], p[1]}});
  std::vector<std::array<int, 3>> tri;
  std::vector<int>                mat;
  for (const auto &cell : completa.active_cell_iterators())
    {
      if (cell->n_vertices() != 3)
        throw std::runtime_error("Se esperaban triángulos");
      tri.push_back({{int(cell->vertex_index(0)), int(cell->vertex_index(1)), int(cell->vertex_index(2))}});
      mat.push_back(int(cell->material_id()));
    }


  info_malla = solidos::extraer_solidos(xy, tri, mat);
  const auto &s = info_malla;


  std::vector<Point<2>> vertices;
  for (const auto &p : s.xy)
    vertices.emplace_back(p[0], p[1]);
  std::vector<CellData<2>> cells;
  for (std::size_t c = 0; c < s.tri.size(); ++c)
    {
      CellData<2> cd(3);
      for (unsigned int i = 0; i < 3; ++i)
        cd.vertices[i] = s.tri[c][i];
      cd.material_id = types::material_id(10 * s.pieza_celda[c] + s.material[c]);
      cells.push_back(cd);
    }
  triangulation.create_triangulation(vertices, cells, SubCellData());


  geometria_fria = solidos::identificar_caras_frias(s);
  std::map<std::pair<unsigned int, unsigned int>, types::boundary_id> id_de_arista;
  for (const auto &e : s.expuestas)
    id_de_arista[std::minmax<unsigned int>(e[0], e[1])] = 1;
  for (std::size_t i = 0; i < geometria_fria.aristas.size(); ++i)
    {
      const bool usar = op.agua == "todo" || (op.agua == "divertor" && solidos::es_divertor(geometria_fria.tipos[i]));
      if (usar)
        id_de_arista[std::minmax<unsigned int>(geometria_fria.aristas[i][0], geometria_fria.aristas[i][1])] =
          types::boundary_id(2 + int(geometria_fria.tipos[i]));
    }
  unsigned int marcadas = 0;
  for (const auto &cell : triangulation.active_cell_iterators())
    for (const unsigned int f : cell->face_indices())
      if (cell->face(f)->at_boundary())
        {
          const unsigned int v0 = cell->face(f)->vertex_index(0), v1 = cell->face(f)->vertex_index(1);
          const auto         it = id_de_arista.find(std::minmax(v0, v1));
          cell->face(f)->set_boundary_id(it == id_de_arista.end() ? 0 : it->second);
          marcadas += it != id_de_arista.end();
        }
  if (marcadas != id_de_arista.size())
    throw std::runtime_error("No se pudieron marcar todas las caras expuestas y mojadas en la malla de sólidos");
  std::cout << solidos::resumen_coeficientes() << "\nSuperficies mojadas (agua: " << op.agua << "): "
            << geometria_fria.huecos[0] << " canales en la FW;";
  for (int k = 0; k < solidos::n_tipos_fria; ++k)
    std::cout << ' ' << solidos::nombres_tipos_fria()[k] << ' ' << geometria_fria.n_aristas[k];
  std::cout << " aristas; " << geometria_fria.tramos.size() << " tramos emparejados en el divertor" << std::endl;
  if (geometria_fria.huecos[0] == 0 && op.agua == "todo")
    std::cout << "AVISO: la malla no tiene canales en la primera pared; la FW queda sin agua (usa "
                 "../malla/tokamak_malla_canales.msh)" << std::endl;

  std::cout << "Malla de sólidos: " << triangulation.n_active_cells() << " triángulos;";
  for (int j = 0; j < solidos::n_piezas; ++j)
    std::cout << ' ' << solidos::nombres_piezas()[j] << ' ' << s.celdas[j];
  std::cout << "; " << s.expuestas.size() << " aristas expuestas; " << s.vertices_duplicados
            << " vértices separados entre piezas" << std::endl;

  if (op.refinar > 0)
    {
      triangulation.refine_global(op.refinar);
      std::cout << "Refinada " << op.refinar << " vez/veces: " << triangulation.n_active_cells() << " triángulos"
                << std::endl;
    }
}

void ProblemaSolidos::setup_system()
{
  dof_handler.distribute_dofs(fe);
  std::cout << "Grados de libertad: " << dof_handler.n_dofs() << std::endl;


  motor.preparar(dof_handler, mapping, quadrature, material_de, op.resolvedor, op.hilos);
}


std::vector<solidos::NodoSolido> ProblemaSolidos::nodos_lumped() const
{
  std::vector<std::map<int, double>> w(dof_handler.n_dofs());
  std::vector<solidos::NodoSolido>   nodos(dof_handler.n_dofs());
  FEValues<2> fe_values(mapping, fe, quadrature, update_values | update_quadrature_points | update_JxW_values);
  std::vector<types::global_dof_index> indices(fe.n_dofs_per_cell());
  for (const auto &cell : dof_handler.active_cell_iterators())
    {
      fe_values.reinit(cell);
      cell->get_dof_indices(indices);
      const int id = material_de(cell->material_id());
      for (const unsigned int q : fe_values.quadrature_point_indices())
        {
          const double dV = 2 * numbers::PI * fe_values.quadrature_point(q)[0] * fe_values.JxW(q);
          for (const unsigned int i : fe_values.dof_indices())
            w[indices[i]][id] += fe_values.shape_value(i, q) * dV;
        }
      for (const unsigned int v : cell->vertex_indices())
        {
          auto &n = nodos[cell->vertex_dof_index(v, 0)];
          n.R = cell->vertex(v)[0], n.Z = cell->vertex(v)[1], n.pieza = pieza_de(cell->material_id());
        }
    }
  for (std::size_t a = 0; a < nodos.size(); ++a)
    for (const auto &[id, x] : w[a])
      nodos[a].peso.emplace_back(id, x);
  return nodos;
}

std::vector<solidos::CaraExpuesta> ProblemaSolidos::caras_expuestas() const
{
  std::vector<solidos::CaraExpuesta> caras;
  for (const auto &cell : dof_handler.active_cell_iterators())
    for (const unsigned int f : cell->face_indices())
      if (cell->face(f)->at_boundary() && cell->face(f)->boundary_id() == 1)
        {
          const auto face = cell->face(f);
          caras.push_back({int(face->vertex_dof_index(0, 0)), int(face->vertex_dof_index(1, 0)), face->vertex(0)[0],
                           face->vertex(0)[1], face->vertex(1)[0], face->vertex(1)[1],
                           pieza_de(cell->material_id())});
        }
  return caras;
}


std::vector<solidos::CaraFria> ProblemaSolidos::caras_frias() const
{
  std::vector<solidos::CaraFria> caras;
  for (const auto &cell : dof_handler.active_cell_iterators())
    for (const unsigned int f : cell->face_indices())
      if (cell->face(f)->at_boundary() && cell->face(f)->boundary_id() >= 2)
        {
          const auto face = cell->face(f);

          solidos::CaraFria c{int(face->vertex_dof_index(0, 0)), int(face->vertex_dof_index(1, 0)),
                              face->vertex(0)[0], face->vertex(0)[1], face->vertex(1)[0], face->vertex(1)[1],
                              pieza_de(cell->material_id()), solidos::TipoFria(face->boundary_id() - 2)};
          solidos::emparejar(c, geometria_fria.tramos);
          caras.push_back(c);
        }
  return caras;
}


void ProblemaSolidos::ensamblar(const std::vector<double> &T, const std::vector<solidos::CaraFria> &frias,
                                const std::vector<std::array<double, 4>> &M)
{

  motor.ensamblar(T, frias, M);
}


void ProblemaSolidos::resolver(const std::vector<double> &d, const std::vector<double> &b, std::vector<double> &x)
{
  motor.resolver(d, b, x);
  factorizaciones = motor.factorizaciones();
}

void ProblemaSolidos::output_results(const solidos::ConduccionSolidos &sim, const unsigned int paso)
{
  const std::size_t n = dof_handler.n_dofs();
  Vector<double>    T_K(sim.T.begin(), sim.T.end()), T_C(n), q_in(n), q_agua(n);
  const auto        P = sim.historial.back();
  for (std::size_t a = 0; a < n; ++a)
    {
      T_C[a] = sim.T[a] - 273.15;
      if (carga_borde[a] > 0)
        q_in[a] = (P.P_SOL * cargas.F_SOL[a] + P.P_br * cargas.F_rad[a]) / carga_borde[a] / 1e6;
    }
  for (const auto &c : sim.frias())
    {
      const auto M = c.matriz(sim.T[c.a], sim.T[c.b]);
      q_agua[c.a] += (M[0] * (sim.T[c.a] - solidos::agua::T_f) + M[1] * (sim.T[c.b] - solidos::agua::T_f)) / 1e6;
      q_agua[c.b] += (M[2] * (sim.T[c.a] - solidos::agua::T_f) + M[3] * (sim.T[c.b] - solidos::agua::T_f)) / 1e6;
    }
  for (std::size_t a = 0; a < n; ++a)
    if (area_mojada[a] > 0)
      q_agua[a] /= area_mojada[a];


  Vector<double> material(triangulation.n_active_cells()), pieza(triangulation.n_active_cells()),
    flujo(triangulation.n_active_cells());
  FEValues<2> fe_values(mapping, fe, quadrature, update_values | update_gradients | update_JxW_values);
  std::vector<double>         T_q(quadrature.size());
  std::vector<Tensor<1, 2>>   g_q(quadrature.size());
  for (const auto &cell : dof_handler.active_cell_iterators())
    {
      fe_values.reinit(cell);
      fe_values.get_function_values(T_K, T_q);
      fe_values.get_function_gradients(T_K, g_q);
      const int id = material_de(cell->material_id());
      double    s = 0, area = 0;
      for (const unsigned int q : fe_values.quadrature_point_indices())
        s += solidos::conductividad(id, T_q[q]) * g_q[q].norm() * fe_values.JxW(q), area += fe_values.JxW(q);
      const auto c = cell->active_cell_index();
      material[c]  = id;
      pieza[c]     = pieza_de(cell->material_id());
      flujo[c]     = s / area / 1e6;
    }

  DataOut<2> data_out;
  data_out.attach_dof_handler(dof_handler);
  data_out.add_data_vector(T_K, "T_K");
  data_out.add_data_vector(T_C, "T_C");
  data_out.add_data_vector(q_in, "q_in_MW_m2");
  data_out.add_data_vector(q_agua, "q_agua_MW_m2");
  data_out.add_data_vector(material, "material", DataOut<2>::type_cell_data);
  data_out.add_data_vector(pieza, "pieza", DataOut<2>::type_cell_data);
  data_out.add_data_vector(flujo, "flujo_conducido_MW_m2", DataOut<2>::type_cell_data);
  DataOutBase::VtkFlags flags;
  flags.time = sim.t;
  data_out.set_flags(flags);
  data_out.build_patches(mapping);

  const std::string nombre = "T_" + Utilities::int_to_string(paso, 5) + ".vtu";
  {

    std::ofstream hu(op.salida + "/huella_" + Utilities::int_to_string(paso, 5) + ".csv");
    sim.escribir_huella(hu);
  }
  std::ofstream     output(op.salida + "/" + nombre);
  data_out.write_vtu(output);
  serie_pvd.emplace_back(sim.t, nombre);
  std::ofstream pvd(op.salida + "/solidos.pvd");
  DataOutBase::write_pvd_record(pvd, serie_pvd);
}

void ProblemaSolidos::escribir_resumen(const solidos::ConduccionSolidos &sim, const double segundos) const
{
  const auto &r = sim.historial.back();
  double      peor = 0;
  for (const auto &x : sim.historial)
    peor = std::max(peor, x.residuo);
  std::ofstream o(op.salida + "/resumen_conduccion_agua.json");
  o << std::setprecision(10) << "{\n  \"grados_de_libertad\": " << dof_handler.n_dofs()
    << ",\n  \"refinamientos\": " << op.refinar << ",\n  \"dt_s\": " << sim.parametros().dt
    << ",\n  \"t_inicio_s\": " << sim.parametros().t_inicio << ",\n  \"agua\": \"" << op.agua
    << "\",\n  \"canales_FW\": " << geometria_fria.huecos[0]
    << ",\n  \"carga_SOL\": \"" << (op.modo == solidos::ModoSOL::impactos ? "impactos" : "facetas")
    << "\",\n  \"t_ultimo_estado_valido_s\": " << r.t << ",\n  \"detenido_por_validez\": "
    << (sim.fuera.ocurrio ? "true" : "false") << ",\n  \"motivo\": \""
    << (sim.fuera.ocurrio ? sim.fuera.texto() : std::string("t_final alcanzado")) << "\",\n";
  o << "  \"T_w_max_caras_frias_blancos_K\": " << sim.T_w_max_blancos << ",\n  \"aviso_saturacion_blancos\": \""
    << (sim.aviso_saturacion.ocurrio ? sim.aviso_saturacion.texto() : std::string("no")) << "\",\n";
  for (int j = 0; j < solidos::n_piezas; ++j)
    {
      const auto &N = solidos::nombres_piezas()[j];
      o << "  \"" << N << "\": {\"f_SOL\": " << cargas.f_SOL[j] << ", \"f_rad\": " << cargas.f_rad[j]
        << ", \"area_expuesta_m2\": " << cargas.area_malla[j] << ", \"T_max_K\": " << r.T_max[j]
        << ", \"R_Tmax_m\": " << r.R_max[j] << ", \"Z_Tmax_m\": " << r.Z_max[j] << ", \"U_J\": " << r.U[j]
        << ", \"E_recibida_J\": " << r.E_in[j] << ", \"P_agua_W\": " << r.P_agua[j]
        << ", \"E_agua_J\": " << r.E_agua[j] << ", \"T_media_volumen_K\": " << r.T_med_vol[j]
        << ", \"T_media_cara_expuesta_K\": " << r.T_med_exp[j] << ", \"ancho_huella_m\": " << r.ancho_huella[j]
        << ", \"s_huella_m\": " << r.s_huella[j] << "},\n";
    }
  o << "  \"T_max_por_material_K\": {";
  bool primero = true;
  for (const auto &[id, T] : r.T_max_material)
    o << (primero ? "" : ", ") << '"' << solidos::nombre_material(id) << "\": " << T, primero = false;
  o << "},\n  \"T_w_max_K\": {";
  for (int k = 0; k < solidos::n_tipos_fria; ++k)
    o << (k ? ", " : "") << '"' << solidos::nombres_tipos_fria()[k] << "\": " << r.T_w_max[k];
  o << "},\n  \"T_media_superficies_mojadas_K\": {";
  for (int k = 0; k < solidos::n_tipos_fria; ++k)
    o << (k ? ", " : "") << '"' << solidos::nombres_tipos_fria()[k] << "\": " << r.T_med_fria[k];
  o << "},\n  \"T_media_por_material_K\": {";
  primero = true;
  for (const auto &[id, T] : r.T_med_material)
    o << (primero ? "" : ", ") << '"' << solidos::nombre_material(id) << "\": " << T, primero = false;
  o << "},\n  \"f_SOL_otros\": " << cargas.f_SOL_otros << ",\n  \"f_rad_otros\": " << cargas.f_rad_otros
    << ",\n  \"peor_residuo_balance_J\": " << peor << ",\n  \"solver\": \"" << motor.metodo() << "\",\n  \"iteraciones_cg\": " << motor.iteraciones_cg()
    << ",\n  \"factorizaciones\": " << factorizaciones
    << ",\n  \"segundos\": " << segundos << "\n}\n";
}

void ProblemaSolidos::run()
{
  const auto t0 = std::chrono::steady_clock::now();
  std::filesystem::create_directories(op.salida);
  make_grid();
  setup_system();


  const auto caras = caras_expuestas();
  cargas           = solidos::construir_cargas(caras, dof_handler.n_dofs(), op.dir_sol, op.modo);
  carga_borde.assign(dof_handler.n_dofs(), 0.0);
  for (const auto &e : caras)
    {
      const auto I = e.integral_forma();
      carga_borde[e.a] += I[0], carga_borde[e.b] += I[1];
    }
  std::cout << "Carga del SOL por " << (op.modo == solidos::ModoSOL::impactos ? "impactos" : "facetas") << " ("
            << cargas.impactos << " impactos, distancia máx. a la malla " << cargas.distancia_max
            << " m); A_rad = " << cargas.area_rad << " m²" << std::endl;
  for (int j = 0; j < solidos::n_piezas; ++j)
    std::cout << "  " << solidos::nombres_piezas()[j] << ": área expuesta " << cargas.area_malla[j]
              << " m², fracción de P_SOL " << cargas.f_SOL[j] << ", de P_br " << cargas.f_rad[j] << std::endl;
  std::cout << "  conectores y sin destino: fracción de P_SOL " << cargas.f_SOL_otros << ", de P_br "
            << cargas.f_rad_otros << std::endl;


  const auto frias = caras_frias();
  area_mojada.assign(dof_handler.n_dofs(), 0.0);
  std::array<double, solidos::n_tipos_fria> area_eq{};
  for (const auto &c : frias)
    {
      const solidos::CaraExpuesta e{c.a, c.b, c.Ra, c.Za, c.Rb, c.Zb, c.pieza};
      const auto                  I = e.integral_forma();
      area_mojada[c.a] += I[0], area_mojada[c.b] += I[1];
      area_eq[int(c.tipo)] += c.area_equivalente();
    }
  for (int k = 0; k < solidos::n_tipos_fria; ++k)
    if (area_eq[k] > 0)
      std::cout << "  " << solidos::nombres_tipos_fria()[k] << ": ∫ h_BC dA / h_A = " << area_eq[k]
                << (k >= 2 ? " m² (= área expuesta de la pieza)" : " m² (área mojada)") << std::endl;

  solidos::ConduccionSolidos sim(nodos_lumped(), cargas,
                                 solidos::leer_serie(op.dir_sol + "/cargas_receptores_t.csv"), op.par, frias, caras);
  std::cout << "dt = " << sim.parametros().dt << " s, t_inicio = " << sim.parametros().t_inicio
            << " s, t_final = " << sim.parametros().t_final << " s" << std::endl;

  unsigned int paso = 0;
  output_results(sim, paso);
  while (!sim.terminado())
    {
      if (!sim.avanzar(*this))
        break;
      ++paso;
      const auto &r = sim.historial.back();
      std::cout << std::fixed << std::setprecision(3) << "t = " << r.t << " s  Tmax FW/IVT/domo/OVT = "
                << std::setprecision(1) << r.T_max[0] << " / " << r.T_max[1] << " / " << r.T_max[2] << " / "
                << r.T_max[3] << " K  P_agua = " << std::setprecision(3)
                << (r.P_agua[0] + r.P_agua[1] + r.P_agua[2] + r.P_agua[3]) / 1e6 << " MW  Picard " << r.iteraciones << std::defaultfloat << std::setprecision(6)
                << "  residuo " << r.residuo << " J" << std::endl;
      if (op.cada_foto > 0 && paso % op.cada_foto == 0)
        output_results(sim, paso);
    }
  if (op.cada_foto == 0 || paso % op.cada_foto != 0)
    output_results(sim, paso); 

  std::ofstream h(op.salida + "/historial_solidos.csv");
  sim.escribir_historial(h);
  const double segundos = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  escribir_resumen(sim, segundos);

  const auto &r = sim.historial.back();
  if (sim.fuera.ocurrio)
    std::cout << "DETENIDO: " << sim.fuera.texto() << "\nSe guardó el último estado válido (t = " << r.t << " s)."
              << std::endl;
  if (sim.aviso_saturacion.ocurrio)
    std::cout << sim.aviso_saturacion.texto() << std::endl;
  std::cout << "T_w máx en las caras frías de IVT y OVT durante la corrida: " << sim.T_w_max_blancos
            << " K (T_sat = " << solidos::agua::T_sat << " K)" << std::endl;
  std::cout << "Fin en " << segundos << " s, " << factorizaciones << " factorizaciones. Salida en " << op.salida
            << "/ (abrir solidos.pvd en ParaView)" << std::endl;
}

int main(int argc, char **argv)
{
  try
    {
      Opciones op;
      for (int i = 1; i + 1 < argc; i += 2)
        {
          const std::string a = argv[i], v = argv[i + 1];
          if (a == "--malla") op.malla = v;
          else if (a == "--sol") op.dir_sol = v;
          else if (a == "--salida") op.salida = v;
          else if (a == "--escala") op.escala = std::stod(v);
          else if (a == "--dt") op.par.dt = std::stod(v);
          else if (a == "--t-final") op.par.t_final = std::stod(v);
          else if (a == "--t-inicio") op.par.t_inicio = std::stod(v);
          else if (a == "--agua")
            {
              if (v != "todo" && v != "divertor" && v != "ninguna")
                throw std::runtime_error("--agua debe ser todo, divertor o ninguna");
              op.agua = v;
            }
          else if (a == "--refinar") op.refinar = static_cast<unsigned int>(std::stoi(v));
          else if (a == "--cada-foto") op.cada_foto = static_cast<unsigned int>(std::stoi(v));
          else if (a == "--carga")
            {
              if (v == "impactos") op.modo = solidos::ModoSOL::impactos;
              else if (v == "facetas") op.modo = solidos::ModoSOL::facetas;
              else throw std::runtime_error("--carga debe ser impactos o facetas");
            }
          else if (a == "--solver") op.resolvedor.metodo = solidos::rapido::metodo_desde_texto(v);
          else if (a == "--hilos") op.hilos = static_cast<unsigned int>(std::stoi(v));
          else throw std::runtime_error("Opción desconocida: " + a);
        }
      if (argc % 2 == 0)
        throw std::runtime_error("Las opciones van en pares: --opción valor");
      ProblemaSolidos problema(op);
      problema.run();
    }
  catch (const std::exception &e)
    {
      std::cerr << "Error: " << e.what() << std::endl;
      return 1;
    }
  return 0;
}
