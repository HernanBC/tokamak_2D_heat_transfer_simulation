#pragma once

#include <deal.II/base/quadrature.h>
#include <deal.II/dofs/dof_handler.h>
#include <deal.II/fe/fe_values.h>
#include <deal.II/fe/mapping.h>

#include <functional>
#include <iostream>
#include <memory>

#include "conduccion_solidos.h"
#include "rapido_solidos.h"

namespace solidos::rapido
{
  class MotorSolidos
  {
  public:

    void preparar(const dealii::DoFHandler<2> &dof_handler, const dealii::Mapping<2> &mapping,
                  const dealii::Quadrature<2> &quadrature, const std::function<int(dealii::types::material_id)> &material,
                  const ParametrosResolvedor &par, unsigned int hilos)
    {
      using namespace dealii;
      const auto &fe = dof_handler.get_fe();
      if (fe.n_dofs_per_cell() != 3 || quadrature.size() != 3)
        throw std::runtime_error("MotorSolidos: se esperaba P1 en triángulos con la regla de 3 puntos");
      FEValues<2> fe_values(mapping, fe, quadrature,
                            update_values | update_gradients | update_quadrature_points | update_JxW_values);
      std::vector<types::global_dof_index> indices(3);
      std::vector<std::array<int, 3>>      tri;
      std::vector<CeldaP1>                 celdas;
      tri.reserve(dof_handler.get_triangulation().n_active_cells());
      celdas.reserve(tri.capacity());
      for (const auto &cell : dof_handler.active_cell_iterators())
        {
          fe_values.reinit(cell);
          cell->get_dof_indices(indices);
          CeldaP1 c;
          for (unsigned int i = 0; i < 3; ++i)
            c.v[i] = int(indices[i]);
          c.material = material(cell->material_id());
          for (unsigned int i = 0; i < 3; ++i)
            for (unsigned int j = 0; j < 3; ++j)
              c.G[3 * i + j] = fe_values.shape_grad(i, 0) * fe_values.shape_grad(j, 0);
          for (unsigned int q = 0; q < 3; ++q)
            {
              for (unsigned int i = 0; i < 3; ++i)
                {
                  c.phi[q][i] = fe_values.shape_value(i, q);
                  const auto dg = fe_values.shape_grad(i, q) - fe_values.shape_grad(i, 0);
                  if (dg.norm() > 1e-9 * (fe_values.shape_grad(i, 0).norm() + 1e-300))
                    throw std::runtime_error("MotorSolidos: gradiente P1 no constante en una celda");
                }
              c.dV[q] = 2 * numbers::PI * fe_values.quadrature_point(q)[0] * fe_values.JxW(q);
            }
          tri.push_back(c.v);
          celdas.push_back(c);
        }
      const int n = int(dof_handler.n_dofs());
      patron_     = PatronCSR::desde_triangulos(n, tri);
      ensamblador_ =
        std::make_unique<EnsambladorP1>(patron_, std::move(celdas), hilos == 0 ? hilos_por_omision() : hilos);
      resolvedor_ = std::make_unique<Resolvedor>(patron_, par);
      std::cout << "Solver: " << texto(par.metodo) << "; ensamblaje en " << ensamblador_->hilos() << " hilo(s); "
                << patron_.nnz() << " términos no nulos" << std::endl;
    }


    void ensamblar(const std::vector<double> &T, const std::vector<CaraFria> &frias,
                   const std::vector<std::array<double, 4>> &M)
    {
      ensamblador_->rigidez(T, K_);
      for (std::size_t e = 0; e < frias.size(); ++e)
        {
          const int a = frias[e].a, b = frias[e].b;
          K_[patron_.posicion(a, a)] += M[e][0];
          K_[patron_.posicion(a, b)] += M[e][1];
          K_[patron_.posicion(b, a)] += M[e][2];
          K_[patron_.posicion(b, b)] += M[e][3];
        }
    }


  
    void resolver(const std::vector<double> &d, const std::vector<double> &b, std::vector<double> &x)
    {
      A_ = K_;
      for (int i = 0; i < patron_.n; ++i)
        A_[patron_.diag[i]] += d[i];
      resolvedor_->resolver(A_, b, x);
    }

    unsigned int factorizaciones() const { return unsigned(resolvedor_ ? resolvedor_->factorizaciones : 0); }
    unsigned int iteraciones_cg() const { return unsigned(resolvedor_ ? resolvedor_->iteraciones_cg : 0); }
    std::string  metodo() const { return resolvedor_ ? texto(resolvedor_->parametros().metodo) : ""; }

  private:
    PatronCSR                      patron_;
    std::unique_ptr<EnsambladorP1> ensamblador_;
    std::unique_ptr<Resolvedor>    resolvedor_;
    std::vector<double>            K_, A_;
  };
} 
