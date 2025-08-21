#include <deal.II/base/quadrature_lib.h>
#include <deal.II/base/function.h>
#include <deal.II/base/tensor.h>


#include <deal.II/lac/vector.h>
#include <deal.II/lac/full_matrix.h>
#include <deal.II/lac/sparse_matrix.h>
#include <deal.II/lac/dynamic_sparsity_pattern.h>
#include <deal.II/lac/solver_cg.h>
#include <deal.II/lac/precondition.h>
#include <deal.II/lac/affine_constraints.h>

#include <deal.II/grid/tria.h>
#include <deal.II/grid/grid_generator.h>
#include <deal.II/grid/grid_in.h>
#include <deal.II/grid/manifold_lib.h>
#include <deal.II/grid/grid_out.h>
#include <deal.II/grid/grid_refinement.h>

#include <deal.II/dofs/dof_handler.h>
#include <deal.II/dofs/dof_tools.h>

#include <deal.II/fe/fe_values.h>

#include <deal.II/numerics/vector_tools.h>
#include <deal.II/numerics/data_out.h>
#include <deal.II/numerics/error_estimator.h>

#include <deal.II/fe/fe_system.h>
#include <deal.II/fe/fe_q.h>
#include <deal.II/fe/mapping_q.h>
#include <deal.II/fe/fe_simplex_p.h>
#include <deal.II/fe/mapping_fe.h>

#include <deal.II/base/multithread_info.h>
#include <thread>
#include <fstream>
#include <iostream>

namespace PlateWithHole
{
  using namespace dealii;

  template <int dim>
  class ElasticProblem
  {
    public:
      ElasticProblem();
      void run();

    private:
      void setup_system();
      void assemble_system();
      void solve();
      void refine_grid();
      void output_results(const unsigned int cycle) const;

      Triangulation<dim> triangulation;
      DoFHandler<dim> dof_handler;

      const FESystem<dim> fe;
      const MappingFE<dim> mapping;

      AffineConstraints<double> constraints;

      SparsityPattern sparsity_pattern;
      SparseMatrix<double> system_matrix;

      Vector<double> solution;
      Vector<double> system_rhs;
      const double right_edge_face;
      const double L;
      const double T;
      const double R;
  };

  template <int dim>
  void right_hand_side(const std::vector<Point<dim>> &points,
                       std::vector<Tensor<1, dim>> &values,
                       const double right_edge_face)
  {
    AssertDimension(values.size(), points.size());
    Assert(dim >=2, ExcNotImplemented());
    for (unsigned int point_n = 0; point_n < points.size(); ++point_n)
    {
      if (std::abs(points[point_n][0] - right_edge_face) < 1e-12)
        values[point_n][0] = 1.0;
      else
        values[point_n][0] = 0.0;

      if (dim > 1)
        values[point_n][1] = 0.0;
      if (dim > 2)
        values[point_n][2] = 0.0;
    }
  }

  template <int dim>
  ElasticProblem<dim>::ElasticProblem()
    : dof_handler(triangulation)
    , fe(FE_SimplexP<dim>(2) ^ dim)
    , mapping(FE_SimplexP<dim>(2))
    , right_edge_face(0.2)
    , L(1.0)
    , T(0.1)
    , R(0.15)
  {}

  template <int dim>
  void ElasticProblem<dim>::setup_system()
  {
    dof_handler.distribute_dofs(fe);
    solution.reinit(dof_handler.n_dofs());
    system_rhs.reinit(dof_handler.n_dofs());

    constraints.clear();
    DoFTools::make_hanging_node_constraints(dof_handler, constraints);
    VectorTools::interpolate_boundary_values(dof_handler,
                                             types::boundary_id(2),
                                             Functions::ZeroFunction<dim>(dim),
                                             constraints);

    // Close constraints before using them to build sparsity pattern or assemble
    constraints.close();

    DynamicSparsityPattern dsp(dof_handler.n_dofs(), dof_handler.n_dofs());
    DoFTools::make_sparsity_pattern(dof_handler, dsp, constraints, false);
    sparsity_pattern.copy_from(dsp);

    system_matrix.reinit(sparsity_pattern);
  }

  template <int dim>
  void ElasticProblem<dim>::assemble_system()
  {
    const QGaussSimplex<dim> quadrature_formula(fe.degree + 1);

    FEValues<dim> fe_values(mapping, fe, quadrature_formula, update_values | update_gradients | update_quadrature_points | update_JxW_values);
    const QGaussSimplex<dim - 1> face_quadrature_formula(fe.degree + 1);
    FEFaceValues<dim> fe_face_values(mapping,
                                     fe,
                                     face_quadrature_formula,
                                     update_values | update_quadrature_points | update_JxW_values);

    const unsigned int dofs_per_cell = fe.n_dofs_per_cell();

    FullMatrix<double> cell_matrix(dofs_per_cell, dofs_per_cell);
    Vector<double> cell_rhs(dofs_per_cell);

    std::vector<types::global_dof_index> local_dof_indices(dofs_per_cell);

    std::vector<double> lambda_values(quadrature_formula.size());
    std::vector<double> mu_values(quadrature_formula.size());

    Functions::ConstantFunction<dim> lambda(1.), mu(1.);

    std::vector<Tensor<1, dim>> rhs_values(quadrature_formula.size());

    for (const auto &cell : dof_handler.active_cell_iterators())
    {
      fe_values.reinit(cell);

      cell_matrix = 0;
      cell_rhs = 0;

      lambda.value_list(fe_values.get_quadrature_points(), lambda_values);
      mu.value_list(fe_values.get_quadrature_points(), mu_values);
      right_hand_side(fe_values.get_quadrature_points(), rhs_values, right_edge_face);

      for (const unsigned int i : fe_values.dof_indices())
      {
        const unsigned int component_i = fe.system_to_component_index(i).first;
        for (const unsigned int j : fe_values.dof_indices())
        {
          const unsigned int component_j = fe.system_to_component_index(j).first;
          for (const unsigned int q_point : fe_values.quadrature_point_indices())
          {
            cell_matrix(i, j) += (fe_values.shape_grad(i, q_point)[component_i] * 
                                  fe_values.shape_grad(j, q_point)[component_j] * 
                                  lambda_values[q_point] 
                                  + 
                                  fe_values.shape_grad(i, q_point)[component_j] * 
                                  fe_values.shape_grad(j, q_point)[component_i] * 
                                  mu_values[q_point] 
                                  + 
                                  ((component_i == component_j) ? 
                                   (fe_values.shape_grad(i, q_point) * 
                                   fe_values.shape_grad(j, q_point) * mu_values[q_point]) : 0)) * 
                                   fe_values.JxW(q_point);
          }
        }
      }

      for (const unsigned int i : fe_values.dof_indices())
      {
        const unsigned int component_i = fe.system_to_component_index(i).first;
        for (const unsigned int q_point : fe_values.quadrature_point_indices())
        {
          cell_rhs(i) += fe_values.shape_value(i, q_point) * rhs_values[q_point][component_i] * fe_values.JxW(q_point);
        }
      }

      // Neumann traction on right boundary (LOADED_XL, boundary_id = 3)
      for (unsigned int face_no = 0; face_no < cell->n_faces(); ++face_no)
        if (cell->face(face_no)->at_boundary() &&
            cell->face(face_no)->boundary_id() == static_cast<types::boundary_id>(3))
        {
          fe_face_values.reinit(cell, face_no);

          for (const unsigned int q_point : fe_face_values.quadrature_point_indices())
          {
            Tensor<1, dim> traction;
            traction[0] = 1.0; // x-direction traction
            if (dim > 1)
              traction[1] = 0.0;
            if (dim > 2)
              traction[2] = 0.0;

            for (const unsigned int i : fe_values.dof_indices())
            {
              const unsigned int component_i = fe.system_to_component_index(i).first;
              cell_rhs(i) += fe_face_values.shape_value(i, q_point) *
                             traction[component_i] *
                             fe_face_values.JxW(q_point);
            }
          }
        }

      cell->get_dof_indices(local_dof_indices);
      constraints.distribute_local_to_global(cell_matrix, cell_rhs, local_dof_indices, system_matrix, system_rhs);
    }
  }

  template <int dim>
  void ElasticProblem<dim>::solve()
  {
    SolverControl solver_control(5000, 1e-6 * system_rhs.l2_norm());
    SolverCG<Vector<double>> solver(solver_control);

    PreconditionSSOR<SparseMatrix<double>> preconditioner;
    preconditioner.initialize(system_matrix, 1.2);

    solver.solve(system_matrix, solution, system_rhs, preconditioner);

    constraints.distribute(solution);
  }

  template <int dim>
  void ElasticProblem<dim>::refine_grid()
  {
    Vector<float> estimated_error_per_cell(triangulation.n_active_cells());

    KellyErrorEstimator<dim>::estimate(dof_handler,
                                       QGaussSimplex<dim - 1>(fe.degree + 1),
                                       {},
                                       solution,
                                       estimated_error_per_cell);

    // For 3D simplex/mixed meshes, coarsening is not supported in deal.II yet.
    // Only mark for refinement; do not mark for coarsening.
    GridRefinement::refine_and_coarsen_fixed_number(triangulation,
                                                    estimated_error_per_cell,
                                                    0.3,
                                                    0.0);

    // Ensure no cell is marked for coarsening (safety net)
    for (const auto &cell : triangulation.active_cell_iterators())
      if (cell->coarsen_flag_set())
        cell->clear_coarsen_flag();

    triangulation.execute_coarsening_and_refinement();
  }

  template <int dim>
  void ElasticProblem<dim>::output_results(const unsigned int cycle) const
  { 
    DataOut<dim> data_out;

    data_out.attach_dof_handler(dof_handler);

    std::vector<std::string> solution_names;
    switch (dim)
    {
      case 2:
        solution_names.emplace_back("x_displacement");
        solution_names.emplace_back("y_displacement");
        break;
      case 3:
        solution_names.emplace_back("x_displacement");
        solution_names.emplace_back("y_displacement");
        solution_names.emplace_back("z_displacement");
        break;
      default:
        DEAL_II_NOT_IMPLEMENTED();
    }

    data_out.add_data_vector(solution, solution_names);
    data_out.build_patches();

    std::ofstream output("solution-" + std::to_string(cycle) + ".vtk");
    data_out.write_vtk(output);
  }

  template <int dim>
  void ElasticProblem<dim>::run()
  {
    GridIn<dim> grid_in;
    grid_in.attach_triangulation(triangulation);
    std::ifstream input_file("plate_with_hole.msh");
    grid_in.read(input_file, GridIn<dim>::Format::msh);

    // Set manifold_id=4 on all boundary faces with boundary_id=4 (HOLE_WALL)
    for (const auto &cell : triangulation.active_cell_iterators())
      if (cell->at_boundary())
        for (unsigned int f = 0; f < cell->n_faces(); ++f)
          if (cell->face(f)->at_boundary() &&
              cell->face(f)->boundary_id() == static_cast<types::boundary_id>(4))
            cell->face(f)->set_manifold_id(static_cast<types::manifold_id>(4));

    const Point<3> axis_p0(L/2, L/2, 0.0);
    const Point<3> axis_p1(L/2, L/2, T);
    CylindricalManifold<3> curved(axis_p0, axis_p1);

    triangulation.set_manifold(static_cast<types::manifold_id>(4), curved);

    for (unsigned int cycle = 0; cycle < 3; ++cycle)
      {
        std::cout << "Cycle " << cycle << ':' << std::endl;
 
        if (cycle == 0)
          {
            triangulation.refine_global(1);
          }
        else
          refine_grid();
 
        std::cout << "   Number of active cells:       "
                  << triangulation.n_active_cells() << std::endl;
 
        setup_system();
 
        std::cout << "   Number of degrees of freedom: " << dof_handler.n_dofs()
                  << std::endl;
 
        assemble_system();
        solve();
        output_results(cycle);
      }

  }

}

int main()
{
  try
    {
      dealii::MultithreadInfo::set_thread_limit(std::thread::hardware_concurrency());
      std::cout << "Using " << dealii::MultithreadInfo::n_threads() << " threads\n";
      PlateWithHole::ElasticProblem<3> elastic_problem_3d;
      elastic_problem_3d.run();
    }
  catch (std::exception &exc)
    {
      std::cerr << std::endl
                << std::endl
                << "----------------------------------------------------"
                << std::endl;
      std::cerr << "Exception on processing: " << std::endl
                << exc.what() << std::endl
                << "Aborting!" << std::endl
                << "----------------------------------------------------"
                << std::endl;
 
      return 1;
    }
  catch (...)
    {
      std::cerr << std::endl
                << std::endl
                << "----------------------------------------------------"
                << std::endl;
      std::cerr << "Unknown exception!" << std::endl
                << "Aborting!" << std::endl
                << "----------------------------------------------------"
                << std::endl;
      return 1;
    }
 
  return 0;
}