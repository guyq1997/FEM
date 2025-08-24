#include <deal.II/base/quadrature_lib.h>
#include <deal.II/base/function.h>
#include <deal.II/base/tensor.h>
#include <deal.II/base/multithread_info.h>

#include <deal.II/lac/vector.h>
#include <deal.II/lac/full_matrix.h>
#include <deal.II/lac/affine_constraints.h>
#include <deal.II/lac/dynamic_sparsity_pattern.h>
#include <deal.II/lac/sparsity_tools.h>

#include <deal.II/grid/tria.h>
#include <deal.II/grid/grid_generator.h>
#include <deal.II/grid/grid_refinement.h>
#include <deal.II/grid/grid_in.h>
#include <deal.II/grid/manifold_lib.h>
#include <deal.II/grid/grid_out.h>


#include <deal.II/dofs/dof_handler.h>
#include <deal.II/dofs/dof_tools.h>

#include <deal.II/numerics/vector_tools.h>
#include <deal.II/numerics/matrix_tools.h>
#include <deal.II/numerics/data_out.h>
#include <deal.II/numerics/error_estimator.h>

#include <deal.II/fe/fe_values.h>
#include <deal.II/fe/fe_system.h>
#include <deal.II/fe/fe_q.h>
#include <deal.II/fe/mapping_q.h>
#include <deal.II/fe/fe_simplex_p.h>
#include <deal.II/fe/mapping_fe.h>

#include <deal.II/base/conditional_ostream.h>
#include <deal.II/base/mpi.h>
#include <deal.II/lac/petsc_vector.h>
#include <deal.II/lac/petsc_sparse_matrix.h>
#include <deal.II/lac/petsc_solver.h>
#include <deal.II/lac/petsc_precondition.h>
#include <deal.II/grid/grid_tools.h>
#include <deal.II/dofs/dof_renumbering.h>

#include <deal.II/distributed/tria.h>
#include <deal.II/distributed/grid_refinement.h>

#include <thread>
#include <fstream>
#include <iostream>
#include <cmath>

namespace PlateWithHole
{
  using namespace dealii;

  template <int dim>
  class ElasticProblem
  {
    public:
      ElasticProblem();
      ~ElasticProblem();
      void run();

    private:
      void setup_system();
      void assemble_system();
      unsigned int solve();
      void refine_grid();
      void output_results(const unsigned int cycle) const;
      double compute_solution_L2_norm() const;
      void compute_stress_field(std::vector<PETScWrappers::MPI::Vector> &stress_components) const;

      // MPI Communicator的作用是让多个处理器之间能够互相沟通，传输数据，以及传递它们需要计算的部分。
      MPI_Comm mpi_communicator;
      
      // n_mpi_processes: 总共有多少个处理器
      // this_mpi_process: 当前处理器是第几个
      const unsigned int n_mpi_processes;
      const unsigned int this_mpi_process;

      // 输出流，用于输出信息
      ConditionalOStream pcout;

      parallel::distributed::Triangulation<dim> triangulation;
      const FESystem<dim> fe;
      DoFHandler<dim> dof_handler;

      
      const MappingQ<dim> mapping;

      // 用于处理网格中的悬点约束
      AffineConstraints<double> hanging_node_constraints;

      // 用于存储系统矩阵以及向量，方便使用PETSc进行并行计算
      PETScWrappers::MPI::SparseMatrix system_matrix;
 
      PETScWrappers::MPI::Vector solution;
      PETScWrappers::MPI::Vector system_rhs;

      // 并行局部/相关自由度集合与带ghost的解向量
      IndexSet locally_owned_dofs;
      IndexSet locally_relevant_dofs;
      PETScWrappers::MPI::Vector solution_with_ghosts;

      const double right_edge_face;
      const double L;
      const double T;
      const double R;

      double previous_solution_norm;
      double last_estimated_error;
      // Convergence control
      const double qoi_tol; // relative tolerance for QoI convergence
      const unsigned int min_consecutive_satisfied; // require repeated satisfaction
      unsigned int consecutive_qoi_satisfied;
      // Convergence study helpers
      std::vector<double> qoi_values;
      const double refinement_ratio; // r between cycles for uniform refinement
      const bool use_uniform_refinement; // true: refine_global(1), false: adaptive
  };

  template <int dim>
  class RightHandSide : public Function<dim>
  {
    public:
      virtual void vector_value(const Point<dim> & /*p*/,
                                Vector<double> &values) const override
      {
        AssertDimension(values.size(), dim);
        Assert(dim >=2, ExcInternalError());

        // Zero body force
        values[0] = 0.0;

        if (dim > 1)
          values[1] = 0.0;
        if (dim > 2)
          values[2] = 0.0;
      }

      virtual void
          vector_value_list(const std::vector<Point<dim>> &points,
                            std::vector<Vector<double>>   &value_list) const override
          {
            const unsigned int n_points = points.size();
       
            AssertDimension(value_list.size(), n_points);
       
            for (unsigned int p = 0; p < n_points; ++p)
              RightHandSide<dim>::vector_value(points[p], value_list[p]);
          }
  };

  template <int dim>
  ElasticProblem<dim>::ElasticProblem()
    : mpi_communicator(MPI_COMM_WORLD)
    , n_mpi_processes(Utilities::MPI::n_mpi_processes(mpi_communicator))
    , this_mpi_process(Utilities::MPI::this_mpi_process(mpi_communicator))
    , pcout(std::cout, (this_mpi_process == 0))
    , triangulation(MPI_COMM_WORLD)
    , fe(FE_Q<dim>(2) ^ dim)
    , dof_handler(triangulation)
    , mapping(2)
    , right_edge_face(0.2)
    , L(1.0)
    , T(0.1)
    , R(0.15)
    , previous_solution_norm(-1.0)
    , last_estimated_error(-1.0)
    , qoi_tol(1e-3)
    , min_consecutive_satisfied(2)
    , consecutive_qoi_satisfied(0)
    , qoi_values()
    , refinement_ratio(2.0)
    , use_uniform_refinement(false)
  {}

  template <int dim>
  ElasticProblem<dim>::~ElasticProblem()
  {
    dof_handler.clear();
  }


  template <int dim>
  void ElasticProblem<dim>::setup_system()
  {
    dof_handler.distribute_dofs(fe);

    locally_owned_dofs = dof_handler.locally_owned_dofs();
    locally_relevant_dofs = DoFTools::extract_locally_relevant_dofs(dof_handler);

    hanging_node_constraints.clear();
    hanging_node_constraints.reinit(locally_owned_dofs, locally_relevant_dofs);
    DoFTools::make_hanging_node_constraints(dof_handler, hanging_node_constraints);
    hanging_node_constraints.close();

    DynamicSparsityPattern dsp(locally_relevant_dofs);
    DoFTools::make_sparsity_pattern(dof_handler, dsp, hanging_node_constraints, false);
    SparsityTools::distribute_sparsity_pattern(dsp,
                                               locally_owned_dofs,
                                               mpi_communicator,
                                               locally_relevant_dofs);

    system_matrix.reinit(locally_owned_dofs,
                         locally_owned_dofs,
                         dsp,
                         mpi_communicator);

    solution.reinit(locally_owned_dofs, mpi_communicator);
    system_rhs.reinit(locally_owned_dofs, mpi_communicator);
    solution_with_ghosts.reinit(locally_owned_dofs, locally_relevant_dofs, mpi_communicator);
  }

  template <int dim>
  void ElasticProblem<dim>::assemble_system()
  {
    const QGauss<dim> quadrature_formula(fe.degree + 1);
    FEValues<dim> fe_values(mapping, fe, quadrature_formula, update_values | update_gradients | update_quadrature_points | update_JxW_values);
    
    const QGauss<dim - 1> face_quadrature_formula(fe.degree + 1);
    FEFaceValues<dim> fe_face_values(mapping,
                                     fe,
                                     face_quadrature_formula,
                                     update_values | update_quadrature_points | update_JxW_values | update_normal_vectors);

    const unsigned int dofs_per_cell = fe.n_dofs_per_cell();

    FullMatrix<double> cell_matrix(dofs_per_cell, dofs_per_cell);
    Vector<double> cell_rhs(dofs_per_cell);

    std::vector<types::global_dof_index> local_dof_indices(dofs_per_cell);

    std::vector<double> lambda_values(quadrature_formula.size());
    std::vector<double> mu_values(quadrature_formula.size());

    Functions::ConstantFunction<dim> lambda(1.), mu(1.);

    RightHandSide<dim>          right_hand_side;
    std::vector<Vector<double>> rhs_values(quadrature_formula.size(), Vector<double>(dim));
 

    for (const auto &cell : dof_handler.active_cell_iterators())
      if (cell->is_locally_owned())
    {
      fe_values.reinit(cell);

      cell_matrix = 0;
      cell_rhs = 0;

      lambda.value_list(fe_values.get_quadrature_points(), lambda_values);
      mu.value_list(fe_values.get_quadrature_points(), mu_values);
     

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

      right_hand_side.vector_value_list(fe_values.get_quadrature_points(),
      rhs_values);

      for (const unsigned int i : fe_values.dof_indices())
      {
        const unsigned int component_i = fe.system_to_component_index(i).first;
        for (const unsigned int q_point : fe_values.quadrature_point_indices())
        {
          cell_rhs(i) += fe_values.shape_value(i, q_point) * rhs_values[q_point][component_i] * fe_values.JxW(q_point);
        }
      }

      // Neumann traction on right boundary (LOADED_XL, boundary_id = 2)
      for (unsigned int face_no = 0; face_no < cell->n_faces(); ++face_no)
        if (cell->face(face_no)->at_boundary() &&
            cell->face(face_no)->boundary_id() == static_cast<types::boundary_id>(2))
        {
          fe_face_values.reinit(cell, face_no);

          for (const unsigned int q_point : fe_face_values.quadrature_point_indices())
          {
            const Tensor<1, dim> n = fe_face_values.normal_vector(q_point);
            const double p = 0.1;
            const Tensor<1, dim> traction = p * n; // normal traction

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
      hanging_node_constraints.distribute_local_to_global(cell_matrix, cell_rhs, local_dof_indices, system_matrix, system_rhs);
      }

    system_matrix.compress(VectorOperation::add);
    system_rhs.compress(VectorOperation::add);

    std::map<types::global_dof_index, double> boundary_values;
    VectorTools::interpolate_boundary_values(dof_handler,
                                             types::boundary_id(1),
                                             Functions::ZeroFunction<dim>(dim),
                                             boundary_values);
    MatrixTools::apply_boundary_values(boundary_values,
                                       system_matrix,
                                       solution,
                                       system_rhs,
                                      true);
  }

  template <int dim>
  unsigned int ElasticProblem<dim>::solve()
  {
    SolverControl solver_control(solution.size(), 1e-8 * system_rhs.l2_norm());
    PETScWrappers::SolverCG cg(solver_control);

    PETScWrappers::PreconditionBlockJacobi preconditioner(system_matrix);

    cg.solve(system_matrix, solution, system_rhs, preconditioner);

    hanging_node_constraints.distribute(solution);
    solution_with_ghosts = solution;
    solution_with_ghosts.update_ghost_values();

    return solver_control.last_step();
  }

  template <int dim>
  void ElasticProblem<dim>::refine_grid()
  {
    Vector<float> estimated_error_per_cell(triangulation.n_active_cells());

    KellyErrorEstimator<dim>::estimate(dof_handler,
                                       QGauss<dim - 1>(fe.degree + 1),
                                       {},
                                       solution_with_ghosts,
                                       estimated_error_per_cell);

    last_estimated_error = estimated_error_per_cell.l2_norm();
    pcout << "   Kelly error (L2):              " << last_estimated_error << std::endl;

    parallel::distributed::GridRefinement::refine_and_coarsen_fixed_fraction(triangulation,
                                                                              estimated_error_per_cell,
                                                                              0.3,
                                                                              0.0);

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

    data_out.add_data_vector(solution_with_ghosts, solution_names);

    // 计算并输出应力场
    std::vector<PETScWrappers::MPI::Vector> stress_components;
    compute_stress_field(stress_components);
    
    std::vector<std::string> stress_names;
    switch (dim)
    {
      case 2:
        stress_names.emplace_back("stress_xx");
        stress_names.emplace_back("stress_yy");
        stress_names.emplace_back("stress_xy");
        break;
      case 3:
        stress_names.emplace_back("stress_xx");
        stress_names.emplace_back("stress_yy");
        stress_names.emplace_back("stress_zz");
        stress_names.emplace_back("stress_xy");
        stress_names.emplace_back("stress_xz");
        stress_names.emplace_back("stress_yz");
        break;
      default:
        DEAL_II_NOT_IMPLEMENTED();
    }
    
    // 添加应力分量到输出
    for (unsigned int i = 0; i < stress_names.size(); ++i)
      data_out.add_data_vector(stress_components[i], stress_names[i]);

    std::vector<unsigned int> partition_int(triangulation.n_active_cells());
    GridTools::get_subdomain_association(triangulation, partition_int);
    const Vector<double> partitioning(partition_int.begin(), partition_int.end());
    data_out.add_data_vector(partitioning, "partitioning");

    data_out.build_patches(mapping);

    const std::string pvtu_filename = data_out.write_vtu_with_pvtu_record("./",
                                        "solution",
                                        cycle,
                                        mpi_communicator,
                                        2);
    if (this_mpi_process == 0)
      {
        static std::vector<std::pair<double, std::string>> times_and_names;
        times_and_names.emplace_back(cycle, pvtu_filename);
        std::ofstream pvd_output("solution.pvd");
        DataOutBase::write_pvd_record(pvd_output, times_and_names);
      }
  }

  template <int dim>
  double ElasticProblem<dim>::compute_solution_L2_norm() const
  {
    Vector<float> cellwise_errors(triangulation.n_active_cells());
    VectorTools::integrate_difference(mapping,
                                      dof_handler,
                                      solution_with_ghosts,
                                      Functions::ZeroFunction<dim>(dim),
                                      cellwise_errors,
                                      QGauss<dim>(fe.degree + 1),
                                      VectorTools::L2_norm);
    double local_sq = 0.0;
    for (unsigned int i = 0; i < cellwise_errors.size(); ++i)
      local_sq += static_cast<double>(cellwise_errors[i]) * static_cast<double>(cellwise_errors[i]);
    const double global_sq = Utilities::MPI::sum(local_sq, mpi_communicator);
    return std::sqrt(global_sq);
  }

  template <int dim>
  void ElasticProblem<dim>::compute_stress_field(std::vector<PETScWrappers::MPI::Vector> &stress_components) const
  {
    // 应力张量有dim*(dim+1)/2个独立分量 (对称张量存储)
    // 2D: σxx, σyy, σxy (3个分量)
    // 3D: σxx, σyy, σzz, σxy, σxz, σyz (6个分量)  
    const unsigned int n_stress_components = (dim == 2) ? 3 : 6;
    
    // 初始化应力分量向量 (不带ghost元素，只用locally_owned_dofs)
    stress_components.clear();
    stress_components.resize(n_stress_components);
    for (unsigned int i = 0; i < n_stress_components; ++i)
      stress_components[i].reinit(locally_owned_dofs, mpi_communicator);
    
    const QGauss<dim> quadrature_formula(fe.degree + 1);
    FEValues<dim> fe_values(mapping, fe, quadrature_formula, 
                           update_values | update_gradients | update_quadrature_points);
    
    const Functions::ConstantFunction<dim> lambda(1.), mu(1.);
    std::vector<double> lambda_values(quadrature_formula.size());
    std::vector<double> mu_values(quadrature_formula.size());
    
    std::vector<types::global_dof_index> local_dof_indices(fe.n_dofs_per_cell());
    
    for (const auto &cell : dof_handler.active_cell_iterators())
      if (cell->is_locally_owned())
      {
        fe_values.reinit(cell);
        cell->get_dof_indices(local_dof_indices);
        
        lambda.value_list(fe_values.get_quadrature_points(), lambda_values);
        mu.value_list(fe_values.get_quadrature_points(), mu_values);
        
        // 在单元的第一个积分点计算应力
        const unsigned int q = 0;
        
        // 计算应变张量 ε = 1/2(∇u + (∇u)^T)
        Tensor<2, dim> strain;
        for (unsigned int comp_i = 0; comp_i < dim; ++comp_i)
          for (unsigned int comp_j = 0; comp_j < dim; ++comp_j)
          {
            strain[comp_i][comp_j] = 0;
            for (unsigned int k = 0; k < fe.n_dofs_per_cell(); ++k)
            {
              const unsigned int comp_k = fe.system_to_component_index(k).first;
              if (comp_k == comp_i)
                strain[comp_i][comp_j] += 0.5 * solution_with_ghosts(local_dof_indices[k]) * 
                                         fe_values.shape_grad(k, q)[comp_j];
              if (comp_k == comp_j)
                strain[comp_i][comp_j] += 0.5 * solution_with_ghosts(local_dof_indices[k]) * 
                                         fe_values.shape_grad(k, q)[comp_i];
            }
          }
        
        // 计算应力张量 σ = λ*tr(ε)*I + 2*μ*ε
        const double trace_strain = trace(strain);
        Tensor<2, dim> stress;
        for (unsigned int comp_i = 0; comp_i < dim; ++comp_i)
          for (unsigned int comp_j = 0; comp_j < dim; ++comp_j)
          {
            stress[comp_i][comp_j] = 2.0 * mu_values[q] * strain[comp_i][comp_j];
            if (comp_i == comp_j)
              stress[comp_i][comp_j] += lambda_values[q] * trace_strain;
          }
        
        // 将应力分量分配到所有节点的自由度上 (只写入locally_owned的dofs)
        for (unsigned int i = 0; i < fe.n_dofs_per_cell(); ++i)
        {
          const unsigned int comp_i = fe.system_to_component_index(i).first;
          const types::global_dof_index global_dof = local_dof_indices[i];
          
          // 只在本地拥有的自由度上写入
          if (locally_owned_dofs.is_element(global_dof))
          {
            // 存储应力分量 (按Voigt记法)
            if (dim == 2)
            {
              if (comp_i == 0) // x分量的节点
              {
                stress_components[0][global_dof] = stress[0][0]; // σxx
                stress_components[1][global_dof] = stress[1][1]; // σyy  
                stress_components[2][global_dof] = stress[0][1]; // σxy
              }
            }
            else if (dim == 3)
            {
              if (comp_i == 0) // x分量的节点
              {
                stress_components[0][global_dof] = stress[0][0]; // σxx
                stress_components[1][global_dof] = stress[1][1]; // σyy
                stress_components[2][global_dof] = stress[2][2]; // σzz
                stress_components[3][global_dof] = stress[0][1]; // σxy
                stress_components[4][global_dof] = stress[0][2]; // σxz
                stress_components[5][global_dof] = stress[1][2]; // σyz
              }
            }
          }
        }
      }
      
    // 压缩向量
    for (unsigned int i = 0; i < n_stress_components; ++i)
      stress_components[i].compress(VectorOperation::insert);
  }

  template <int dim>
  void ElasticProblem<dim>::run()
  {
    GridIn<dim> grid_in;
    grid_in.attach_triangulation(triangulation);
    std::ifstream input_file("plate_with_hole_hex.msh");
    grid_in.read(input_file, GridIn<dim>::Format::msh);

    // Defer setting cylindrical manifold until after first refinement

    for (unsigned int cycle = 0; cycle < 6; ++cycle)
      {
        std::cout << "Cycle " << cycle << ':' << std::endl;
 
        if (cycle == 0)
          {
            // triangulation.refine_global(1);

            // Now set manifold_id=3 on HOLE_WALL faces and attach the manifold
            for (const auto &cell : triangulation.active_cell_iterators())
              if (cell->at_boundary())
                for (unsigned int f = 0; f < cell->n_faces(); ++f)
                  if (cell->face(f)->at_boundary() &&
                      cell->face(f)->boundary_id() == static_cast<types::boundary_id>(3))
                    cell->face(f)->set_manifold_id(static_cast<types::manifold_id>(3));

            const Point<3> axis_p0(L/2, L/2, 0.0);
            const Point<3> axis_p1(L/2, L/2, T);
            static CylindricalManifold<3> curved(axis_p0, axis_p1);
            triangulation.set_manifold(static_cast<types::manifold_id>(3), curved);
          }
        else
          {
            if (use_uniform_refinement)
              triangulation.refine_global(1);
            else
              refine_grid();
          }
 
        std::cout << "   Number of active cells:       "
                  << triangulation.n_active_cells() << std::endl;
 
        setup_system();
 
        std::cout << "   Number of degrees of freedom: " << dof_handler.n_dofs()
                  << std::endl;
 
        assemble_system();
        const unsigned int n_iterations = solve();
        pcout << "   Solver converged in " << n_iterations << " iterations."
        << std::endl;

        // QoI-based convergence via Richardson: Q = ||u||_{L2(Ω)}
        const double qoi_l2 = compute_solution_L2_norm();
        qoi_values.push_back(qoi_l2);
        pcout << "   QoI L2(u):                     " << qoi_l2 << std::endl;
        bool converged_this_cycle = false;
        if (qoi_values.size() >= 2)
          {
            const double qk   = qoi_values[qoi_values.size()-1];
            const double qkm1 = qoi_values[qoi_values.size()-2];
            const double diff_last = std::abs(qk - qkm1);
            const double denom = std::max(std::abs(qk), 1e-16);
            const double rel_diff = diff_last / denom;
            pcout << "   |Q_h - Q_{h/2}|:               " << diff_last << "  (rel " << rel_diff << ")" << std::endl;

            // Prefer Richardson estimate if uniform refinement and have 3 levels
            if (use_uniform_refinement && qoi_values.size() >= 3)
              {
                const double qkm2 = qoi_values[qoi_values.size()-3];
                const double num = std::abs(qkm1 - qkm2);
                const double den = std::abs(qk - qkm1);
                if (den > 0)
                  {
                    const double p = std::log(num/den) / std::log(refinement_ratio);
                    const double denom_r = (std::pow(refinement_ratio, p) - 1.0);
                    if (std::abs(denom_r) > 1e-14)
                      {
                        const double q_extrap = qk + (qk - qkm1) / denom_r;
                        const double est_err  = std::abs(q_extrap - qk);
                        const double rel_est  = est_err / std::max(std::abs(q_extrap), 1e-16);
                        pcout << "   Observed order p (QoI):        " << p << std::endl;
                        pcout << "   Richardson Q*:                 " << q_extrap << std::endl;
                        pcout << "   Est. |Q* - Q_h|:               " << est_err << "  (rel " << rel_est << ")" << std::endl;
                        converged_this_cycle = (rel_est < qoi_tol);
                      }
                    else
                      {
                        converged_this_cycle = (rel_diff < qoi_tol);
                      }
                  }
                else
                  {
                    converged_this_cycle = (rel_diff < qoi_tol);
                  }
              }
            else
              {
                converged_this_cycle = (rel_diff < qoi_tol);
              }
          }

        if (converged_this_cycle)
          ++consecutive_qoi_satisfied;
        else
          consecutive_qoi_satisfied = 0;

        if (consecutive_qoi_satisfied >= min_consecutive_satisfied)
          {
            pcout << "   QoI convergence satisfied " << consecutive_qoi_satisfied
                  << " consecutive cycles (tol=" << qoi_tol << "). Stopping." << std::endl;
            output_results(cycle);
            break;
          }
        output_results(cycle);
      }

  }

}

int main(int argc, char **argv)
{
  try
    {
      using namespace dealii;
      using namespace PlateWithHole;

      Utilities::MPI::MPI_InitFinalize mpi_initialization(argc, argv, 1);

      ElasticProblem<3> elastic_problem_3d;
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