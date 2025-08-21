
# 第 6 步：自适应网格加密与悬挂节点约束

## 概述
在有限元分析中，不同区域对网格精度的需求不同：边界曲率大、解梯度变化快或奇异点附近需要更细的网格，而远离这些区域可以使用较粗的网格。第 6 步演示了如何通过误差估计驱动的自适应细化来自动调配网格密度，并处理细化后产生的悬挂节点约束。

## 误差估计（Error Estimate）
代码：

```cpp
Vector<float> estimated_error_per_cell(triangulation.n_active_cells());

KellyErrorEstimator<dim>::estimate(dof_handler,
                                   QGauss<dim - 1>(fe.degree + 1),
                                   {},
                                   solution,
                                   estimated_error_per_cell);

GridRefinement::refine_and_coarsen_fixed_number(triangulation,
                                                estimated_error_per_cell,
                                                0.3,
                                                0.03);

triangulation.execute_coarsening_and_refinement();
```

解释：
- **误差度量的来源**：`KellyErrorEstimator` 使用基于残差跳跃的经典 Kelly 指标，对每个单元估计解的误差大小。`QGauss<dim - 1>(fe.degree + 1)` 指定对单元面的积分阶次。
- **细化/粗化比例**：`refine_and_coarsen_fixed_number` 会按误差从大到小细化约 30% 的单元，并按误差从小到大粗化约 3% 的单元（比例可按问题难度和计算预算调整）。
- **应用网格变化**：调用 `execute_coarsening_and_refinement()` 真正对网格执行细化和粗化。

这种基于指标的自适应策略能将计算资源集中到“困难区域”，在保持精度的同时显著降低自由度数量和求解时间。

## 悬挂节点的约束（Constraints for hanging nodes）
代码：

```cpp
constraints.clear();
DoFTools::make_hanging_node_constraints(dof_handler, constraints);
VectorTools::interpolate_boundary_values(dof_handler,
                                         types::boundary_id(0),
                                         Functions::ZeroFunction<dim>(),
                                         constraints);
constraints.close();

DynamicSparsityPattern dsp(dof_handler.n_dofs());
DoFTools::make_sparsity_pattern(dof_handler,
                                dsp,
                                constraints,
                                /*keep_constrained_dofs = */ false);

cell->get_dof_indices(local_dof_indices);
constraints.distribute_local_to_global(
  cell_matrix, cell_rhs, local_dof_indices, system_matrix, system_rhs);
```

解释：
- **为何出现悬挂节点**：非均匀细化会让相邻单元的尺寸不同，小单元在与大单元相接的面中点产生“悬挂节点”。这些自由度不能独立存在，必须被约束为相邻自由度的线性组合（节点必须落在相邻面/线段上），才能保证解的连续性与收敛性。
- **约束的构建**：
  - `make_hanging_node_constraints` 自动生成悬挂节点的线性约束；
  - `interpolate_boundary_values` 叠加边界条件（此处为 `id=0` 的齐次 Dirichlet）；
  - `close()` 冻结并组装约束，使其可用于后续矩阵/向量构造与分配；
  - `make_sparsity_pattern(..., constraints, ...)` 在稀疏模式中考虑约束，得到正确的稀疏结构；
  - 组装时使用 `constraints.distribute_local_to_global(...)`，将单元矩阵/右端项在装配到全局系统时自动应用约束。

借助仿射约束（AffineConstraints），deal.II 能在装配与求解阶段一致地处理受限自由度，避免手工修改矩阵行列或后处理修正，保证算法的鲁棒性与可维护性。

## 何时需要深入理解这些算法？
- **自定义细化准则**：需要根据误差指示器以外的物理量（应力、流线、边界层厚度等）驱动细化时。
- **复杂边界条件/多物理场**：非齐次 Dirichlet、混合边界（Neumann/Robin）或耦合问题中，约束与装配顺序更复杂。
- **高阶单元与非匹配网格**：高阶 FE 或强不规则细化时，约束图更复杂，需要理解其生成与代数影响。
- **性能/可扩展性优化**：在大规模并行、矩阵自由方法或自定义预条件器中，细化与约束会影响内存布局与收敛特性。

在常见椭圆型问题中，以上接口已足以高质量完成自适应计算；当需要更高可控性或研究型扩展时，深入理解其数值与实现细节会更有价值。
