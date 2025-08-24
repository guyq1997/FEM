# Problem Statement
练习题二：带孔平板拉伸（应力集中问题）
问题描述

本练习模拟含中心圆孔的平板在单轴拉伸载荷下的应力集中现象。几何模型为一块矩形平板（例如长度和宽度均为 $L$，厚度为 $T$），其中央贯通一个圆形孔洞（半径为 $R$）。材料同样采用线弹性各向同性材料。边界条件方面，一侧端面（例如 $x=0$ 平面）施加固定约束（可简化为该面上所有位移分量为零，模拟夹具夹紧）；相对的另一侧端面（$x=L$ 平面）施加均匀拉伸载荷（例如沿$x$方向的恒定拉应力或位移控制的拉伸）。其余外表面（包括平板的上下表面以及孔壁表面）均为自由表面（无外力作用）。期望观察到的物理现象是：平板在拉伸载荷下整体伸长，且由于孔的存在，在孔洞周边会出现应力集中（应力显著高于远场应力）。特别地，孔洞水平方向两侧边缘处将出现最大的拉应力（经典Kirsch解预测应力约为名义应力的3倍）。仿真应显示孔边缘附近的应力分布不均以及平板的形变（孔径略有变化，平板略收缩变窄的泊松效应等）。

# deal.II step-18 并行计算

本文档总结了 deal.II 教程 step-18 中关于并行计算的要点。step-18 是对 step-17 的并行化升级，旨在通过分布式计算提高求解效率，并解决了 step-17 中存在的两个主要瓶颈中的一个：
1.  **输出瓶颈**：避免了在多处理器计算后，仅由单个处理器负责输出结果而导致的串行等待。
2.  **内存瓶颈**：每个prossesor还是得到整个网格和dofs。
---

## 要点一：析构函数与资源管理

在 `TopLevel` 类的定义中，析构函数 `~TopLevel()` 确保了资源的正确释放。

```cpp
template <int dim>
TopLevel<dim>::~TopLevel()
{
  dof_handler.clear();
}
```

其主要作用是清空 `dof_handler`。这是一种良好的编程实践，可以防止在上一个对象销毁后，其内部状态（如自由度信息）泄露到下一次计算中，确保每次求解都在一个干净的环境中开始。

## 要点二：分布式网格与DoF管理

并行计算的基础是使用支持分布式的网格类型：`parallel::distributed::Triangulation`。

这种网格类型结合相关工具，可以方便地管理分布在各个处理器上的自由度（DoF）。

```cpp
dof_handler.distribute_dofs(fe);
locally_owned_dofs = dof_handler.locally_owned_dofs();
locally_relevant_dofs = DoFTools::extract_locally_relevant_dofs(dof_handler);
```

-   `distribute_dofs(fe)`: 将自由度分配给所有参与计算的处理器。
-   `locally_owned_dofs()`: 获取当前处理器所“拥有”的自由度集合。求解器主要负责计算这些自由度的值。
-   `extract_locally_relevant_dofs()`: 获取当前处理器进行本地计算所需的“相关”自由度。这不仅包括它所拥有的自由度，还包括一些“幽灵自由度”（Ghost DoFs）——即那些由其他处理器拥有，但对于当前处理器上的单元计算（如组装矩阵）所必需的自由度。

## 要点三：MPI 通信器

`MPI_Comm` 是 MPI（Message Passing Interface）的核心组件，是实现处理器间通信的基础。

```cpp
MPI_Comm mpi_communicator;
```

在 deal.II 中，通常通过 `Utilities::MPI::MPI_InitFinalize` 来初始化 MPI 环境，并获得一个全局的通信器 `MPI_COMM_WORLD`。这个通信器管理着所有参与计算的进程，并负责它们之间的任务分配和数据交换。没有它，并行计算将无法进行。

## 要点四：并行线性代数库 PETSc

在并行环境中，全局的矩阵和向量也必须是分布式的。deal.II 通过 `PETScWrappers` 模块集成了强大的 PETSc 库来处理并行线性代数运算。

```cpp
PETScWrappers::MPI::SparseMatrix system_matrix;
PETScWrappers::MPI::Vector       solution;
PETScWrappers::MPI::Vector       system_rhs;
```

这些 PETSc 的封装类定义的矩阵和向量能够被透明地分布到不同处理器上。每个处理器只存储和计算矩阵和向量的一部分。标准的 C++ 容器（如 `std::vector`）不具备这种分布式能力，因此在并行计算中必须使用这类特殊的数据结构。

## 要点五：并行向量solution的使用流程

并行向量（如 `solution`）在求解过程中的使用涉及多个步骤，并且需要区分本地解和带有“幽灵”元素的全局解。

1.  **定义并行向量**
    `solution` 向量从一开始就被定义为并行的 PETSc 向量，因为它需要汇集所有处理器的计算结果。此外，我们还需要一个额外的向量 `solution_with_ghosts` 用于存储包含幽灵元素的解。
    ```cpp
    PETScWrappers::MPI::Vector solution;
    PETScWrappers::MPI::Vector solution_with_ghosts;
    ```

2.  **施加边界条件**
    在组装（assemble）过程中，`solution` 向量的首次使用是施加狄利克雷边界条件。
    ```cpp
    std::map<types::global_dof_index, double> boundary_values;
    VectorTools::interpolate_boundary_values(dof_handler,
                                             types::boundary_id(1),
                                             Functions::ZeroFunction<dim>(dim),
                                             boundary_values);
    MatrixTools::apply_boundary_values(boundary_values,
                                       system_matrix,
                                       solution,
                                       system_rhs,
                                       false);
    ```
    对于狄利克雷边界，解的值是已知的（例如位移为零），因此需要直接将这些已知值写入 `solution` 向量的对应位置。

3.  **求解线性系统**
    求解器（如 CG）计算出各个处理器所拥有的自由度的解，并存入 `solution` 向量。
    ```cpp
    cg.solve(system_matrix, solution, system_rhs, preconditioner);
    ```

4.  **分发解与更新幽灵元素**
    求解后，需要进行后续处理，例如处理悬挂节点约束和准备输出。
    ```cpp
    constraints.distribute(solution);
    solution_with_ghosts = solution;
    solution_with_ghosts.update_ghost_values();
    ```
    -   `constraints.distribute(solution)`: 将解分发到悬挂节点。
    -   `solution_with_ghosts = solution`: 将计算得到的本地解复制到一个新向量中。
    -   `update_ghost_values()`: 关键步骤。`solution` 中只包含每个处理器拥有的自由度的值。然而，在进行后处理（如计算应力、可视化）时，往往需要用到相邻单元的数据，而这些单元可能属于其他处理器。此函数通过 MPI 通信，从其他处理器获取所需的“幽灵”自由度的值，并填充到 `solution_with_ghosts` 中，使其成为一个包含完整局部信息的向量，从而方便后续操作。

  
## 本构关系
  Assembly system 
  严格按照这个四阶刚度张量的公式进行数值计算。Cijkl​=λδij​δkl​+μ(δik​δjl​+δil​δjk​).
  其中有一个小技巧，就是
  δij*εjk=εik。利用这个小技巧，即可直接推出Cijkl乘以εkl的公式。

## 数值积分点数量选取
判断原则（快速记忆版）
体积分（梯度·梯度的拉普拉斯/弹性型双线性型）：形函数导数是次数 k−1，乘积是 2k−2。要精确积分需 1D 高斯点数 n 满足 2n−1 ≥ 2k−2 → n ≥ k。实践上常用 n = k+1，曲面/曲边更安全。
面积分（t·v）：形函数值次数 k。若仿射单元，2n−1 ≥ k → n ≥ ceil((k+1)/2)。但为稳健，面上也常用 n = k+1。
有曲几何/高阶映射 p_map（你是 2）：建议 n ≥ max(k+1, p_map+1)。再保守一点用 k+2。
你的设置
体积分：QGauss<dim>(k+1) = QGauss<dim>(3)，对 FE_Q(2) 足够且稳健。
面积分：QGauss<dim-1>(k+1) = 3 点/方向，也很好；你现在又用了法向量，保持 k+1 更保险。

## 网格对比/收敛检验
两种收敛判定方法对比
相邻网格 QoI 相对差（AMR/Uniform 通用）
判据: |Q_{k+1} − Q_k| / |Q_{k+1}| < tol，连续满足 m 次即收敛
前提: 无需固定细化率；AMR/Uniform 都能用
优点: 简单稳健、实现和计算都便宜；直接回答“数值解是否稳定/收敛”
缺点: 给的是“相邻层差”，不是相对真解的误差；未必反映真实误差大小
适用: 你只关心“数值解收敛”，不追求误差大小与阶次
Richardson 外推（仅适合统一细化）
判据: 用固定细化率 r（常取 2）和三层解估计
观测阶 p、外推值 Q、误差估计 |Q − Q_h|（及相对误差）
前提: 统一细化、至少 3 层网格、且进入渐近区；AMR 下不可靠
优点: 能量化误差、给出收敛阶 p、提供网格无关参考值 Q*
缺点: 依赖固定 r 和稳定的 p；对奇异/未入渐近区问题不稳健；AMR 不直接适用
适用: 需要“误差大小”“收敛阶验证”或基准对比
在你当前代码中的使用方式
切换方法：use_uniform_refinement
false（AMR）：只用相邻差收敛判据
true（Uniform）：在层数≥3时额外给出 p、Q、误差估计
停机参数：qoi_tol（默认 1e-3），min_consecutive_satisfied（默认 2）
如果目标仅是“数值解收敛”，保持 AMR 并用相邻差判据即可；若还想要“误差定量/阶次验证”，用统一细化启用 Richardson。

但要更工程化、可审计，需要配套更稳健的收敛与一致性检查。

## 可视化
在 ParaView 看“变形后物体”
打开 solution.pvd（或任一 solution_XX.pvtu）。
如果 ParaView 已识别出位移为向量，直接用 Filter: Warp By Vector
Vectors 选 Displacement（或你看到的位移向量名）
Scale Factor 调大一点（例如 10–100）方便看形变
如果位移以3个标量存在（你项目里是 x_displacement/y_displacement/z_displacement）：
先加 Filter: Calculator
Attribute Type: Point Data
Result Array Name: u
Expression: iHat*x_displacement + jHat*y_displacement + kHat*z_displacement
Apply
再加 Filter: Warp By Vector
Vectors 选 u
调整 Scale Factor
上色显示
Coloring 选 u 的 Magnitude（或原本位移向量的 Magnitude），点 “Rescale to Data Range”。
需要看形变后的网格：Display → Representation 选 Surface With Edges。
在 ParaView 看“应力/压力”（不改代码的做法）
你的场里只有位移，要在 ParaView 里“后处理”得到应力：
计算位移梯度
Filter: Gradient Of Unstructured DataSet
Input Scalars/Vector 选刚才的向量 u
生成的 Gradients 是 3×3 张量（∂u_i/∂x_j）
得到小应变张量
用 Filter: Python Calculator（推荐，表达式更方便）
Result Array Name: eps
Expression（对称化）：0.5*(Gradients + transpose(Gradients))
计算 Cauchy 应力（线弹性，已知 λ, μ）
再加一个 Python Calculator
Result Array Name: sigma
设常数：lam = 1.0; mu = 1.0（与你代码中 Lame 参数一致）
Expression：lam*trace(eps)*I + 2.0*mu*eps
计算等效应力（von Mises）
Python Calculator
Result Array Name: von_mises
Expression（简洁实现）：von_mises(sigma)（ParaView 支持内置的 von_mises 对对称张量）
上色：Coloring 选 von_mises，Rescale
看关键处（如孔边或加载面）
Filter: Extract Surface（提取表面），再 Clip 或 Threshold 限定区域
如果要看“法向压力/牵引”t = σ·n：
对表面使用 Filter: Generate Surface Normals 得到 Normals
Python Calculator：traction = dot(sigma, Normals)；若要法向分量：pressure_n = dot(traction, Normals)；上色显示 pressure_n
