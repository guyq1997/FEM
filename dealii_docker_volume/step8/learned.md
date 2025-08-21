## FESystem 与 FE_Q：概念与用法梳理

### 核心要点
- **`FE_Q` 是标量有限元空间**：定义在每个单元上的拉格朗日空间，不等于网格/单元。
- **网格/单元来自 `Triangulation`**：几何与拓扑由网格决定；曲率由 `MappingQ` 等映射控制。
- **向量值未知量通过组合得到**：`FESystem(FE_Q(k), dim)` 或语法糖 `FE_Q(k) ^ dim`。
- **弹性问题使用向量值元素**：位移是维数为 `dim` 的向量场。

### 概念区分
- **网格与单元**
  - 来源：`Triangulation`（单元类型可为四边形/六面体、三角形/四面体等）。
  - 几何映射：可选 `MappingQ` 控制曲线/曲面近似精度。
- **有限元（插值空间）**
  - 标量元素：`FE_Q<dim>(k)`（张量积多项式族 Qk），`fe.n_components() == 1`。
  - 向量元素：`FESystem<dim>(FE_Q<dim>(k), dim)` 或 `FE_Q<dim>(k) ^ dim`，`fe.n_components() == dim`。

### 何时使用
- **标量问题（如 Poisson/Laplace）**：使用标量元 `FE_Q`。
- **向量问题（如线性弹性）**：使用向量元 `FESystem` 或 `^ dim`。

### 名称中的“Q”
- “Q” 表示超立方体参考单元：2D 为四边形，3D 为六面体，对应张量积多项式族。
- 若网格为三角形/四面体：通常使用 `FE_SimplexP`（Pk）。

### 直观理解
- 在同一网格上：标量元每个形函数节点放 1 个自由度；向量元放 `dim` 个（每个分量一个）。

### 小例子
```cpp
// 标量：二次 Q2
FE_Q<2> fe_scalar(2);

// 向量：二维位移 Q2^2（两分量）
FESystem<2> fe_vec(FE_Q<2>(2), 2);
// 等价语法糖
auto fe_vec2 = FE_Q<2>(2) ^ 2;

// 组件数
// fe_scalar.n_components() == 1
// fe_vec.n_components()     == 2
```

## value_list

- `lambda.value_list(fe_values.get_quadrature_points(), lambda_values)`：
  在所有求积点上记录对应的 λ（标量场），结果写入 `lambda_values`（长度通常为 `n_q_points` 的标量数组）。
- `right_hand_side(fe_values.get_quadrature_points(), rhs_values)`：
  在所有求积点上评估体力项/右端项 `f`（通常为向量场），结果写入 `rhs_values`（长度为 `n_q_points` 的向量数组，如 `Tensor<1,dim>`）。

简要函数签名：
```cpp
function.value_list(const std::vector<Point<dim>> &points,
                    std::vector<T>               &values);
```
- 传入点：`fe_values.get_quadrature_points()`（当前单元的物理坐标）。
- 输出值：`values` 中给出函数在这些点上的取值。
- 目的：确保你拿到的是“与装配积分同一批求积点”的函数值，便于与形函数值/梯度一起进行数值积分。
```cpp
      cell_matrix(i, j) +=
        (fe_values.shape_grad(i, q_point)[component_i] *
         fe_values.shape_grad(j, q_point)[component_j] *
         lambda_values[q_point]);
```
- 那么在后续需要`lambda`相乘，这个函数就会返回该积分点对应的` lambda `值。
提示：面积分时使用 `fe_face_values.get_quadrature_points()` 方式相同。

## system_to_component_index

片段示意：
```cpp
for (const unsigned int i : fe_values.dof_indices())
{
  const unsigned int component_i = fe.system_to_component_index(i).first;
  for (const unsigned int j : fe_values.dof_indices())
  {
    const unsigned int component_j = fe.system_to_component_index(j).first;
    for (const unsigned int q_point : fe_values.quadrature_point_indices())
    {
      cell_matrix(i, j) +=
        (fe_values.shape_grad(i, q_point)[component_i] *
         fe_values.shape_grad(j, q_point)[component_j] *
         lambda_values[q_point]);
    }
  }
}
```

解释：
- `fe.system_to_component_index(i)` 返回一个 `std::pair<unsigned int, unsigned int>`。
  - `.first` 是分量索引（component index），取值范围 `0..n_components-1`，指明该局部 DoF 属于哪个分量（如位移的 x/y/[z]）。
  - `.second` 是其在“标量基单元”中的基函数索引（base index）。
- `i`、`j` 是本单元的局部 DoF/形函数索引，不是“全局 DoF 号”，也不等同于“网格节点”。
- `fe_values.shape_grad(i, q_point)` 返回向量（每个分量对应形函数对相应物理坐标的导数）。通过下标 `[component_i]`/`[component_j]` 可选取对应分量以参与装配。

要取某个 DoF 的“数值”（系数），应先获取全局 DoF 号再从解向量读取：
```cpp
cell->get_dof_indices(local_dof_indices);
const double value_i = solution(local_dof_indices[i]);
```

这样区分“分量信息（component）”与“系数数值（value）”，可避免装配时概念混淆。

# mappingq1

代码：
const QGauss<dim> quadrature_formula(fe.degree + 1);

FEValues<dim> fe_values(fe,
                        quadrature_formula,
                        update_values | update_gradients |
                          update_quadrature_points | update_JxW_values);
解释：
在这份代码里虽然没有显式写出 MappingQ1，但它实际上是被默认使用的。
FEValues 这个构造函数在未传入映射参数时，会使用默认映射，即一阶几何映射（历史上为 MappingQ1，在较新版本等价于 MappingQGeneric(1)）。
本例的网格是 GridGenerator::hyper_cube（直边直面），用一阶几何映射已足够精确，因此无需显式指定。

## 何时需要显式传入 Mapping？

有曲线/高阶几何边界（例如圆、圆弧，或设置了 manifold）的情况。
使用高阶有限元并希望等参几何映射（几何阶数与形函数阶数匹配）。
想让输出或误差估计按照高阶几何来处理。
示例（如需显式使用高阶映射）：
#include <deal.II/fe/mapping_q.h>
// ...
MappingQ<dim> mapping(fe.degree);
FEValues<dim> fe_values(mapping, fe, quadrature_formula, update_values | update_gradients |
                        update_quadrature_points | update_JxW_values);
同时，DataOut 也可传入相同的映射（或使用 build_patches(mapping, fe.degree)）以获得与几何一致的输出。

## 何时需要mappingq2？
用 MappingQ1 也完全能计算二阶拉格朗日形函数（FE_Q(2)）的梯度；梯度计算不依赖几何映射的阶数能不能“算”，而是影响“算出来的几何与积分是否足够准确”。
只有当几何是曲边/曲面（或设置了 manifold）且你希望维持高阶收敛、降低几何误差时，才“需要”用 MappingQ(2)（等参思想：几何阶数匹配形函数阶数）。
高阶mapping不只是“更好画网格”。MappingQ(2)的核心作用是提供二次几何映射，用于数值积分与梯度变换时的几何精度；更好的可视化只是顺带收益。