## Step 3 学习笔记

### 类 `Step3`

代码：

```cpp
class Step3
{
public:
  Step3();
  void run();

private:
  void make_grid();
  ...
};
```

说明：
- **class 定义**: `Step3` 类的接口与实现的外部入口。
- **public**: 对外可见的方法（如构造函数 `Step3()`、`run()`）。
- **private**: 仅类内可见的方法与数据（如 `make_grid()` 等内部方法、成员变量）。

### 构造函数 `Step3::Step3()`

代码：

```cpp
Step3::Step3() : fe(1), dof_handler(triangulation) {}
```

说明：
- **职责**: 在对象创建时初始化成员，建立类的不变式。
- **成员初始化列表**: 将 `fe` 初始化为一次（线性）元，将 `dof_handler` 绑定到 `triangulation`。
- 其他成员（如 `triangulation`、`sparsity_pattern`、`system_matrix`、`solution`、`system_rhs`）使用默认构造。

### `reinit`

代码：

```cpp
system_matrix.reinit(sparsity_pattern);
solution.reinit(dof_handler.n_dofs());
system_rhs.reinit(dof_handler.n_dofs());
```

说明：
- **作用**: 根据自由度数量和稀疏结构，设置矩阵与向量的尺寸与内部存储。
- **常见顺序**: 先用 `dof_handler` 分配自由度并构造 `sparsity_pattern`，再用其初始化 `system_matrix`，并用 `n_dofs()` 设定向量大小。

### `QGauss<2>`

代码：

```cpp
const QGauss<2> quadrature_formula(fe.degree + 1);
```

说明：
- **作用**: 高斯数值积分公式，提供积分点与权重。
- **二维**: `<2>` 表示在二维单元上积分。
- **阶数选择**: `fe.degree + 1` 是常用配置，能准确积分到相应多项式次数。

### `FEValues`

代码：

```cpp
FEValues<2> fe_values(
  fe,
  quadrature_formula,
  update_values | update_gradients | update_JxW_values
);
```

说明：
- **用途**: 在二维单元上预计算并缓存有限元形函数值、梯度等，用于装配时快速访问。
- **参数含义**:
  - `fe`: 使用的有限元（如 `FE_Q<2>`），决定形函数族与维度。
  - `quadrature_formula`: 积分公式（如 `QGauss<2>`），决定积分点与权重。
  - `update_values | update_gradients | update_JxW_values`: 指定需要预计算的量。
    - `update_values`: 形函数值 `φ_i(x_q)`。
    - `update_gradients`: 物理坐标下的梯度 `∇φ_i(x_q)`。
    - `update_JxW_values`: 每个积分点的 `JxW(q)`，即雅可比行列式乘以权重。

使用方式提示：
- 在单元循环中先调用 `fe_values.reinit(cell);`。
- 然后可用 `fe_values.shape_value(i, q)`、`fe_values.shape_grad(i, q)`、`fe_values.JxW(q)` 进行装配。