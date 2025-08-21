## FE_Q

```cpp
const FE_Q<2> finite_element(1);
```

在二维情况下，`FE_Q<2>` 表示使用等参的 Lagrange 有限元（Q 型）。构造参数 `1` 表示一次（线性/双线性）多项式；若使用 `FE_Q<2>(2)` 则为二次，依此类推。`FE_Q<3>(1)` 则表示三维一次元。

有限元对象描述了单元的插值阶次与每个单元上的自由度布局，通常与 `DoFHandler` 协同工作，由后者在整个网格上完成自由度编号。

FE_Q定义标量元每个节点放1个自由度（u为一个标量函数）

## DoFHandler

```cpp
dof_handler.distribute_dofs(finite_element);
```

`DoFHandler` 负责根据所选有限元在网格上分配并编号自由度（Degrees of Freedom, DoFs）。它可以：

- 提供全局自由度总数，便于构建刚度矩阵与右端向量；
- 为单元及其顶点/边/面上的 DoF 生成全局编号，建立局部到全局的映射；
- 支持在遍历单元时高效查询相关的编号信息。

