## dimensional independent

Step 4主要给出一个代码模版，展示Deal.ii的代码不随纬度的变化而有不同。2/3维情况的代码完全相同，用户只需要在将唯独作为一个template 变量，在最后run的时候声明这个dim是多少，就可以了。
- **template<int dim>**：类模板。`dim` 为编译期整型参数（常用 2 或 3），同一份代码可在 2D/3D 间复用；编译器为每个 `dim` 生成独立实例，安全高效。

## 声明/定义分离
```cpp
template <int dim>
class RightHandSide : public Function<dim>
{
public:
  virtual double value(const Point<dim>  &p,
                       const unsigned int component = 0) const override;
};

template <int dim>
double RightHandSide<dim>::value(const Point<dim> &p,
                                 const unsigned int /*component*/) const
{
  double return_value = 0.0;
  for (unsigned int i = 0; i < dim; ++i)
    return_value += 4.0 * std::pow(p[i], 4.0);

  return return_value;
}
```
- 先定义一个函数对象 RightHandSide<dim>，继承 Function<dim>，用来提供 PDE 的体源项 f(x) 接口（ value(...)）。
- 然后具体定义这个类的接口value，返回什么

## Point<dim>

- 含义：`Point<dim>` 表示 \(dim\) 维空间中的一点。
- 常见用法：函数入参 `const Point<dim> &p`。

## deal.II 的 Function 模式

- **继承 `Function<dim>`**：将自定义函数以统一接口提供给库（装配右端项、设置边界/初值等）。
- **virtual + override**：覆盖基类虚函数，启用运行时多态；`override` 帮助编译器校验签名正确。
- **成员函数签名**：
  - `double value(const Point<dim> &p, const unsigned int component = 0) const`
  - `p`：空间点坐标，按常量引用传入，避免拷贝。
  - `component`：默认 0。对标量函数仅第 0 分量有意义；保留接口以兼容向量值函数。
  - 末尾 `const`：不修改对象状态。
  - 返回值：点 `p` 处的函数值。


### RightHandSide<dim>

```cpp
template <int dim>
class RightHandSide : public Function<dim>
{
public:
  double value(const Point<dim> &p,
               const unsigned int component = 0) const override;
};

cell_rhs(i) += (fe_values.shape_value(i, q_index) * // phi_i(x_q)
                right_hand_side.value(x_q) *        // f(x_q)
                fe_values.JxW(q_index));  
```
- **RightHandSide<dim>**：提供体源项 \(f(x)\)。在单元积分装配右端向量时被访问。


### BoundaryValues<dim>

```cpp
template <int dim>
class BoundaryValues : public Function<dim>
{
public:
  double value(const Point<dim> &p,
               const unsigned int component = 0) const override;
};

  VectorTools::interpolate_boundary_values(dof_handler,
                                           types::boundary_id(0),
                                           BoundaryValues<dim>(),
                                           boundary_values);
```
- **BoundaryValues<dim>**：提供狄利克雷边界值 \(g(x)\)，满足 \(u|_{\partial \Omega} = g(x)\)。常与 `VectorTools::interpolate_boundary_values` 等工具配合，将边界值插入对应自由度。



## 设计动机

- **模板化维度**：统一 2D/3D，编译期分派，零运行时开销。
- **标准接口**：继承 `Function<dim>` 与数值工具无缝衔接（装配、插值、投影等）。
- **明确覆写**：通过 `value(...)` 定义问题特定的函数形式，库在需要时多态调用。
- **向量兼容**：保留 `component` 参数，标量/向量值函数接口一致。