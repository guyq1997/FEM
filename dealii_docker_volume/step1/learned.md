# Triangulation

```cpp
Triangulation<2> triangulation;
```

`Triangulation<2>` refers to creating a variable `triangulation` in a 2-dimensional grid. If you want to create a 3-dimensional grid, you would use `Triangulation<3>`.

# GridGenerator

## shell

```cpp
const Point<2> center(1, 0);
const double   inner_radius = 0.5, outer_radius = 1.0;
GridGenerator::hyper_shell(
  triangulation, center, inner_radius, outer_radius, 10);
```

这个代码的意思是创建一个二维的点，变量名为 `center`，位置在 `(1.0, 0.0)`。
接下来，建立两个 `double` 类型的 `float`，用来表示圆的内径和外径。利用 `GridGenerator` 函数中的 `hyper_shell` 函数建立一个二维的圆环。

建立二维圆环需要五个参数：第一个参数是之前建立的网格变量 `triangulation`；第二、第三和第四个参数是刚才建立的中心点、内径和外径的长度。最后一个参数表示需要将网格分成多少个有限单元。如果输入 `10`，这意味着将圆环等分 `10` 次（切pizza）。

## cube

```cpp
GridGenerator::hyper_cube(triangulation);
triangulation.refine_global(4);
```

如果创建一个 `cube` 的话，那么 `refine` 一次的意思就是说把一个单元格分为四份，也就是割两刀。

## triangle

```cpp
GridGenerator::reference_cell(triangulation,
  ReferenceCells::Triangle);
```

如果我们用这个网格生成器来画一个三角形网格，并对它进行四次细分，它会首先绘制一个三角形单元格。在第一次细分时，这个三角形单元格会被分成四个，然后每一个新的单元格再次被分成四个，如此循环四次。通过这种方式，就可以使用三角形单元格来构建一个更复杂的三角形网格。

## 用triangle画四边形

```cpp
Triangulation<2> triangulation_quad;
GridGenerator::hyper_cube(triangulation_quad);
Triangulation<2> triangulation;
GridGenerator::convert_hypercube_to_simplex_mesh (triangulation_quad,
                                                  triangulation);
```

如果想用三角形单元格来构建一个四方形网格，可以先用四方形单元格画出一个四方形网格，然后再将每个四方形单元格转换成三角形。通过这种方法，可以成功地将四方形单元格转换为三角形单元格。

## 用triangle画圆环

```cpp
Triangulation<2> triangulation_quad;

const Point<2> center(1, 0);
const double   inner_radius = 0.5, outer_radius = 1.0;
GridGenerator::hyper_shell(
  triangulation_quad, center, inner_radius, outer_radius, 10);

Triangulation<2> triangulation;
GridGenerator::convert_hypercube_to_simplex_mesh (triangulation_quad,
                                                  triangulation);
for (const auto i : triangulation_quad.get_manifold_ids())
  if (i != numbers::flat_manifold_id)
    triangulation.set_manifold(i, triangulation_quad.get_manifold(i));
```

这段代码的目的是创建一个由三角形单元构成的圆环网格。
首先，像之前一样，我们使用 `GridGenerator::hyper_shell` 创建一个由四边形单元构成的标准圆环网格，并将其存储在 `triangulation_quad` 中。
然后，我们创建另一个空的三角剖分（`triangulation`）。
接着，使用 `GridGenerator::convert_hypercube_to_simplex_mesh` 函数，我们将 `triangulation_quad` 中的每个四边形单元分割成两个三角形，并将结果存入新的 `triangulation` 中。
最后一步至关重要。`hyper_shell` 函数不仅创建几何形状，还为圆环的内外边界附加了“流形”（manifold）信息，以确保边界是平滑的曲线，而不是多边形折线。
`convert_hypercube_to_simplex_mesh` 函数只转换单元格，不会自动复制这些边界信息。因此，我们需要手动遍历原始网格中的所有流形ID，并将描述曲线边界的流形信息（除了默认的平面流形外）复制到新的三角形网格中。
这样可以确保，即使网格由三角形构成，其圆形边界在后续细化时依然能保持平滑。

# refine grid

```cpp
for (unsigned int step = 0; step < 5; ++step)
  {
    for (const auto &cell : triangulation.active_cell_iterators())
      {
        for (const auto v : cell->vertex_indices())
          {
            const double distance_from_center =
              center.distance(cell->vertex(v));

            if (std::fabs(distance_from_center - inner_radius) <=
                1e-6 * inner_radius)
              {
                cell->set_refine_flag();
                break;
              }
          }
      }

    triangulation.execute_coarsening_and_refinement();
  }
```

首先，我们需要遍历网格中的所有单元，使用有限单元的方法。具体来说，通过每个单元的地址，按照顺序逐一循环遍历每个单元。每个单元包含四个节点。我们需要检查这些节点的坐标，判断它们是否位于内环的边缘上。如果是这样，我们将标记该单元为需要细化。之后，在代码中，我们将对所有被标记的单元进行细化处理。在这里，细化意味着将一个单元格分为两个。在这个代码中，总共需要细化五次。也就是说，每次将边缘上的单元格分成两部分。

我的问题是这个细化是如何进行的？是水平地分还是垂直地分？这让我有些困惑。

---
# 网格细化问题总结 (状态：未解决)

### Q1: 为什么网格细化不像初始生成那样“切披萨”？
**A:** `GridGenerator` 使用**几何驱动**的方式创建初始网格，符合圆环的几何特征。而 `refine` 操作是**拓扑驱动**的，它将单元格视为标准的四边形，并采用标准的分割方法（通常是先横切再竖切），以保证网格质量和数值计算的稳定性。

### Q2: 为什么第一次细化时，单元格被分成了“三个子单元”，而不是四个？
**A:** 这是**选择性细化**的结果。代码只标记了内圈边界上的单元格进行细化。在圆环几何中，一个“披萨片”单元被细化后，内侧部分会分裂成两个小单元，而外侧部分因为不满足细化条件，保持为一个大单元。因此，视觉上呈现出 "2 (内) + 1 (外) = 3" 的效果。

### Q3: 为什么只有红色区域在最后被细化成“两圈”（四个子单元）？
**A:** 这是**网格一致性约束**导致的。
1.  **初始接缝**: 创建圆环时，闭合处的单元格（红色）存在微小的几何不对称。
2.  **误差放大**: 多次迭代细化会放大这个初始的几何差异。
3.  **强制细化**: 在最后一次细化时，为了保证相邻单元的细化等级不超过1（避免不合理的“悬挂节点”），deal.II **强制**细化了红色区域的外侧单元格，而其它区域的外侧单元则无需此操作。

### Q4: 对于有“悬挂节点”的单元格（如浅蓝色），它在计算时有几个节点？
**A:** 在计算中，它仍然被严格视为一个**四节点单元**。那个多出来的“悬挂节点”的值不是一个独立的自由度，而是由它所在边上的**两个真实顶点**通过线性插值**约束**的。这样做是为了保证解在不同细化等级的单元边界上是连续和协调的，是自适应网格能够正确工作的核心机制。
