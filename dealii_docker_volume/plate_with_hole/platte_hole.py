"""
三维带贯通圆孔的矩形平板几何与网格（Gmsh Python API）

功能概述：
- 构造一块长宽为 L、厚度为 T 的矩形平板（坐标范围：x∈[0,L], y∈[0,L], z∈[0,T]）。
- 在平板中心（x=L/2, y=L/2）沿 z 方向开一个半径为 R 的贯通圆孔。
- 自动识别并标记各个边界面为 Physical Groups，以便后续求解器施加边界条件：
  - 体：`SOLID`
  - x=0 面：`FIXED_X0`（可施加夹紧约束）
  - x=L 面：`LOADED_XL`（可施加均匀拉伸载荷或位移）
  - 孔壁：`HOLE_WALL`（自由面）
  - 其余自由面：`Y0_FREE`、`YL_FREE`、`Z0_FREE`、`ZT_FREE`
- 在孔附近使用 Ball 场进行网格加密（`lc_near` 与 `lc_far`）。
- 生成三维四面体网格并导出到 `plate_with_hole.msh`。

使用方法：
- 直接运行（默认 L=1.0, T=0.1, R=0.15）：
    python platte_hole/ph.py -nopopup

- 可以通过命令行参数覆盖默认值（脚本内部解析，无需传给 gmsh）：
    python platte_hole/ph.py -L 2.0 -T 0.2 -R 0.3 -lc_far 0.3 -lc_near 0.05 -nopopup

注：本脚本使用 OpenCASCADE 内核（`occ`）进行布尔运算；Gmsh 版本为 4.14 时，Ball 场半径选项名为 `Radius`。
"""

import sys
import gmsh


def _get_arg_value(flag: str, default: float) -> float:
    """从命令行参数中读取数值型参数。

    - flag: 参数标志（例如 "-L"、"-T"、"-R"、"-lc_far"、"-lc_near"）。
    - default: 未提供该参数时的默认值。

    返回解析得到的 float 数值；若解析失败则返回默认值。
    """
    try:
        if flag in sys.argv:
            idx = sys.argv.index(flag)
            return float(sys.argv[idx + 1])
    except Exception:
        pass
    return default


def _near(a: float, b: float, tol: float) -> bool:
    """判断 a 与 b 是否在给定容差 tol 内近似相等。"""
    return abs(a - b) <= tol


def main() -> None:
    # 仅将空 argv 传给 Gmsh，避免 Gmsh 将脚本自定义参数误判为其内部选项并报警告
    gmsh.initialize([])
    gmsh.model.add("plate_with_hole")

    # ------------------------------
    # 1) 几何参数（单位自定，如米）
    # ------------------------------
    L = _get_arg_value("-L", 1.0)    # 平板长度（x）与宽度（y）
    T = _get_arg_value("-T", 0.1)    # 厚度（z）
    R = _get_arg_value("-R", 0.15)   # 圆孔半径

    # ------------------------------
    # 2) 网格特征尺寸设置
    # ------------------------------
    lc_far = _get_arg_value("-lc_far", max(L, T) / 8.0)  # 远离孔区域的目标单元尺寸
    lc_near = _get_arg_value("-lc_near", R / 6.0)        # 孔附近的目标单元尺寸（更细）

    occ = gmsh.model.occ

    # ------------------------------
    # 3) 建模：矩形平板与贯通圆孔
    # ------------------------------
    # 3.1 创建矩形盒（x:[0,L], y:[0,L], z:[0,T]）
    box_tag = occ.addBox(0.0, 0.0, 0.0, L, L, T)

    # 3.2 在中心位置（cx, cy）创建沿 +z 方向的圆柱，用于切除形成孔洞
    cx, cy = L / 2.0, L / 2.0
    cyl_tag = occ.addCylinder(cx, cy, 0.0, 0.0, 0.0, T, R)

    # 3.3 布尔差：盒体减去圆柱体，得到带孔的体
    out, _ = occ.cut([(3, box_tag)], [(3, cyl_tag)], removeObject=True, removeTool=True)
    if not out:
        raise RuntimeError("Boolean cut failed; resulting volume is empty.")
    vol_tag = out[0][1]

    occ.synchronize()

    # ------------------------------
    # 4) 边界面分类与物理分组
    # ------------------------------
    # 利用每个面的包围盒（Bounding Box）来判定其属于哪一侧边界：
    # - 若 xmin≈xmax≈0      → x=0 面（FIXED_X0）
    # - 若 xmin≈xmax≈L      → x=L 面（LOADED_XL）
    # - 若 ymin≈ymax≈0/L    → y=0/L 面（自由）
    # - 若 zmin≈zmax≈0/T    → z=0/T 面（自由）
    # - 其余曲面即为孔壁（HOLE_WALL）
    tol = 1e-9 + 1e-6 * max(L, T, R)

    faces = gmsh.model.getBoundary([(3, vol_tag)], oriented=False, recursive=False)
    fixed_x0 = []
    loaded_xL = []
    y0 = []
    yL = []
    z0 = []
    zT = []
    hole = []

    for dim, tag in faces:
        assert dim == 2
        xmin, ymin, zmin, xmax, ymax, zmax = occ.getBoundingBox(2, tag)

        if _near(xmin, 0.0, tol) and _near(xmax, 0.0, tol):
            fixed_x0.append(tag)
        elif _near(xmin, L, tol) and _near(xmax, L, tol):
            loaded_xL.append(tag)
        elif _near(ymin, 0.0, tol) and _near(ymax, 0.0, tol):
            y0.append(tag)
        elif _near(ymin, L, tol) and _near(ymax, L, tol):
            yL.append(tag)
        elif _near(zmin, 0.0, tol) and _near(zmax, 0.0, tol):
            z0.append(tag)
        elif _near(zmin, T, tol) and _near(zmax, T, tol):
            zT.append(tag)
        else:
            hole.append(tag)

    # 定义物理分组，便于在有限元求解器中基于组名施加材料/载荷/约束
    pg_vol = gmsh.model.addPhysicalGroup(3, [vol_tag])
    gmsh.model.setPhysicalName(3, pg_vol, "SOLID")

    if fixed_x0:
        pg_fx0 = gmsh.model.addPhysicalGroup(2, fixed_x0)
        # Physical group id 2
        gmsh.model.setPhysicalName(2, pg_fx0, "FIXED_X0")
    if loaded_xL:
        # Physical group id 3
        pg_xL = gmsh.model.addPhysicalGroup(2, loaded_xL)
        gmsh.model.setPhysicalName(2, pg_xL, "LOADED_XL")
    if hole:
        # Physical group id 4
        pg_hole = gmsh.model.addPhysicalGroup(2, hole)
        gmsh.model.setPhysicalName(2, pg_hole, "HOLE_WALL")
    if y0:
        pg_y0 = gmsh.model.addPhysicalGroup(2, y0)
        gmsh.model.setPhysicalName(2, pg_y0, "Y0_FREE")
    if yL:
        pg_yL = gmsh.model.addPhysicalGroup(2, yL)
        gmsh.model.setPhysicalName(2, pg_yL, "YL_FREE")
    if z0:
        pg_z0 = gmsh.model.addPhysicalGroup(2, z0)
        gmsh.model.setPhysicalName(2, pg_z0, "Z0_FREE")
    if zT:
        pg_zT = gmsh.model.addPhysicalGroup(2, zT)
        gmsh.model.setPhysicalName(2, pg_zT, "ZT_FREE")

    # ------------------------------
    # 5) 网格加密：Ball 场
    # ------------------------------
    # 在以孔中心为球心、半径为 2.5*R 的球域内设定较小的目标单元尺寸（VIn=lc_near），
    # 球域外采用较大的尺寸（VOut=lc_far），以获得孔边应力集中区域更高的网格分辨率。
    ball = gmsh.model.mesh.field.add("Ball")
    gmsh.model.mesh.field.setNumber(ball, "VIn", lc_near)
    gmsh.model.mesh.field.setNumber(ball, "VOut", lc_far)
    # gmsh 4.14 expects 'Radius' (not 'R') for Ball field radius
    gmsh.model.mesh.field.setNumber(ball, "Radius", 2.5 * R)
    gmsh.model.mesh.field.setNumber(ball, "XCenter", cx)
    gmsh.model.mesh.field.setNumber(ball, "YCenter", cy)
    gmsh.model.mesh.field.setNumber(ball, "ZCenter", T / 2.0)
    gmsh.model.mesh.field.setAsBackgroundMesh(ball)

    # ------------------------------
    # 6) 网格生成与导出
    # ------------------------------
    # 生成三维网格并导出为 .msh 文件。
    gmsh.model.mesh.generate(3)

    # 写出网格；若不加 -nopopup，可在 Gmsh GUI 中交互查看
    gmsh.write("plate_with_hole.msh")

    if "-nopopup" not in sys.argv:
        gmsh.fltk.run()

    gmsh.finalize()


if __name__ == "__main__":
    main()


