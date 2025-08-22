"""
三维带贯通圆孔的矩形平板网格（六面体为主，Gmsh Python API）

思路：
- 先在二维面（矩形-圆盘）上生成四边形为主的网格（recombine + 背景场加密），
  再沿厚度方向分层挤出 Nz 层，得到六面体为主的 3D 网格。

功能概述：
- 构造一块长宽为 L、厚度为 T 的矩形平板（x∈[0,L], y∈[0,L], z∈[0,T]），中心有半径为 R 的贯通圆孔。
- 使用 OpenCASCADE 布尔：Rectangle − Disk（2D）→ 挤出 Nz 层。
- 自动创建 Physical Groups：
  - 体：`SOLID`
  - 面：`FIXED_X0`、`LOADED_XL`、`Y0_FREE`、`YL_FREE`、`Z0_FREE`、`ZT_FREE`、`HOLE_WALL`

使用方法：
- 默认（L=1.0, T=0.1, R=0.15, Nz=2）：
    python platte_hole/platte_hole_rec.py -nopopup
- 自定义：
    python platte_hole/platte_hole_rec.py -L 2.0 -T 0.2 -R 0.2 -Nz 12 -lc_far 0.25 -lc_near 0.05 -nopopup
"""

import sys
import gmsh
import math


def _get_arg_value(flag: str, default: float) -> float:
    """从命令行读取数值参数。"""
    try:
        if flag in sys.argv:
            i = sys.argv.index(flag)
            return float(sys.argv[i + 1])
    except Exception:
        pass
    return default


def _near(a: float, b: float, tol: float) -> bool:
    """判断 a 与 b 是否在容差 tol 内近似相等。"""
    return abs(a - b) <= tol


def main() -> None:
    # 仅传空 argv 给 Gmsh，避免将自定义参数误判为内部选项
    gmsh.initialize([])
    gmsh.model.add("plate_with_hole_3d")

    # ------------------------------
    # 1) 几何与网格参数
    # ------------------------------
    L = _get_arg_value("-L", 1.0)
    T = _get_arg_value("-T", 0.1)
    R = _get_arg_value("-R", 0.15)
    Nz = int(max(1, round(_get_arg_value("-Nz", 2))))
    lc_far = _get_arg_value("-lc_far", max(L, T) / 8.0)
    lc_near = _get_arg_value("-lc_near", max(1e-3, R / 3.0))

    occ = gmsh.model.occ

    # ------------------------------
    # 2) 建模（2D 基底）：矩形面 - 圆盘 = 带孔面域
    # ------------------------------
    rect = occ.addRectangle(0.0, 0.0, 0.0, L, L)
    cx, cy = L / 2.0, L / 2.0
    disk = occ.addDisk(cx, cy, 0.0, R, R)
    out2d, _ = occ.cut([(2, rect)], [(2, disk)], removeObject=True, removeTool=True)
    if not out2d:
        raise RuntimeError("Boolean cut failed; resulting surface is empty.")
    surf_tag = out2d[0][1]
    occ.synchronize()

    # ------------------------------
    # (2.5) 在圆孔圆周上强制更细分段，避免“大角度”面片
    #  - 方案A：启用曲率驱动离散，并设置圆周最少点数
    #  - 方案B：对孔边界的圆弧设置 transfinite 曲线离散
    # ------------------------------
    # 方案A：曲率驱动离散
    gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 1)
    min_circle_points = max(16, int(round(2.0 * math.pi * R / max(1e-9, _get_arg_value("-lc_near", max(1e-3, R / 3.0))))))
    gmsh.option.setNumber("Mesh.MinimumCirclePoints", min_circle_points)

    # 方案B：对孔圆弧设置 transfinite 曲线离散
    # 仅筛选基底面边界中位于圆心邻域内的曲线，近似作为孔边界曲线
    curve_entities = gmsh.model.getBoundary([(2, surf_tag)], oriented=False, recursive=False)
    tol_bbox = 1e-9 + 1e-6 * max(L, T, R)
    hole_curves = []
    for dim1, ctag in curve_entities:
        if dim1 != 1:
            continue
        xmin, ymin, zmin, xmax, ymax, zmax = occ.getBoundingBox(1, ctag)
        if (xmin >= cx - (R + tol_bbox) and xmax <= cx + (R + tol_bbox)
                and ymin >= cy - (R + tol_bbox) and ymax <= cy + (R + tol_bbox)):
            hole_curves.append(ctag)

    if hole_curves:
        # 基于局部目标尺寸估算圆周分段数，且保证至少16段，上限128段
        n_seg = max(16, min(128, int(round(2.0 * math.pi * R / max(1e-9, _get_arg_value("-lc_near", max(1e-3, R / 3.0)))))))
        for ctag in hole_curves:
            gmsh.model.mesh.setTransfiniteCurve(ctag, n_seg)

    # ------------------------------
    # 3) 2D 网格控制（四边形为主）
    # ------------------------------
    ball = gmsh.model.mesh.field.add("Ball")
    gmsh.model.mesh.field.setNumber(ball, "VIn", lc_near)
    gmsh.model.mesh.field.setNumber(ball, "VOut", lc_far)
    gmsh.model.mesh.field.setNumber(ball, "Radius", 2.5 * R)
    gmsh.model.mesh.field.setNumber(ball, "XCenter", cx)
    gmsh.model.mesh.field.setNumber(ball, "YCenter", cy)
    gmsh.model.mesh.field.setNumber(ball, "ZCenter", 0.0)
    gmsh.model.mesh.field.setAsBackgroundMesh(ball)

    gmsh.option.setNumber("Mesh.RecombinationAlgorithm", 2)
    gmsh.option.setNumber("Mesh.RecombineAll", 1)
    gmsh.model.mesh.setRecombine(2, surf_tag)

    # ------------------------------
    # 4) 挤出成 3D（Nz 层）
    # ------------------------------
    ext_out = occ.extrude([(2, surf_tag)], 0.0, 0.0, T, numElements=[Nz], recombine=True)
    occ.synchronize()

    vol_tags = [tag for dim, tag in ext_out if dim == 3]
    if not vol_tags:
        raise RuntimeError("Extrusion did not create a volume.")
    vol_tag = vol_tags[0]

    # ------------------------------
    # 5) 边界识别与 Physical Groups（3D）
    # ------------------------------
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
        xmin, ymin, zmin, xmax, ymax, zmax = occ.getBoundingBox(dim, tag)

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

    pg_vol = gmsh.model.addPhysicalGroup(3, [vol_tag])
    gmsh.model.setPhysicalName(3, pg_vol, "SOLID")

    if fixed_x0:
        pg_fx0 = gmsh.model.addPhysicalGroup(2, fixed_x0, 1)
        gmsh.model.setPhysicalName(2, pg_fx0, "FIXED_X0")
    if loaded_xL:
        pg_xL = gmsh.model.addPhysicalGroup(2, loaded_xL, 2)
        gmsh.model.setPhysicalName(2, pg_xL, "LOADED_XL")
    if hole:
        pg_hole = gmsh.model.addPhysicalGroup(2, hole, 3)
        gmsh.model.setPhysicalName(2, pg_hole, "HOLE_WALL")
    if y0:
        pg_y0 = gmsh.model.addPhysicalGroup(2, y0, 4)
        gmsh.model.setPhysicalName(2, pg_y0, "Y0_FREE")
    if yL:
        pg_yL = gmsh.model.addPhysicalGroup(2, yL, 5)
        gmsh.model.setPhysicalName(2, pg_yL, "YL_FREE")
    if z0:
        pg_z0 = gmsh.model.addPhysicalGroup(2, z0, 6)
        gmsh.model.setPhysicalName(2, pg_z0, "Z0_FREE")
    if zT:
        pg_zT = gmsh.model.addPhysicalGroup(2, zT, 7)
        gmsh.model.setPhysicalName(2, pg_zT, "ZT_FREE")

    # ------------------------------
    # 6) 生成与导出（3D）
    # ------------------------------
    gmsh.model.mesh.generate(3)
    gmsh.write("plate_with_hole_hex.msh")

    if "-nopopup" not in sys.argv:
        gmsh.fltk.run()

    gmsh.finalize()


if __name__ == "__main__":
    main()

