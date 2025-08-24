# plate_with_hole_step18

**简介**：带孔板问题（Step-18 变体，含应力/并行输出）。

**主要文件**：
- `plate_with_hole.cc`
- `plate_with_hole_stress.cc`（应力后处理版本）
- `plate_with_hole_hex.msh`
- `solution_*.vtu` / `solution_*.pvtu` / `solution.pvd`
- `CMakeLists.txt`
- `learned.md`：本练习的知识要点总结（若存在）

**构建与运行**：
- **Docker**：见上级 `README.md` 的运行指引。
- **本地**：
```bash
cmake .
make -j8
make run
```

**说明**：`*.pvtu`/`*.vtu` 为并行输出；如需只导出位移或应力，请在源码中切换变量输出。


