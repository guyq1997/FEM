# plate_with_hole_step17

**简介**：带孔板问题（Step-17 变体/练习）。

**主要文件**：
- `plate_with_hole.cc`
- `plate_with_hole_hex.msh`
- `solution-*.vtk`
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

**说明**：本目录使用六面体网格（hex），可根据需要更换/细化网格。


