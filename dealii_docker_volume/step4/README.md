# step4

**简介**：基于 deal.II 的示例/练习项目。

**主要文件**：
- `step-4.cc`
- `solution-2d.vtk`
- `solution-3d.vtk`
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

**输出**：生成的 `vtk`/`vtu` 等结果保存在本目录。


