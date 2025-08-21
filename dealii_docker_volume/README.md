# deal.ii Docker Volume 使用教程

> 本文档旨在帮助你在 **macOS** 上快速拉取并运行 `deal.ii` Docker 镜像，  
> 并将本地文件夹挂载为 **Docker Volume**，以便容器中的代码能即时读写，  
> 你也能在本机直接查看输出结果。

---

## 目录

1. [先决条件](#先决条件)  
2. [快速开始](#快速开始)  
   - 2.1 [拉取镜像](#21-拉取镜像)  
   - 2.2 [启动容器并挂载卷](#22-启动容器并挂载卷)  
3. [编译 / 运行代码](#编译--运行代码)  
4. [查看与管理结果](#查看与管理结果)  
5. [常见问题](#常见问题)  

---

## 先决条件

| 组件            | 最低版本 | 说明                       |
| --------------- | -------- | -------------------------- |
| macOS           | 10.15+   | 推荐使用 **Terminal** 或 [Cursor](https://cursor.sh) |
| Docker Desktop  | 4.x      | 已启用 **Rosetta** 的 Apple Silicon 同样适用 |
| `deal.ii` 镜像      | 最新版   | 若本地无镜像，将在第 2 步拉取 |

---

## 快速开始

### 本地跑
本地如果安装了dealii，可以直接跑。
```bash
cmake -DDEAL_II_DIR=/Users/guyuqiang/dealii-candi/deal.II-v9.7.0/lib/cmake/deal.II
```

### 2.1 拉取镜像

打开 **Terminal**（或 Cursor）并执行：(https://github.com/dealii/dealii/wiki/Getting-deal.II)

```bash
docker pull <registry>/deal.ii:latest
```

如果你已经拥有最新镜像，可跳过此步骤。

### 2.2 启动容器并挂载卷

假设你希望把当前目录 `$(pwd)` 作为卷映射到容器内的 `/workspace`：

```bash
docker run -it --rm --user root -v /Users/guyuqiang/deal.ii_learn/dealii_docker_volume:/work -w /work dealii/dealii:master-jammy bash
```

Windows:
```bash
docker run -it --rm --user root -v C:\Users\GYQ\Documents\GitHub\FEM:/work -w /work dealii/dealii:master-jammy bash
```


- `--user root` 让你在容器内拥有写权限

如需为容器分配（或限制）更多 CPU，以提升编译/仿真速度，可添加 `--cpus` 参数。建议为系统保留 1-2 个核心，当前机器有 10 核，推荐给容器分配 8：

```bash
docker run -it --rm \
  --user root \
  --cpus=8 \
  -e DEAL_II_NUM_THREADS=8 \
  -v /Users/guyuqiang/deal.ii_learn/dealii_docker_volume:/work \
  -w /work \
  dealii/dealii:master-jammy bash
```

说明：
- `--cpus=8` 将容器可用 CPU 上限设为 8（可按需调整）
- `-e DEAL_II_NUM_THREADS=8` 建议与 CPU 数一致，限制 deal.ii 内部线程数，避免过度并行

---

## 编译 / 运行代码

容器启动后，你已位于 `/work`。根据项目实际需要，依次执行：

```bash
cmake .
make
make run
```

所有输出（日志、模型、图表等）都会写入同一挂载目录，因此能在 macOS Finder / VS Code 等工具中即时查看。

如需更快的并行编译与运行（与上文 `--cpus`/`DEAL_II_NUM_THREADS` 对应调整）：

```bash
cmake .
make -j8   # 与分配的 CPU 数匹配，例如 8
DEAL_II_NUM_THREADS=8 make run   # 或已在 docker run 时通过 -e 设定
```

---

## 查看与管理结果

| 场景 | 操作 |
| ---- | ---- |
| 查看实时日志 | 直接在容器交互终端中观察标准输出 |
| 打开生成的文件（报告、图像） | 在 macOS 上进入挂载目录，使用你熟悉的应用程序查看 |
| 停止容器 | 在终端中按 `Ctrl-D` 或输入 `exit` |
| 重新进入已停止的容器 | `docker start -ai deal.ii` |
| 清理容器与卷 | `docker rm deal.ii`（删除容器）<br/>`docker volume prune`（慎用） |

---

## 常见问题

| 问题 | 解决办法 |
| ---- | -------- |
| 容器内缺少编译工具或依赖？ | 通过 `apt-get` / `pip` 在容器内安装，或在 Dockerfile 中添加。 |
| 文件权限错误 (Permission denied)？ | 确保使用 `--user root` 或在容器内 `chown` 目标目录。 |
| 挂载目录为空 / 无法同步？ | 检查 `-v` 参数路径是否正确；重新挂载或重启 Docker Desktop。 |

---

如有其他疑问或改进建议，欢迎提交 Issue 或 PR。祝你使用愉快！