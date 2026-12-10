# ASTR DCU 构建方案与运行状态

本文记录 ASTR 在曙光 Hygon DCU 平台上的构建路径、运行后端、内存要求和当前验证状态。文档区分“能够构建”和“能够运行”，不把前者当作后者。

## 1. 方案总览

当前涉及四类相互独立的选择：

| 层次 | 方案 | 作用 | 当前状态 |
|---|---|---|---|
| GPU 编程后端 | 原生 CUDA Fortran | 使用 NVHPC CUDA Fortran 编译器 | DCU 不采用 |
| GPU 编程后端 | CUDA 语法的 C++ GPUFusion/DTK | 使用 DTK `dcc`/CUDA 兼容前端生成 DCU 设备代码 | 当前生产构建路径 |
| MPI 数据传输 | `pinned` 主机中转 | GPU 缓冲区与固定页主机缓冲区之间复制，再由 MPI 交换主机缓冲区 | 已进入 ASTR 主程序，DCU MPI 初始化可通过 |
| MPI 数据传输 | `device`/UCX | 让 MPI/UCX 直接处理设备缓冲区 | 当前平台组合未通过，暂不作为生产路径 |
| HDF5 | 系统模块 | 使用平台预装 HDF5 | 当前模块没有匹配的 `h5pfc` |
| HDF5 | GCC12/OpenMPI 自建并行 HDF5 | 与 ASTR 的 GCC12/OpenMPI 构建匹配 | 已构建并用于 ASTR 链接 |

当前实际交付路径是：

```text
DTK 26.04 + C++ GPUFusion
        |
        +-- GCC 12.2 + OpenMPI 4.1.5
        |
        +-- 自建 HDF5 1.12.2 parallel
        |
        +-- ASTR fixed single-temperature mechanism
        |
        +-- pinned MPI halo transport
```

## 2. DCU C++ GPUFusion 构建

### 2.1 工具链

当前构建使用：

| 组件 | 版本/路径 |
|---|---|
| GCC | GCC 12.2.0 |
| MPI | OpenMPI 4.1.5 |
| DTK | 26.04 |
| CUDA 兼容前端 | DTK CUDA wrapper / `nvcc`，底层为 DCU GPUFusion 路径 |
| 目标架构 | `--offload-arch=gfx906` |
| CMake | 平台 CMake 3.20.4 |
| HDF5 | 自建 HDF5 1.12.2，与 GCC12/OpenMPI 匹配 |

HDF5 使用自建版本的原因是平台 HDF5 模块未提供当前 MPI 编译器可直接使用的 `h5pfc`。HDF5 源码构建时必须使用与 ASTR 相同的 MPI 编译包装器：

```text
CC=mpicc
CXX=mpicxx
FC=mpifort
```

### 2.2 CMake 目标拆分

固定机理构建没有把所有 GPU 设备代码一次性塞进主程序，而是拆成多个静态目标：

```text
astr_device_state
        |
        +-- 通用设备状态、设备数组和设备运行时

astr_single_temperature_device
        |
        +-- 单温机理表
        +-- 单温热力学与 ROS-2
        +-- 单温扩散与对流
        +-- CUDA/GPUFusion device-link

astr
        |
        +-- Fortran/MPI 主程序
        +-- single_temperature_runtime.F90
        +-- cmake_device_link.o
        +-- 上述静态库
```

固定机理设备库启用 CUDA separable compilation，并在静态库阶段执行 device-link。主程序仍需执行一次最终设备链接和主机链接。

该拆分解决了早期将通用设备库重复预链接到固定机理库后出现的 CUDA 注册符号重复定义问题，也减少了更换固定机理时的无关重链接。

### 2.3 增量构建规则

DCU 构建必须复用同一个 build 目录：

```text
build_gcc12_20261206_v17/
```

修改单个 CUDA 源文件时，正常情况下只重新编译对应对象、对应 device-link 和最终主程序链接。不能删除 build 目录，也不能复制错误的 `CMakeLists.txt` 覆盖根目录或其他子目录。

```bash
cmake --build <build-dir> --target astr --parallel 8
```

这里的 `--parallel 8` 只影响彼此独立的编译目标。最终 `nvcc`/主机链接是一个链接命令，不能被拆成 8 个独立链接任务。

## 3. 链接内存与时间

### 3.1 已观察到的构建结果

第一次使用约 28.5 GiB 内存的构建作业：

| 作业 | 配置 | 结果 |
|---|---|---|
| `130314264` | 1 节点、8 CPU、1 DCU、约 28 GiB 内存 | 最终 host link 阶段 OOM，峰值 RSS 约 28.7 GiB |
| `130318885` | 1 节点、32 CPU、4 DCU、110 GiB 内存 | 构建成功，耗时 2 h 22 min，峰值 RSS `77087536K`，约 73.5 GiB |

成功二进制：

```text
路径：~/weiph/astr_fixed_mechanism_st4_20261205/build_gcc12_20261206_v17/bin/astr
SHA256：b8b25682914b957cf30d2959cd2d4510cb7759bd32de393d807c452b93b3f99b
```

### 3.2 链接阶段的特点

最终链接命令由 DTK `nvcc` 驱动，输入包括：

- 大量 Fortran 对象文件；
- `cmake_device_link.o`；
- `libastr_device_state.a`；
- `libastr_single_temperature_device.a`；
- HDF5 静态库及其依赖；
- OpenMPI、Fortran runtime 和 GPU runtime。

平台记录显示，最终链接阶段的平均 CPU 使用率接近单核，RSS 持续增长。因此：

- 增加 `--parallel` 不会直接缩短最终链接；
- 增加内存可以避免 OOM，但不一定显著缩短链接时间；
- 后续可单独比较 `GNU ld`、`gold` 和 `lld`，但必须使用独立构建目录或链接副本，不能与正在运行的构建共享输出文件；
- 当前 DCU 成功构建使用的是默认链接路径，没有把 `gold/lld` 写入默认配置。

## 4. MPI 运行后端

### 4.1 pinned 主机中转路径

当前 DCU 代表运行使用：

```text
OMPI_MCA_pml=ob1
OMPI_MCA_btl=self,vader,tcp
OMPI_MCA_osc=pt2pt
OMPI_MCA_coll=^hcoll,ucc
OMPI_MCA_opal_cuda_support=0
ASTR_GPU_HALO_TRANSPORT=pinned
```

数据路径为：

```text
GPU device halo
    -> 固定页 host send buffer
    -> MPI 在 host buffer 之间交换
    -> 固定页 host receive buffer
    -> GPU device halo
```

该路径的优点是对平台 MPI 和 GPU-aware 支持要求较低。当前 4-rank 作业已经能够：

- 完成 MPI 初始化；
- 绑定 4 个 DCU；
- 读取网格和初始场；
- 识别 9 组分 Jachimowski 单温布局；
- 进入 ASTR 主循环。

### 4.2 device/UCX 路径

早期 device MPI 尝试使用平台默认 UCX。平台 UCX 构建信息显示其未启用 ROCm 支持，MPI 初始化阶段出现 UCX wireup/IB assertion，未进入 ASTR 时间推进。

因此当前结论是：

```text
CUDA-aware/device MPI：平台依赖未满足，未准入生产路径
pinned MPI：可作为当前 DCU 的代表运行路径
```

不能仅因为机器有 DCU 或 IB 网络，就把 device MPI 视为可用。需要同时满足：

1. MPI 编译时启用 ROCm/DTK 支持；
2. UCX 或 MPI PML 能识别设备指针；
3. 节点驱动、内核和 P2P/RDMA 路径匹配；
4. ASTR 的 halo、检查点和 I/O 分别通过验证。

## 5. 当前 DCU 运行验证

### 5.1 已完成的运行

| 作业 | 配置 | 结果 |
|---|---|---|
| `130310898` | 4 DCU、4 rank、pinned、`2×2×1` | 初始化通过，首个 128-thread 化学 kernel VMFault |
| `130312569` | 1 DCU、1 rank、pinned | 同一 128-thread 化学 kernel VMFault，排除 MPI/halo 原因 |
| `130326818` | 1 DCU、1 rank、pinned、32-thread 化学 kernel | 仍在 `advance_chemistry` VMFault，AQL 报告非法地址 `0x100000000` |
| `130375462` | 1 DCU、1 rank、pinned、32-thread + block shared ROS-2 workspace | 仍在 `advance_chemistry` VMFault，AQL 报告非法地址 `0xffff00000000` |
| `130392669` | 1 DCU、1 rank、pinned、local device-constant 机理表 | 25 步完成，未出现 VMFault |
| `130393894` | 1 节点、4 DCU、4 rank、`2×2×1`、pinned | 25 步完成，未出现 VMFault |

32-thread 修改后，AQL 工作组已从 128 变为 32，但 private segment 仍为约 `7600` 字节，说明单纯改变工作组大小不足以解决 DCU 问题。shared-memory 修订后，AQL 的 `group_segment_size` 变为 `38144`、private segment 约 `6640` 字节，说明 shared workspace 已真正进入 kernel，但 VMFault 仍存在；因此问题不能再归因于单纯的线程块资源上限。

### 5.2 当前本地源码状态

本地工作区进一步将 ROS-2 每线程工作区从函数栈迁移到 block shared memory：

```text
Ros2Workspace chemistry_workspace[chemistry_threads]
```

local device-constant 版本已构建为 DCU 二进制 `639dfa...dd6f55ec`，并通过 `130392669`/`130393894`。随后加入空 extras 的 HDF5 读写修复，最新生产短测二进制为 `13abba...28fb`；输出和续算证据使用该修订版本。

1. 本地 CUDA 增量构建；
2. 本地 25 步单温 Jachimowski 短测；
3. DCU 增量构建；
4. 1 DCU/1 rank 复测；
5. 通过后再做 4 DCU/4 rank pinned 复测。

独立 thermochemistry probe 的固定机理表 undefined reference 已由 local device-constant 布局修复；本地 probe device-link 已通过。旧 `130396502` 失败是测试目录未预创建空 output root，随后 `130398202`/`130408152` 已完成场输出。旧二进制 checkpoint 身份不匹配由 `130407440` 暴露；使用同一最新二进制重新写出 checkpoint 后，`130410375` 完成 4-rank 非精确续算。

### 5.3 I/O 状态

此前的化学 VMFault 发生在关闭正式场和检查点的短测中，与输出无关。修订机理常量布局后，四卡实测已通过场输出与同构建续算（`130408152`、`130410375`）；两卡 pinned 作业 `130720834` 的连续四步和两步加两步续算在全部守恒分量上逐值一致。HDF5 1.12.2 不能对本算例的全局空 extras 执行集体读取。修订需保留有数据的 collective 操作中全体 rank 一起参与，局部无数据使用空选择，不能按 rank 单独跳过。

登录节点裸环境执行 `ldd` 可能显示 `libcudart.so.12` 和 `libgalaxyhip.so.5` 为 `not found`；在作业脚本中加载 DTK `env.sh` 和 `cuda/env.sh` 后，构建日志中的 `ldd` 能够解析这些库。两种结果不能混用。

## 6. 推荐使用顺序

```text
1. 复用 build_gcc12_20261206_v17
2. 使用 DTK/GCC12/OpenMPI/HDF5 环境
3. 保持 pinned + ob1 + tcp
4. 完成化学 kernel 的单卡运行
5. 完成 4-rank pinned 运行
6. 验证场输出和检查点
7. 最后再单独测试 device/UCX
```

当前不能把 DCU 版本称为单温化学模块“跨平台完成”：构建链已经打通，但固定机理化学 kernel 仍有 DCU 运行时 VMFault，I/O 和续算也尚未取得有效运行证据。
