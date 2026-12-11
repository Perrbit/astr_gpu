# ASTR GPU 使用说明

文档版次：2026-11-04。适用于随本说明交付的CUDA Fortran/MPI源码及命名输入接口。
本说明覆盖部署、输入配置、算例启动、边界条件、可选功能、输出与恢复。
基础配置面向非反应流；AIR5 和受限性能选项的使用条件在相应章节中单独列明。
完成部署和短时数值对照不等于目标物理工况已经达到统计收敛。
KEEP／ME6配置与范围于2026-11-12增补，见第9.1节；其余章节保留各自交付口径。

`feature/gpu_dev`另有共用CUDA C++/DTK GPUfusion后端，构建入口与
限定验证范围见[多后端构建说明](tests/gpu_backend/README.md#current-ordinary-build-entry)
和[迁移进度](documents/ASTR_MULTI_BACKEND_MIGRATION_PROGRESS.md)。
下文CUDA Fortran的AIR5或渲染能力不能直接当作新后端已实现的能力。

## 目录

1. 能力与适用范围
2. 部署与构建
3. 算例目录与启动
4. 主输入文件
5. 控制文件与时间步
6. 边界条件调用
7. 网格与入口数据
8. MPI 与 GPU 绑定
9. 数值与性能可选项
10. 输出、统计与重启
11. 算例选择与专用处理
12. AIR5 使用条件与配置
13. 故障处理
14. 部署验收及复现记录
15. 源码与配套文档索引

## 1. 能力与适用范围

ASTR GPU 面向 NVIDIA GPU 上的结构化可压缩流动求解，时间推进采用显式 RK3。
主状态在设备常驻，MPI 交换子域 halo；文件输出和 checkpoint 仍由主机参与。

| 项目 | 当前范围 |
|---|---|
| 时间推进 | GPU RK3 |
| 空间离散 | 六阶显式中心差分；受限一阶 Steger-Warming、WENO7、MP7；限定 TGV/平板的六阶紧致中心导数 |
| 激波处理 | Ducros 及已验证的选择性 Roe 特征重构组合 |
| 滤波 | 十阶显式滤波及物理边界闭合；限定紧致路径的十阶紧致滤波 |
| 网格 | Cartesian；静态单块三维结构化曲线网格 |
| 物性 | 单组分理想气体及 Sutherland 黏度；可选固定 AIR5 双温物性与化学模型 |
| 并行 | MPI 多子域；生产建议一 rank 一 GPU |
| 精度 | FP64 默认；原生 FP32 验收状态见第 2.3 节，原有混合工作区选项见第 9 节 |

GPU 不承诺任意工况的紧致格式、RK4、RANS/LES、多块非共形、动网格、通用浸入边界、
任意 Cantera 机制、任意方向曲面 NSCBC 或 HIP/DCU 后端。
CPU 源码中存在某功能不表示 GPU 已支持。
AIR5 长时真实反应 SBLI、真实湍流入口统计和外部数据库验证尚不能统一宣告完成。

“支持”需同时限定物理模型、网格、边界方向、格式、精度、通信与验证窗口。
完整声明见 [部署能力边界](documents/ASTR_RELEASE_PROD_CAPABILITY_SCOPE.md)。

## 2. 部署与构建

### 2.1 环境要求

- Linux、CMake、Fortran 编译器。CUDA 构建使用 NVIDIA HPC SDK 的 nvfortran。
- MPI Fortran 开发环境，与实际运行 MPI 一致。
- HDF5 Fortran 和 HL 库；建议使用与编译器及 MPI 匹配的并行 HDF5。
- GPU 节点有兼容驱动和足够显存。普通 gfortran 不能编译 CUDA Fortran。

本地构建隔离检查使用 NVHPC 26.1、配套 HPC-X 和 HDF5 1.14.6。
这是已用环境，不表示其他版本全部支持或全部不支持。
Fortran 的 .mod 文件存在编译器兼容性要求，不能只看 HDF5 版本号。
关闭场输出也不会消除 HDF5 动态库依赖。

环境示意，路径应对应实际安装：

```bash
export NVHPC_ROOT=/path/to/nvhpc
export HDF5_ROOT=/path/to/parallel-hdf5
export PATH="$NVHPC_ROOT/compilers/bin:$NVHPC_ROOT/comm_libs/hpcx/bin:$HDF5_ROOT/bin:$PATH"
export LD_LIBRARY_PATH="$HDF5_ROOT/lib:$NVHPC_ROOT/compilers/lib:${LD_LIBRARY_PATH:-}"
command -v nvfortran
command -v mpifort
nvfortran --version
mpifort --showme
h5pfc -showconfig
```

MPI 初始化应通过匹配的启动器进行。HPC-X 额外环境采用平台模块或厂商初始化脚本，
不要混入另一套 MPI 库。计算节点与登录节点的动态库可见性需分别检查。

### 2.2 统一构建入口

只通过根 CMakeLists.txt 构建。旧 Makefile 和 build_nvhpc*.sh 不是当前 GPU 发布权威入口。

```bash
export ROOT=/path/to/astr
cmake -S "$ROOT" -B "$ROOT/build_prod" \
  -DCMAKE_Fortran_COMPILER=nvfortran \
  -DCMAKE_BUILD_TYPE=Release \
  -DHDF5_ROOT="$HDF5_ROOT" \
  -DASTR_WITH_CUDA=ON \
  -DASTR_WITH_AIR5_CHEMISTRY=OFF \
  -DCHEMISTRY=OFF \
  -DBUILD_TESTING=OFF
cmake --build "$ROOT/build_prod" --target astr -j 2
ldd "$ROOT/build_prod/bin/astr"
```

输出为 build_prod/bin/astr；ldd 不应存在 not found。
更换编译器或工具链使用独立构建目录，不混用 CMakeCache 和模块文件。
登录节点可以编译；无 GPU 编译时，应通过目标平台已核验配置指定正确的
NVHPC GPU 架构，并检查最终编译命令，不直接复用本地 GPU 目标。

| CMake 选项 | 默认 | 含义 |
|---|---|---|
| ASTR_WITH_CUDA | OFF | 编译 CUDA 支持，不是运行时 GPU 开关 |
| ASTR_NUMERICAL_PRECISION | fp64 | 编译数值精度，取 fp64 或 fp32；不是旧的混合工作区选项 |
| ASTR_WITH_AIR5_CHEMISTRY | OFF | 固定 AIR5，与遗留 CHEMISTRY 互斥 |
| CHEMISTRY | OFF | 遗留 Cantera CPU 接口，不等于任意机制 GPU 支持 |
| BUILD_TESTING | ON | 新增验证命令和 probe；生产包设 OFF |
| ASTR_BUILD_MPI_COMPLETION_TRACE | OFF | MPI 诊断工具，要求 BUILD_TESTING=ON |
| ASTR_S0A_MAXREGCOUNT | 128 | 特定通量核寄存器上限，不建议任意调整 |
| ASTR_AIR5_MAXREGCOUNT | 128 | 特定 AIR5 核寄存器上限，不是精度开关 |

纯 CPU 使用独立构建目录并设置 ASTR_WITH_CUDA=OFF。
AIR5 使用 ASTR_WITH_AIR5_CHEMISTRY=ON、CHEMISTRY=OFF。
发布基础配置及 `examples/GPU_Quickstart/build.sh` 均默认关闭 AIR5。
需要实验性 AIR5 功能时，显式运行
`AIR5=ON BUILD_DIR="$PWD/build_air5" bash examples/GPU_Quickstart/build.sh`，
启动 AIR5 示例时设置 `EXE="$PWD/build_air5/bin/astr"`。
编译启用只表示包含该实现，不代表反应流生产物理验收完成。

BUILD_TESTING=OFF 已支持无 tests/ 的源码包，但仍需 examples/ 和
user_define_module/userdefine.F90。关闭测试不关闭 CUDA-aware MPI 检测。
未指定安装前缀时，默认安装到构建目录下的 opt。可在配置时传入
`-DCMAKE_INSTALL_PREFIX=/absolute/install/path`，或在构建完成后运行
`cmake --install "$ROOT/build_prod" --prefix /absolute/install/path`。
可执行文件安装到 bin，原 CPU 示例输入安装到 examples，二维和三维 TGV
使用不同目录。GPU_Quickstart 启动包仍从源码包的 examples/GPU_Quickstart
使用，通过 EXE 指向安装后的 bin/astr；不会由旧 examples 安装规则自动安装。
安装不是运行库打包，目标环境仍需匹配 MPI、HDF5 和 NVHPC 运行库。

### 2.3 原生 FP32 与 FP64 构建

原生 FP32 正在 feature/gpu_dev 分支验收，当前分阶段证据见
[原生精度验证记录](documents/ASTR_NATIVE_FP32_RESULTS.md)。不能将构建通过视为全部功能已验收。
本地40000步TGV已完成[性能与精度评估](documents/ASTR_NATIVE_FP32_VALIDATION_REPORT.md)：
显式FP32拟涡能峰值相对FP64偏差约0.176%，紧致FP32则约31.049%，且后者质量/总能量漂移约22%。
当前严格FP32紧致路径不推荐用于长时生产；这些结果不改变默认FP64或现有FP64验收。
两种精度共享源码，使用独立构建目录和可执行程序；不在运行时切换主状态的精度。
在第2.2节配置命令中加入 `-DASTR_NUMERICAL_PRECISION=fp32`，并将构建目录换为
`build_fp32`，即可选择FP32。省略该参数或显式设为`fp64`均保留FP64。
CPU/GPU执行后端仍由输入文件的`use_gpu`决定。

FP32构建面向非反应五变量，要求`CHEMISTRY=OFF`、`ASTR_WITH_AIR5_CHEMISTRY=OFF`。
主状态、几何、物理时间、在线统计和已适配数值工作区使用同一种精度；性能时钟独立保留FP64。
旧`precision_options.gpu_precision_mode`不能把原生FP32程序改成FP64，也不会另建混合精度工作区。
FP32构建通常不设置这个旧选择器。保留旧合法值`fp64`或`mixed_workspace`时，只说明一次并忽略其数值分派；
启动日志中的fp32表示实际构建精度，不是这个运行时选择器的合法输入值。
自定义Fortran代码应从`astr_precision`导入`real_kind`，C互操作使用`c_real_kind`。
不要使用旧`mpiio`模块的固定FP64参数`rk`作为新程序的精度选择。

检查点记录源数值精度。同精度、同配置可选择`exact_restart=t`；
FP32与FP64之间切换必须使用`exact_restart=f`，按目标类型恢复并重建派生量。
跨精度会开始新的统计段，不把不同精度的在线累计直接拼接为一个精确续算窗口。
已有统计段可用`scripts/output/merge_statistics_segments.py`显式离线合并，
该工具使用FP64计算权重和中心矩，保留每段的来源与精度身份。

原位设备分析需要匹配精度的Viskores/ParaView依赖，不能将FP32指针交给FP64接口。
构建依赖脚本`scripts/insitu/build_device_paraview.sh`的
`PV_DEVICE_NUMERICAL_PRECISION=fp32`选择独立FP32分析构建，默认仍为`fp64`。
不要覆盖现有FP64依赖目录，也不要在同一进程混装两套ABI不同的分析库。
当前已验证的FP32数值产品使用设备处理路径。旧主机兼容入口中的VTK流线积分仍使用FP64，
不属于已验证的严格FP32能力；该入口的处理范围尚待确认，不能把它当成纯图形精度例外。

## 3. 算例目录与启动

```text
case_name/
  datin/
    input.case         命名主输入，可显式指定其他文件名
    input.run          与主输入同目录的运行控制，固定名称
    input.output       完整步输出及重启配置
    grid.h5            读网格时需要
    monitor.dat        可选监测点
    slice.dat          可选切片设置
    ...                算例专用入口、初场和域参数
  outdat/              checkpoint 和其他输出
  bakup/               备份
  monitor/             监测结果
  islice/ jslice/ kslice/
  run.log              启动命令重定向日志
```

程序建立部分输出目录。相对路径通常相对于进程工作目录，不是二进制目录。
必须进入算例目录再启动，两个任务不得共用输出目录。

```bash
export ROOT=/path/to/astr
export CASE=/absolute/path/to/case_name
cd "$CASE"
export OMP_NUM_THREADS=1
export ASTR_FORCE_MPI_TOPOLOGY=1,1,1
export ASTR_GPU_FILTER_WORKSPACE=scalar
export ASTR_GPU_SYNC_MODE=explicit
export ASTR_GPU_HALO_TRANSPORT=pinned
mpirun -np 1 "$ROOT/build_prod/bin/astr" run datin/input.case >run.log 2>&1
```

需预先提供有效输入，并在case_options组设置use_gpu=t。纯CPU用use_gpu=f，清除不适用GPU环境变量，
尤其 device-aware 会在 MPI_Init 前触发设备预绑定。
主命令为 run、test、pp。生产版保留原 CPU 内置测试，但新增
bcad/bciv/bcst/bcrh/bcgc 要求 BUILD_TESTING=ON，否则明确报错。
pp 是遗留后处理入口，不表示已实现 ParaView 原位可视化。

## 4. 主输入文件

### 4.1 命名输入与迁移

主程序只接受Fortran namelist命名组，不再接受位置式主输入或controller。
组和字段可重排，字符值须加引号，逻辑值使用t/f或.true./.false.，
实数可用1.d-3。推荐LF、无BOM；主输入已检查CRLF读取和跨rank广播。
`astr run`默认读datin/input.case；显式指定主输入时，input.run仍在该输入同目录。

旧文件通过一次性工具生成新文件，不覆盖原文件，也不转换网格、入口或检查点：

```bash
python scripts/input/convert_legacy_input.py old/datin/input.dat \
  --controller old/datin/controller --output new/datin/input.case \
  --run-output new/datin/input.run
```

旧物理/数值环境选项也须迁入主输入；旧环境名被提示并忽略。
工具可显式读取`--environment old/runtime.env`中的字面赋值，不执行Shell。
硬件、通信、线程布局及诊断环境保留。完整字段映射和转换限制见
[命名输入说明](scripts/input/README.md)。

### 4.2 分组与关键字段

| 组 | 关键字段及含义 |
|---|---|
| case_options | flowtype控制初场/源项及能力检查；use_gpu是运行时设备选择；ltimrpt开销报告；iomode='h' |
| mesh | ia/ja/ka仍是全局索引跨度；lihomo/ljhomo/lkhomo为齐次方向；lreadgrid/gridfile选择外部网格 |
| physics | nondimen、diffterm、lcomb、num_species、turbmode；无量纲提供ref_tem/reynolds/mach，有量纲提供ref_tem/ref_vel/ref_len/ref_den |
| numerics | conschm/difschm/rkscheme、重构/传感器参数、lfilter/alfa_filter及lfftk/kcutoff |
| boundary | bctype(6)按x-/x+/y-/y+/z-/z+排列；twall(6)给对应壁温；turbinf、pout、xslip等保留既有共享标量含义 |
| initialization | ninit=0内置，1/2/3读相应初场；lrestart=f，新检查点由input.output指定；limmbou及几何数据不扩展GPU能力 |
| sponge | 六方向spg_i0/spg_im/spg_j0/spg_jm/spg_k0/spg_km及spg_def |
| species_transport | 非反应被动组分的schmidt数组；不代替AIR5物性模型 |
| boundary_options | 入口/远场/高阶壁面/吹吸等命名选项；具体物理含义仍见边界章节 |
| transport_options | Prandtl、Sutherland参考温度、槽道驱动力选择 |
| precision_options | 现有运行时精度候选及MP保正选择，不改变构建时real_kind |
| chemistry | AIR5源项、限制器、补偿、容差及特征顶面参数，不改变固定五组分机理 |

必需组为case_options、mesh、physics、numerics、boundary。
启用模型所需的数据仍须齐全。未知/重复组或未知字段启动报错，不按旧格式重试。

### 4.3 显式周期 TGV 模板

以下为显式周期TGV输入模板，组内字段按名字读取，不依赖注释或空行。
完整生成与启动方法见 [GPU Quickstart](examples/GPU_Quickstart/README.md)。

```fortran
&case_options
 flowtype='tgv',use_gpu=t,ltimrpt=t,iomode='h'
/
&mesh
 ia=32,ja=32,ka=32,lihomo=t,ljhomo=t,lkhomo=t,lreadgrid=f
/
&physics
 nondimen=t,diffterm=t,lcomb=f,num_species=0,turbmode='none',
 ref_tem=273.15d0,reynolds=1600.d0,mach=0.1d0
/
&numerics
 conschm='643e',difschm='643e',rkscheme='rk3',
 recon_schem=3,lchardecomp=f,bfacmpld=0.3d0,shkcrt=0.05d0,
 lfilter=t,alfa_filter=0.49d0
/
&boundary
 bctype=1,1,1,1,1,1
/
```

examples/ 是原 CPU 算例集合，不是 GPU 白名单。将 c 后缀改为 e 后，
必须重新确认时间步、边界和物理精度，不能认为方法完全等价。

## 5. 控制文件与时间步

datin/input.run的命名模板。默认自动步长；此处不限制首步或最大时间步：

```fortran
&run_control
 max_steps=10,reload_steps=100
/
&timestep
 mode='auto',cfl_target=0.5d0,growth_factor=1.1d0
/
&logging
 list_steps=1
/
&repair
 crashfix=f
/
&statistics
 enabled=f,sample_clock='steps',sample_steps=1,write_clock='steps',write_steps=0
/
```

| 字段 | 含义 |
|---|---|
| run_control.max_steps | 最大累计完整步数；从0到10恰好十次更新，不是旧maxstep的含义；重启不归零 |
| run_control.stop_time | 可选结束物理时间；与max_steps至少设置一项，同时设置时先达到者结束。末步允许越过目标，不截断步长 |
| run_control.reload_steps | 每N个完整步由主rank读取整份input.run并广播，默认100；与波速估计和文件输出频率无关 |
| timestep.mode | 默认auto，每完整步按方向最大对流/声学速率和的C_upper选择下一步；fixed必须显式给正fixed_dt |
| timestep.cfl_target | 自动模式目标，默认0.5，仅限对流/声学约束，不包含黏性、热扩散或化学刚性限制 |
| timestep.growth_factor | 默认1.1，仅限制步长增大，缩小立即执行 |
| timestep.initial_dt/max_dt | 自动首步/全程可选上限，省略或0不设限；固定模式不受它们或增长系数截断 |
| logging.list_steps | 日志/详细CFL频率，0关闭详细列表；每个完整步仍输出实际时间和dt_used/dt_next |
| repair.crashfix | 既有非反应流邻点平均修复，默认f；可扩大范围并更新halo，不保证守恒。AIR5不使用此修复，不执行整步回滚 |
| statistics.enabled | 启停旧均值/应力累计，不等于统计已收敛；不代替原位后处理的独立统计配置 |
| statistics.sample_clock/sample_steps/sample_time | 以steps或time触发样本；相邻完整步样本按真实时间梯形积分，首样本只建立端点、覆盖时长为0 |
| statistics.write_clock/write_steps/write_time | 独立统计写盘时钟；周期0关闭该类写盘，不关闭采样；不是checkpoint或图像频率 |

有效热更新为完整快照，省略字段回到声明默认值；整份文件缺失、语法
错误或统计时钟无法表示时整次拒绝，继续使用上次配置。建议原子替换
文件，不在被读取时逐行改写。主输入的物理/格式配置不支持热改。
关闭三维场或checkpoint仍由input.output控制，二维产品由独立清单控制。
时间统计关闭再开启会建立新窗口，改频率不抹掉既有时间积分。

精确恢复使用保存的有效步长参数及dt_next作为首步，首步后继续估计；
非精确恢复采用当前input.run，自动首步重新估计、不受旧增长历史限制。
一次性转换器保留旧固定deltat并写max_steps=旧maxstep+1，不自动改成auto。
自动CFL控制不保证任意黏性、化学或边界组合稳定；那些限制仍须单独检查。
没有步后撤销并缩步重算：外层回滚方案AT4已封存。自动步长估计按原
判据无法获得有效波速时，日志给出rank、global_ijk和reason，区分速度、声速、度量、
波速运算或AIR5状态恢复失败，随后停止；不猜极小步长或自动重试。
逐stage滤波仍按原调用执行，改变步长可能改变同一物理时长内的累计
滤波次数，不能认为自动/固定步长具有相同累计滤波耗散。

## 6. 边界条件调用

### 6.1 编号、语法和范围

六面固定顺序：x-min、x-max、y-min、y-max、z-min、z-max，每面一行。
曲线网格中是逻辑 i/j/k 面，不代表任意笛卡尔法向平面。

| 编号 | 输入形式 | 当前 GPU 范围 |
|---:|---|---|
| 0 | 0 | CPU udf_bc；无通用 GPU 用户接口，只有特定算例处理 |
| 1 | 1 | 周期，需与齐次标志一致 |
| 11 | 11,prof 或 11,intp | 受限 x-min 剖面或时序入口 |
| 12 | 12 | 受限 x-min 特征入口，GPU 只松弛局部传入波至全局自由来流状态，不追加 turbinf |
| 21 | 21 或 21,pout | 受限出口，方向和几何检查仍生效 |
| 22 | 22 或 22,pout | 受限 x-max NSCBC 出口；GPU 正向出流保留原压力松弛，局部倒流改用完整常数背景的传入特征松弛 |
| 23 | 23 | CPU gcnscbc，未完成对应 GPU 移植 |
| 31 | 31 | 受限 y 向固定边界，典型 RTI |
| 41 | 41,Twall | 等温无滑移；曲线零吹吸六面及受限 y-min 吹吸 |
| 42 | 42 | x/y 绝热无滑移，z 不支持 |
| 411 | 411,xslip,Twall | y 向滑移/无滑移组合 |
| 421 | 421,xslip | y 向对应绝热组合 |
| 50 | 50 | 六面零外推 |
| 51 | 51 | 受限远场；swbli 有特殊附加数据 |
| 52 | 52 | 受限 upper-y NSCBC/非反射，不是任意六面 |
| 60 | 60 | 曲面局部几何投影对称边界 |

输入格式正确不代表对应方向、网格和物理模型均已实现。Twall、xslip、pout 与当前单位/归一化一致。
省略 pout 时读取器默认 1.d0，不意味着任意有量纲工况都可省略出口压力。
GPU 五变量 bc22 的倒流背景取 `p_b=pinf*pout`、`rho_b=roinf*pout`，速度取全局自由流速度，
温度保持自由流温度。只约束局部传入波，不截断负法向速度，也不把整面强制改成固定入口。
正常超声速流出仍保留全部内场特征。该扩展目前以 FP64 解析状态及本地短步验证为依据，
不是任意曲线出口、AIR5 或生产回流的物理验收；M12 y 分解的共享节点场差仍有独立未通过项，
详见 [bc22 倒流适配记录](documents/ASTR_NSCBC22_BACKFLOW_ADAPTATION_PLAN.md)。
新检查点记录边界算法和参考状态，只有一致时才能精确续算；
旧算法检查点或改变参考背景须选 `exact_restart=f`，其他续算条件仍须满足。
turbinf、xslip、pout 等部分量是共享配置，不能假定同一输入为不同面设置不同值
就获得独立面参数。

flowtype=swbli 的 51 行额外读取 xrhjump,angshk，不能推广到 bl 或 AIR5。
AIR5 入射激波使用独立状态文件格式。CPU intx 和 udef 入口也不是当前通用 GPU 能力。

### 6.2 典型组合

周期 TGV：六面 1，齐次 t,t,t。
槽道 x/z 周期、y 双壁：1/1/41/41/1/1，并分别填写壁温。
方向、驱动力和速度分量不会仅因改变壁面编号而自动旋转。

平板的受控边界组合示意：

```text
11,prof
21
41,1.0d0
51
1
1
```

1.0d0 只是无量纲壁温语法示意，不是推荐物理温度。仍需提供相匹配的剖面、网格和参考量，并通过 GPU 配置检查。

### 6.3 特征远场与专用边界

`boundary_options.nscbc_farfield_mode` 改变 bctype=52 的计算方法，不是性能开关。

| 取值 | 实际作用 |
|---|---|
| `compatibility`（默认） | GPU 按局部几何法向识别传入波：亚声速流出只对传入声波作压力松弛，超声速流出保留内场特征，法向流入向全局自由来流状态松弛。不采用下面的五个目标状态环境变量。名称为输入接口保留，不再表示与旧 CPU 边界算法一致。 |
| `incoming_only` | 按局部外法向速度与声速识别传入的特征波，只将这些波向指定远场状态松弛，传出波保留内部计算值。 |
| `sbli_shock` | 使用与 incoming_only 相同的传入波处理，但目标状态在指定流向位置前后分别取激波上游和由斜激波关系计算的下游状态。 |
| `sbli_grcbc` | 新增可选入射激波策略。在边界外部参考点按激波几何选择守恒跳跃两态，以网格尺度原始变量差驱动传入特征，并在黏性和相关源项完成后统一闭合RHS。新模式首轮关闭顶面横向滤波，旧模式不变。 |
| `nonreflecting` | 不向给定远场状态松弛；按传入/传出特征分解，并平衡已实现的横向及黏性源项，以减少边界反射。不表示离散反射严格为零。 |

除 compatibility 外的模式只用于上侧逻辑 j 面（y-max）的 52 边界，且为非反应五方程系统。
曲线网格另有几何、格式和拓扑检查，不能直接用于 AIR5。

GPU 的 12 入口使用已有 `roinf/uinf/vinf/winf/pinf` 构造完整守恒目标，
只修改进入计算域的特征，松弛率为 `0.25 a/Lx`。它不是剖面或时序入口。
22 出口的压力目标为 `pinf*pout`。亚声速流出使用
`K=3.75(1-Mn^2)a/Lx`，52 compatibility 对应使用
`K=0.25(1-Mn^2)a/Ly`；`Mn` 是该点的几何法向 Mach 数，不是全域流向 Mach 数。
声波松弛按当前特征矩阵归一化，单独压力松弛项满足 `dp/dt=-K(p-p_target)`。
52 compatibility 法向流入采用 `0.25 a/Ly` 的完整远场目标松弛。
22 的局部法向倒流采用第 6.1 节给出的完整常数背景，不再仅因速度为负而退出。
这些是目标松弛边界，不等同于包含完整多维源项平衡的无反射边界。
CPU 原有 12/22/52 compatibility 算法未整体随 GPU 修复改写，不能用其逐值结果验收这些 GPU 分支。
下面单独登记的联合入射激波路径已同步 CPU/GPU 出口算法与边界执行阶段，不属于旧 compatibility 参考。
新输出/重启系统尚未注册一般 12/22/52 工况，编号和核函数支持不等于
完整生产输出流程已可用。当前完整 OpenShock 短步仅通过测试构建的
有界入口验收，不能将该入口用于生产计算。
已注册的例外是非反应 `743e` MP-LD / `643e`、二维初值三维挤出的
剖面平板路径 `11/22/41/52/1/1`，使用 compatibility 远场策略。
该 GPU 组合已通过基本切片/整场输出与同拓扑精确检查点续算；
续算保留原随机吹吸状态，不能改变拓扑，平均量和自适应输出仍未准入。

另支持无量纲非反应三维 `bl` 的联合入射激波组合：
`11,prof / 22,pout / 41,Twall / 52 / 1 / 1`，
`boundary_options.nscbc_farfield_mode=sbli_shock`，
`543e/643e,recon_schem=3` 或 `743e/643e,recon_schem=5`，均要求
`lchardecomp=t,diffterm=t,lfilter=f`、无海绵层、z 周期、笛卡尔可分离拉伸网格。
这条路径不再把出口限定为 21，也不再因选择入射激波目标而排除 MP7-LD。
局部 CPU/GPU 对照覆盖 NP=1、NP=2 x/y/z、NP=4 的
`4×1×1/2×2×1/2×1×2/1×2×2` 及 NP=8 `2×2×2`；
多 rank 在本地两张 GPU 上共享运行，验证的是正确性，不是这些规模的硬件扩展效率。
两种格式还通过同后端同拓扑的完整步检查点精确续算及 NP=2 x 的 CUDA-aware MPI 短测。
精确续算记录顶面目标状态、激波分界位置和角度，不能改变这些参数。
`lfilter=f` 不会关闭 NSCBC 边界自身的横向滤波。
该组合的长期激波位置、壁面统计、反射率及生产规模仍需另行验证，
不扩展至紧致黏性、AIR5 或非正交出口。详见
[联合入射激波验证记录](documents/ASTR_GPU_NSCBC_PHYSICS_REPAIR_PLAN.md#联合入射激波顶面与特征出口)。

`sbli_grcbc`复用上述显式非反应联合边界，保持主滤波关闭。
当前版本在三个传入对流特征上保留同阶段切向/黏性贡献，避免法向速度过零时丢失切向输运。
已验证743e/643e的NP=1、NP=2 x/y短步同态、NP=2 x精确续算、CUDA-aware MPI和memcheck。
另外支持`diffterm=f`、下壁421全滑移的无黏斜激波基准，其余边界仍为11/22/52/1/1；
该基准不是有黏边界层，未扩展原位产品准入。具体网格、时间窗与物理误差见
[入射激波专项记录](documents/ASTR_NSCBC_INCIDENT_SHOCK_TOP_DESIGN.md#10-无黏斜激波与v2修订)。
上入口交线由完整剖面状态负责；上出口交线当前要求流向超声速出流，
流向亚声速交线的双面兼容条件尚未实现，会报告status=4而非静默覆盖。
精确续算登记`sbli-grcbc-v2`身份，不能把旧sbli_shock或sbli-grcbc-v1检查点当成当前模式精确恢复。
无黏解析初场的最细192²×8网格已通过角误差≤1°、远场平台状态误差≤1%的门槛；
均匀起算至t=2的平台最大误差为1.381%，未通过1%门槛，尚未放行完整斜激波物理验证。
顶面横向对流仍为二阶中心离散，不等同于体内MP7-LD。
声学反射率、真实HCW长窗及一般亚声速出口/顶面交线仍待验证或实现。
原位产品与新模式组合本轮未复核，不能引用旧模式的隔离证据作为新模式验收。
详见[新顶面设计与本地检查](documents/ASTR_NSCBC_INCIDENT_SHOCK_TOP_DESIGN.md#9-首轮实现与本地证据)。

其中 `743e/643e` 的笛卡尔可分离网格另可选设备原位预设 `sbli_diagnostics`：
中展向速度截面、瞬时流线和Q=0面；限NP=1/2/4 x分解，不累计平均场。
HCW局部二维算例已通过小网格及1024×256×5、NP=2首帧、精确续算和memcheck检查。
Q=0不等于三维涡核，零值附近的碎片不能作为转捩依据。实际配置和边界见
[HCW原位审阅记录](documents/ASTR_HCW_SBLI_CASE_AND_INSITU_REVIEW.md)。
同一物理范围另有`products='sbli_2d'`：中展向速度模长、二维密度梯度数值纹影、
有符号流向速度、压力比、温度比，以及底壁压力比、带符号摩擦系数和热流曲线。
HCW示例选择此预设，每100步写JPEG，流线与Q关闭；检查点独立每3000步写出。
当前场图3840×960、壁面曲线3840×1440，JPEG质量95，EPS关闭。
该示例的求解器与后处理均选择CUDA-aware MPI；检查点和`sbli_2d`可显式用
`host_budget_bytes=-1,device_budget_bytes=-1`关闭容量配额，显存保留量单独设为0。
不省略真实分配失败检查，不自动改回主机中转，也不改变其他原位预设的预算默认值。
二维场和几何留在设备，仅回读O(Nx)壁面曲线，曲线同时保存CSV。
热流为流体传向底壁为正，按`rho_inf U_inf^3`归一化，不能直接当作W/m²。
曲线绘制额外需要Catalyst Python环境中的Matplotlib、SciencePlots及其TeX依赖。

incoming_only、sbli_shock 和 sbli_grcbc 读取 `boundary_options.nscbc_farfield_rho`、
`boundary_options.nscbc_farfield_u`、`boundary_options.nscbc_farfield_v`、
`boundary_options.nscbc_farfield_w`、`boundary_options.nscbc_farfield_t`。
分别指定目标密度、三个速度分量和温度；未设置项沿用算例自由来流值，
单位与算例一致，密度和温度必须为正。压力由当前理想气体状态方程计算。
sbli_shock 和 sbli_grcbc 还读取 `boundary_options.nscbc_farfield_shock_x`（流向分界位置）和
`boundary_options.nscbc_farfield_shock_angle_deg`（激波角，度，严格介于 0 和 90 之间）。
角度不是壁面转角，位置和角度应在运行配置中明确记录。

`boundary_options.conservative_boundary_file` 的值是配置文件路径；设置后启用
OpenSBLI 固定工况处理，并检查 Mach 数、Re、格式和边界组合。
它不是通用 SBLI 参数文件，具体固定条件见第 11 节。

### 6.4 可选高阶壁面与相容滤波

`boundary_options.high_order_wall_mode=hermite7` 显式启用已支持的高阶壁面闭合。
未设置、设置为空或 `off` 时仍使用原壁面路径。此选项改变离散算法，不是性能开关，
也不表示所有算子都具有七阶精度。测试构建和非测试构建均可使用下列受限组合。

共同要求：非反应五变量、FP64、无量纲、无湍流模型，`643e/643e`、`rk3`、
`diffterm=t`、正向均匀笛卡尔网格；仅一个方向为物理边界，两端使用相同壁面编号，
其余方向周期。不支持把该模式直接用于拉伸网格、CURVE、紧致格式、FP32、AIR5或411。

| 壁面 | 已支持方向与调用范围 |
|---|---|
| 41 | x/y/z 方向等温无滑移；channel 使用 y 双壁，已有旋转轴数值验证入口使用 flowtype=tgv |
| 42 | x/y 方向绝热无滑移；channel 使用 y 双壁，已有旋转轴数值验证入口使用 flowtype=tgv |
| 421 | channel 的 y 双壁全滑移绝热，法向速度为零、切向速度及温度的法向导数为零；不按 xslip 分段切换无滑移区 |

`flowtype=tgv` 的旋转轴验证入口不等于标准全周期TGV：必须提供与物理壁面相容的初场。
物理壁面所在进程在法向至少需要8个节点（41）或9个节点（42/421）。
开启滤波且两端壁面位于同一进程时，全域法向至少9个节点；其他既有MPI模板要求仍适用。

主输入设 `lfilter=t` 时，物理壁面附近使用九节点局部六阶滤波，深内点保留十阶显式滤波。
`ASTR_GPU_FILTER_WORKSPACE=scalar`（默认）和 `full` 使用相同数学实现。
设 `lfilter=f` 则不施加主滤波。无需为此将 `BUILD_TESTING` 改为 `ON`。
续算须保持高阶壁面、主滤波和驱动配置一致；不能直接把原壁面或旧bulk功检查点
切换为此算法后仍按同算法精确续算恢复。
例如在已准备好的相容槽道目录中启动：

```fortran
&boundary_options
 high_order_wall_mode='hermite7'
/
```

```bash
mpiexec -np 2 ./build/bin/astr run datin/input.chl.case
```

`use_gpu` 仍由主输入选择。该子集已通过本地CPU/GPU、代表MPI分解、存储模式、
同算法精确续算及有限时间窗检查。真实层流参考采用Re_ref=1000、M_ref=0.3、
固定体积力和同温41壁面；42/421另有无外力非定常检查，不把它们称为受驱热定常。
滤波和壁面恢复可产生离散质量／能量增量，系数和为1不等于全域严格守恒。
实际收支、时间步和新工况仍需检查，不承诺任意参数或时长稳定。
系数、验收数值及适用范围见[HB6验证记录](documents/ASTR_HB6_WALL_FILTER_COMPATIBILITY_DESIGN.md)。

## 7. 网格与入口数据

lreadgrid=t 从 gridfile 读取 x/y/z HDF5 数据集。维数、索引、共享端点及
Fortran/HDF5 排布应沿用已验证工具，不能凭 NumPy 数组外观猜测。

默认并行读取网格。对已有结构网格（`lreadgrid=t`、`iomode='h'`），可在启动
环境中显式设置 `ASTR_GRID_HDF5_READ=independent`，使各 MPI rank 以只读方式
独立读取同一文件中的本地子块。不改变网格内容、分区、halo 通信、检查点或
场输出方式；它不是自动回退，也不改变未设置该变量时的行为。
lreadgrid=f 根据 flowtype 生成网格，不代表域长可由输入中任意新字段指定。

曲线网格检查 Jacobian、度量、面法向和边界兼容性，先做自由流保持与短窗对照。
读入成功不等于任意曲面边界受支持。

| 初场/入口 | 用法 | 数据要求 |
|---|---|---|
| 内置 | ninit=0 | flowtype 决定初始化及可能的源项 |
| 外部初场 | ninit=1/2/3 | 对应读取例程、文件名、维数与状态定义 |
| 单组分静态剖面 | 11,prof | 剖面与网格、物性成套提供 |
| 单组分时序切片 | 11,intp | 四切片、均匀时间间隔三次插值，覆盖运行及重启时间 |
| CPU intx/udef | 遗留模式 | 不承诺对应 GPU 路径 |

当前受支持的无量纲动态入口将五变量切片作为静态剖面的增量，经过时间插值后
叠加，不能直接填入完整瞬时状态。压力按边界模式由状态方程或内部外推确定，
不是该切片的输入字段。五变量切片不直接适用 AIR5 十一变量。
网格、静态剖面、切片和 AIR5 数据的具体字段见
[部署输入数据字典](documents/ASTR_DEPLOYMENT_INPUT_CONTRACT.md)。

`boundary_options.profile_inflow_mode` 用于已实现的 x-min、bctype=11 入口：

| 取值 | 实际作用 |
|---|---|
| `complete_state`（默认） | 从入口数据指定密度、速度、压力及组分，并核对温度与状态方程一致性。 |
| `mach_pressure` | 根据入口数据的局部法向马赫数分段处理：达到或超过 1 时指定完整状态；小于 1 时指定速度、温度及组分，压力由内部节点外推，再由状态方程计算密度。 |

mach_pressure 不表示固定 Mach 数或固定压力；当前实现要求法向速度指向域内或为零，
不支持用此选项处理入口回流。切换该值会改变边界物理条件，不应作为纯性能调整。

## 8. MPI 与 GPU 绑定

```bash
export ASTR_FORCE_MPI_TOPOLOGY=1,1,2
mpirun -np 2 /absolute/path/to/astr run datin/input.case >run.log 2>&1
```

拓扑乘积等于 MPI rank 数，对应 i/j/k 分解。未设置时使用自动分解。
子域需满足模板和 halo 最小尺寸，不能无限增加 rank。
datin/parallel.info 记录分解信息，强制分解通过上述环境变量设置。

设备选择根据节点内 local rank 和进程可见 GPU 集合。核对绑定日志和实际进程。
生产一 rank 一卡，多 rank 共享少量 GPU 的正确性测试不能当成扩展性能。
Slurm 的典型资源意图为 ntasks=4、gpus=4、cpus-per-task=4，但具体启动方式
服从平台 MPI 集成，避免双层启动。调度器按进程屏蔽设备时，不再强行覆盖
CUDA_VISIBLE_DEVICES。多分配 CPU 核不会自动启用多线程。

ASTR_GPU_HALO_TRANSPORT：

| 值 | 含义 |
|---|---|
| pageable（默认） | GPU 将待交换数据复制到普通主机内存，由 MPI 发送；收到的数据再复制回 GPU。 |
| pinned | 仍经主机中转，但预先分配并注册固定内存缓冲区，运行中重复使用，避免反复注册主机内存。 |
| pinned-overlap | 使用固定注册的主机缓冲，在交换数据期间计算不依赖新 halo 的黏性项内部区域；不是所有计算与通信都重叠。 |
| pinned-pipeline | 将打包、GPU/主机复制、MPI 发送接收及内部计算分阶段安排，通过 CUDA stream/event 管理先后关系。仅允许至少一个方向有 MPI 分解的三维周期 TGV。 |
| device-aware | 将 GPU 缓冲区地址直接交给 MPI，求解器不再为这些交换显式安排主机中转；实际传输方式由 MPI/UCX 和硬件决定。 |

halo 是相邻子域提供的网格层，用于本子域边缘的差分计算。
pinned-overlap 的黏性计算重叠要求 diffterm=t、周期边界、超过一个 MPI rank，
且局部 im/jm/km 都不小于 6；以日志 `periodic_diffusion_active=T` 确认实际启用。
不满足条件时，选择该名称不等于发生了重叠。
pinned-pipeline 不能搭配同步模式 selective，可搭配 explicit 或 dependency。
主机缓冲注册失败时程序可能退回 pageable，应检查启动日志而非只看环境变量。

CUDA-aware MPI 不是 NCCL，也不自动证明跨节点 GPUDirect RDMA 生效。
需要构建查询、运行时支持及实际传输验证。device-aware 的 MPI_Init 前绑定
需要启动器提供可识别 local-rank 环境，未知平台不能直接照搬别处配置。

任务工作目录、可用资源和调度器启动命令由部署平台规定。
运行脚本应使用该平台允许的目录，不混用其他环境的模块或启动器配置。

## 9. 数值与性能可选项

### 9.1 数值设置

- 643e 为六阶显式路径的主要代码。
- 543e 为已有迎风路径使用的代码，还需对应 recon_schem。
- recon_schem=-1/1/3 分别用于已验证的一阶 Steger-Warming/WENO7/MP7 配置。
- 共用 CUDA C++/GPUFusion 后端的 `543e` 支持 `recon_schem=-1` 一阶
  Steger-Warming，仍限周期、物理空间、无黏和无主滤波。
  `recon_schem=1/2` 为 WENO7/WENO7-Z；当前本地已验证代表常规物理端的
  WENO5/WENO5-Z 过渡及选择性 Roe，独立于已验证的周期 WENO7 混合通量。
  `bctype=[12,22,1,1,1,1]` 可与两种 WENO 联用：`difschm='643e'`、
  无黏、主滤波关闭且 `lchardecomp=f`。此组合复用原 x 向 NSCBC，保留
  出口专用横向滤波；本地单/双卡已验证。
  静态剖面平板 `11/21/41/52/1/1` 已验证顶面 `nonreflecting`、
  `incoming_only` 和旧 `sbli_shock` 目标松弛，使用 `543e/643e`、
  主滤波关闭且 `lchardecomp=f`。`11/22/41/52/1/1` 已验证
  `incoming_only` 和 `nonreflecting` 联合出口/顶面；后者在交线
  对各方向通量只装配一次，再去除 y 向传入特征。该布局也已验证
  有黏 `41` 的 `sbli_grcbc`，保留原几何入射边界公式并关闭主滤波，
  不包含高阶 H1；另支持 `11/22/421/52/1/1` 的无黏 `sbli_grcbc`。
  两种壁面均有本地笛卡尔静态剖面同拓扑精确续算实例。
  新 WENO 检查点记录重构格式；精确续算进入 WENO 必须匹配，
  旧无格式记录的批次请显式使用 `exact_restart=f`。
  单节点双 DCU 已验证 WENO-Z 周期 TGV、两种 WENO 的 Shu--Osher、
  WENO-Z LDC、曲线 `21/52 nonreflecting` 和 WENO-Z `22/52 incoming_only`。
  几何入射及精确续算的上述证据仍是本地 CUDA 验证。
- lchardecomp 和 shkcrt 必须与对应重构方法匹配；AIR5 激波捕获实现不同于单组分。
- 十阶显式内点滤波采用固定系数，alfa_filter=0.49 不表示按紧致 alpha 公式调强度。
- 物理边界闭合与内点离散不同，不仅比较格式名称，还需核对边界和滤波行为。

**六阶紧致导数与十阶紧致滤波**

下表列出`convection_form='standard'`时已有的非反应五变量、无湍流模型、
无量纲三维RK3组合。新KEEP／ME6路径另见下文。

| 工况 | `conschm,difschm,rkscheme` | 边界与网格 |
|---|---|---|
| TGV | `643c,643c,rk3` | 三方向周期 |
| profile 平板 | `743e,643c,rk3` | 笛卡尔拉伸网格、z 挤出周期、`recon_schem=5,lchardecomp=t`、静态 `prof` 入口；`11/21/41/50/1/1` 或 `11/22/41/52/1/1` |

后一组特征边界须显式设置 `boundary_options.nscbc_farfield_mode=incoming_only`，
并给出已验证的全局常数远场目标，不包含入射激波目标或任意曲面开放边界。
TGV 的紧致导数同时用于中央对流、梯度和黏性；平板对流保持显式 MP7-LD，
只将梯度和黏性切换为紧致导数。`filter_scheme='explicit10'/'compact10'`
可独立指定主滤波；`lfilter=f`时不执行主滤波。省略`filter_scheme`时，
若`conschm`或`difschm`以`c`结尾则选择紧致滤波，否则选择显式滤波。
物理边界子程序中的专用横向滤波仍按各自边界合同执行，不由此变成任意可切换。

选择这些格式后自动使用全局耦合的两层 PCR，不使用 MPI 接口上的独立局部闭合。
CPU 使用同一全局数值算子的独立求解实现，`use_gpu` 仅选择执行后端。
支持合法的非二次幂线长和不等长分区，不需将物理网格补成二次幂。

| 选项 | 取值和作用 |
|---|---|
| `ASTR_GPU_COMPACT_SYNC` | `explicit` 默认，每核同步；`dependency` 只减少紧致模块内已验证的冗余同步，出口和 MPI 依赖仍完成。不等同于主循环的 `ASTR_GPU_SYNC_MODE` |
| `ASTR_GPU_COMPACT_TRANSPORT` | `pinned` 默认，缩减接口消息经固定主机缓冲；`device-aware` 使用支持设备指针的 MPI，须先验证本机 MPI/UCX 栈。此选项不替代公共场 halo 的通信配置 |
| `ASTR_GPU_COMPACT_BATCH_RHS` | `1..65535`，默认 `65535`；一次处理的独立右端列数。减小它可降低私有工作区容量，不改变物理网格、MPI 分区或线系统 |
| `ASTR_GPU_FILTER_WORKSPACE` | 紧致滤波也支持 `scalar` 默认和 `full`；两者是工作区选择，不改变滤波算子 |

`alfa_filter` 控制紧致滤波，已验证基线为 `0.49`。显式和紧致滤波均没有一般保正保证。
允许在上述紧致平板中用input.run的repair.crashfix=t开启既有crashfix，
全域滤波后先刷新 halo/物性、用邻点平均恢复非法状态，再刷新并继续边界和 RHS；
原 RK 阶段末修复保留。GPU 修复在设备执行，不回读整场调用 CPU。
关闭 `lcracon` 不修复；单圈失败后自动扩大邻域，耗尽可用合法供体仍无法修复时停止。
该操作不保证全域守恒，不能作为物理验证依据。
`standard`对流的紧致TGV crashfix尚未准入；KEEP的可选修复另见下文。
AIR5不使用这套五变量修复。

周期 TGV 的新式同拓扑精确续算已有验证，恢复必须匹配紧致算子身份与系数。
上述MP7-LD紧致平板目前只验收新初态启动，尚未验收其续算。该组合的一般CURVE、AIR5、紧致迎风、
五对角格式及目标平台生产规模仍不属于本项支持范围。
当前本地紧致路径不保证比显式更快；性能和具体配置见
[紧致实施结果](documents/ASTR_GPU_COMPACT_SCHEME_RESULTS.md)。

**原始KEEP对流与ME6-Opti黏性**

本节为当前开发分支已接入的可选算法。提供FP64、非反应五变量、无湍流
模型的三维RK3配置，不包括KEEP激波耦合、AIR5或FP32数值验收。
KEEP采用原始算术平均型两点通量，不是KEEP-PE，也不因名称就具有一般
保正性或完整非线性熵稳定保证。ME6是独立黏性离散，不是KEEP对流开关。

在`input.case`已有`&numerics`组内设置所需字段，其他必需输入保持完整：

```fortran
&numerics
  convection_form = 'keep'
  viscous_form = 'standard'
  conschm = '643e'
  difschm = '643e'
  rkscheme = 'rk3'
  lfilter = .false.
/
```

| 字段 | 取值 | 实际作用 |
|---|---|---|
| `convection_form` | `standard`默认／`keep` | 选择原对流或原始KEEP分裂对流；只改`conschm`不会自动启用KEEP |
| `conschm` | `643e`／`643c` | KEEP分别采用显式六阶内部模板／全局紧致六阶分裂导数；紧致MPI接口保留未知量耦合 |
| `viscous_form` | `standard`默认／`me6_opti` | 原节点黏性／ME6半点重构、应力、导热及黏性功；ME6要求`diffterm=t` |
| `difschm` | `643e`／`643c` | 原节点黏性的梯度／散度选择；KEEP对流与它独立。ME6物理端过渡带也使用所选节点梯度／散度，内部ME6公式不变 |
| `filter_scheme` | `explicit10`／`compact10` | 独立主滤波选择；仍须`lfilter=t`才执行，不改变滤波内部系数 |

ME6内部使用自身半点公式；周期`difschm`还涉及节点辅助量，不应把它
解释成ME6半点公式的阶数或将ME6更名为紧致黏性。主滤波工作区仍由
`ASTR_GPU_FILTER_WORKSPACE=scalar|full`选择，默认scalar，不改变数学滤波。

| 已接入范围 | 配置及实际证据 | 未关闭项 |
|---|---|---|
| 三方向周期KEEP | 全周期边界；均匀、拉伸及G1a静态周期曲线网格；显式／紧致对流、代表MPI、交叉滤波及同拓扑精确恢复有证据 | 周期结果不覆盖任意物理端；当前无性能交付结论 |
| 周期ME6 | `viscous_form='me6_opti'`；G2完整映射度量、私有边halo；原对流及KEEP有代表组件／联合结果 | 变物性时已测非零净量，不能称严格全域守恒 |
| 周期MP5＋ME6 | TGV、全周期、`convection_form='standard',conschm='543e',recon_schem=3,lchardecomp=f`，`viscous_form='me6_opti'`；643e/c辅助、代表两种主滤波、NP=1/2/4/8及精确恢复已有短测 | 旧GPU分派曾误入中央核，修正后身份带mp5v1；旧无标签批次不能作当前精确源。不据此支持周期其他迎风／特征组合或长窗稳定性 |
| 平直y向bc41壁面KEEP | `bctype=1,1,41,41,1,1`，x/z周期；轴对齐tensor网格；代表验证为y拉伸槽道 | 紧致KEEP配原643e黏性，无滤波及compact10的16³窗口失败；问题暂跳过，不推荐据此启动生产 |
| 单物理方向简单边界KEEP | 41/50/60支持x/y/z，42支持x/y，31/411/421支持y；另两个方向周期，轴对齐tensor网格。13种方向组合的显式／紧致与代表滤波、NP=1/2及精确恢复已检查 | 411本轮仅覆盖全下壁滑移段；混合段／吹吸及一般CURVE仍另行接入，不代表全部边界组合 |
| ME6低阶物理端过渡 | 上述简单边界，KEEP或原对流；到任一物理端距离0--3个节点用原节点黏性，其余用ME6。KEEP＋643e近端带有13种方向证据，643c近端带有42x/60z代表证据；原显式及紧致对流另有三方向NP=1/2/4代表结果。原对流配643c辅助梯度已提前建立全局几何耦合，拉伸x/y/z复验通过，新身份含gc1 | 不是一般曲壁半点闭合，不具有已证明的拼接区严格收支。仅下列明确列出的LDC、单x静态与剖面组合另有证据；不推定其他开放端／多物理面可用，代表短测不是长期稳定性结论 |
| LDC低阶双物理面 | `flowtype='ldcavity'`，`bctype=41,41,41,0,1,1`，x/y物理、z周期，轴对齐tensor网格；KEEP E/C、标准黏性E/C、ME6节点并集带、代表滤波、正交拉伸、MPI及恢复已接入 | 复用所附默认UDF与GPU专用核，不适配任意其他UDF；不代表一般曲面LDC或稳态收敛 |
| 单x静态入口／出口 | `bctype=11,21,1,1,1,1`，y/z周期；KEEP E/C、标准黏性E/C及ME6固定节点带有代表检查。完整状态及mach_pressure入口策略、Ma=.3/1.5、x拉伸、滤波和MPI／恢复已验证 | 入口目标由原CPU静态构造产生，初始化仅上传入口面并设备驻留；不据此声明其他flowtype整套物理模型或单轴时间变化入口已GPU化 |
| 剖面入口／特征开放端 | `flowtype='bl'`、`turbinf='prof'`或`'intp'`，`bctype=11,22,41,52,1,1`，x/y物理、z周期，轴对齐tensor网格；KEEP E/C、标准黏性或ME6固定带，非激波顶面模式及代表滤波／MPI／恢复通过。原中央E/C＋ME6另通过三种顶面模式、代表节点E/C带、两种滤波／工作区、MPI及恢复。读三维网格和既有HBL二维挤出另有KEEP动态入口／吹吸及恢复检查 | 不推定各模式全排列均已验证。其他专用布局、入射激波、非正交物理CURVE及其余适用资源路线仍待补齐；自适应输出未准入 |
| 剖面／压力出口／常规顶面 | `flowtype='bl'`、`turbinf='prof'`或`'intp'`，`bctype=11,21,41,50或51,1,1`，轴对齐tensor网格；KEEP E/C、标准黏性或ME6节点带，以及原中央E/C＋ME6已有代表滤波／MPI／恢复。包含读网格、既有HBL挤出和ninit=0/2/3代表；21/51另有非零统计及方法切换检查 | y+ 50对rho/u/v/w/p二阶外推、T按EOS重构；51沿用当前CPU远场，不是52特征RHS。原迎风＋ME6仅下文子集有证据；不包括任意UDF或非正交物理CURVE；ninit=1未在本矩阵单测 |
| 显式曲壁／y非反射盒 | `bctype=1,1,41,52,1,1`，x/z周期、下壁等温无滑移、上边界nonreflecting；现有643e几何／节点辅助、主滤波关。KEEP E＋原节点黏性／ME6及原中央E＋ME6，y-wavy常量／非均匀场、NP=1/2 xyz/4 xy、三阶段RHS及精确恢复已检查 | `flowtype='tgv'`在附带诊断输入中仅作无源理想气体驱动，不是标准TGV初场。尚不包括紧致几何、主滤波、其他远场模式；新增剖面11/21/41/52候选因CPU旧halo未通过，不能据此启用 |
| 无黏421／入射GRCBC | `flowtype='bl'`、静态prof、`bctype=11,22,421,52,1,1`，`diffterm=f`、`nscbc_farfield_mode='sbli_grcbc'`；KEEP 643e/c、独立643e/c辅助选项、无主滤波，常量保持／入射参考响应、NP=1/2 xyz/4 xy、精确恢复及独立显式／紧致示例有证据。紧致体算子保持全局MPI耦合及原低阶端行 | 仅笛卡尔无黏短测，不包括ME6黏性入射、动态入口／吹吸或主滤波；diffterm=f时不据辅助选项宣称黏性算子验证。不代表KEEP获得激波捕捉或长期强激波稳定性 |

入射推广的已知限制：新增非零展向扰动的黏性GRCBC候选在首stage
CPU/GPU边界RHS处失败。已定位CPU低阶出口／顶面交线缺少展向通量项，
GPU已有一次贡献；待人工批准CPU修订，不能启动后续矩阵或据新接线
宣称KEEP／ME6黏性入射可用。上述无黏常量／参考响应没有激活这一
展向项，仅保持其已记录子集的证据，详见KEEP进度LA3-14。

KEEP低阶壁面显式第一／第二内点沿用二／四阶节点通量连接，内部为六阶
KEEP；紧致端部沿用原三／四阶联立行。不能把它们称为全域六阶边界。
物理CURVE紧致几何仍有明确未修问题：y-wavy诊断中逆度量及物理仿射
梯度出现约0.5且不随加密减小的误差；原对流＋ME6／643c辅助也受影响。
度量恒等式小残差不能代替几何正确性；这些非正交物理组合不能用于
生产计算。G1m修订待批准，现有tensor代表证据不因此失效。
原迎风＋ME6已有代表短测子集：543e/recon=3/无特征分解、11/21/41/51，
节点E无滤波，或节点C无滤波／intp＋模态吹吸＋explicit10 full；
743e/recon=5/特征分解开、11/21/41/50、prof、读三维网格／二维初场、
原随机吹吸，节点E无滤波或节点C配compact10；另有21/51、节点C、
intp＋模态吹吸＋compact10 scalar。743e的22/52 incoming_only另有
节点C／compact10／原随机吹吸的代表检查；不推定其他NSCBC模式可用。
CPU/GPU、代表MPI、同拓扑精确恢复通过，不代表强激波稳定性或其他
迎风／边界组合均已验证。411当前证据只覆盖xslip在域外的滑移段；
周期x中的单个域内滑移／无滑移分界会在周期接缝给出冲突目标，不能
据此配置作为混合段已验收算例。

LDC顶盖及两个顶角固定u=1、v=w=0、T=1，优先于侧壁；三个静止面使用
`twall(1:3)`，顶盖不读取`twall(4)`。ME6的x/y近端带按并集计算，不在
交角重复累加。可用[独立低阶示例](examples/KEEP_Low_Order_Boundaries/README.md)
的`--case ldc`生成输入和网格；其四步设置不作物理收敛验证。
同一生成器的`--case inflow`提供文件定义的静态入流示例，不需要测试
目录或TGV初始化。普通入口rho/u/v/w/p/T从原目标数据施加，不再保留
错误的当前入口rho。单x `12/22/1/1/1/1`已接候选接口，但CPU12特征
合同和CPU22滤波halo时序尚待人工修订、场差未通过，不能当作KEEP／ME6
已验收能力。此限制不撤销旧11/22/41/52剖面子集已取得的代表证据。
open/plate独立输入可选`--inlet-mode intp`，并可用`--blowing modal`、
`counter`或`legacy_random`生成已有吹吸输入；这些是示例生成选项，
不是新增生产边界编号。入口四平面缓存及RNG各沿用原检查点记录。
新格式剖面会冻结实际使用的wallbs参数和相位，恢复无需复制本地吹吸
文件；旧未冻结这些输入的批次不据此追认为精确恢复来源。原随机模式
依赖rank和分解，精确恢复须保持原拓扑及编译运行时；不能将不同rank
的随机强迫当作相同输入作逐点分解比较。
同一示例可用`--extruded`生成原grid.2d与flowini2d输入，但必须显式
使用根CMake的`ASTR_USERDEFINE_SOURCE`选择仓库既有HBL UDF；其展向
长度按原代码为90，不是默认空UDF。网格资源按实际生成方式冻结，
与ninit解耦：读三维网格仍保存grid.h5，二维挤出保存原grid.2d。
缺少原grid.2d的旧批次不在本实现中反推修补。构建命令见独立示例说明。
另有独立可选`&boundary_options high_order_wall_mode='keep_sbp63' /`：
FP64显式KEEP、原`standard/643e`黏性、静止等温双y壁、x/z周期，内部D6、
近壁SBP6/3六行及弱壁面SAT；不执行旧bc41的速度／温度／压力强覆盖。
首轮已验均匀16³ NP=1/2 y、20³ NP=1/4 y、dt=1e-5四步及同拓扑精确恢复。
后续定常制造解验证覆盖16/32/64区间、t约0.01，误差均下降；法向／展向
速度的全域最大误差细两级约二阶。这里的6/3是一阶导数阶数，标准节点
黏性梯度／散度复合的近壁一致性为二阶，不能称完整NS全域六阶。
使用时关闭主滤波；高阶紧致、ME6、开放端及一般曲壁耦合尚未实现。
弱壁面的实际速度／温度trace可偏离目标，数值壁面热流还包含SAT罚项，
不能直接用既有梯度型后处理热流代替该能量通量。此选项不改变默认低阶模式。
独立输入及网格／初场生成方法见
[KEEP弱等温壁面示例](examples/KEEP_SBP63_Walls/README.md)，不依赖测试目录。
新旧壁面方法切换须用`exact_restart=f`；非精确恢复会重新协调共享／周期
节点，允许既有场差门槛内的舍入变化，不承诺所有重复节点逐值不变。

现有Hermite7不能通过改变配置直接成为本计划的相容高阶KEEP边界，
与上述SBP弱壁面是不同算法。

KEEP开放端通过`input.case`的`&boundary_options`选择顶面模式：

```fortran
&boundary_options
  nscbc_farfield_mode = 'nonreflecting'
/
```

可选`compatibility`、`incoming_only`、`nonreflecting`，省略时仍为
`compatibility`。前两者有代表滤波／MPI／恢复结果；nonreflecting新增
出口与顶面交线的总对流RHS投影，显式／紧致KEEP四步短测、代表MPI和
恢复已通过。显式KEEP另通过OPEN-P1法向声学窗口：nonreflecting两级
网格的探针返回振幅比分别约0.132%和0.128%，均低于批准的5%门槛；
该量扣除了各自基线及扩域参考，不是单频本征反射系数。紧致／斜向
声学及完整黏性特征源项尚未验收。三种模式不应视为等价边界，也不
自动构成真实SBLI启动配置，具体范围见KEEP几何候选第13节及进度文件。

nonreflecting低阶路径另有显式KEEP＋紧致黏性＋compact10、紧致KEEP＋
紧致黏性＋explicit10的代表四步、MPI及精确恢复结果，后者实际启用
device-aware solution halo。该通信结果不表示PCR接口后端改变。

可选`input.run`中的`repair.crashfix=t`已有紧致KEEP接线及实际状态修复
检查。它不保证守恒，开启修复的轨迹不作为格式无修复稳定性证据。

可直接使用[KEEP周期TGV示例](examples/KEEP_Taylor_Green_Vortex/README.md)，
含完整`input.case`、`input.run`和`input.output`，无需外部网格或初场。
物理边界可使用[KEEP低阶壁面／开放端示例](examples/KEEP_Low_Order_Boundaries/README.md)，
独立生成器写出完整命名输入、初场及必要网格／入口剖面，不依赖tests目录。
默认只是16³、四步接口示例，不能用来判断充分发展或生产网格分辨率。
新式精确恢复须保持数值身份、边界目标、精度及已验拓扑一致；显式选择
非精确恢复可以切换E/C算子，权威场保持、派生状态重建已有短测。
涉及KEEP或ME6且有效算子身份不匹配的非精确恢复，会从恢复完整步建立新统计
窗口，不混入旧累计量／端点；不增加输入开关或附属文件。同方法恢复仍
按原统计设置保留历史，精确恢复要求不变。CPU原时间加权统计和CPU/GPU
原位时间统计已在周期TGV中分别检查，不能据此认为GPU周期TGV也提供CPU的44项旧统计通道。
KEEP开放端另有CPU mean44与GPU展向统计的nonreflecting六步、NP=2 x
代表检查，两者字段顺序和存储维数不同，比较时须先按物理量及真实展向
长度对应。该组合使用ME6固定近端带也已检查统计开关、精确续接及E/C
切换后的新窗。原中央E/C＋ME6的同一剖面22/52组合另通过旧时均／GPU
展向统计的开关、恢复及方法切换新窗；不据此推定其他原格式NSCBC或
自适应输出已准入。静态11/21/41/51另补从KEEP／标准
黏性切到原中央紧致对流＋ME6的新窗、CPU旧统计／GPU展向统计及精确
续接检查；ME6下MP5→原中央C、共同节点C的21/51六步统计窗口也已
检查恢复场、开关、同方法精确／非精确保留历史及变方法新窗。不代表
所有平板边界组合或原迎风对流＋ME6均已验证。

数值证据、具体窗口和未完成事项见[KEEP／ME6进度](documents/ASTR_GPU_KEEP_INTEGRATION_PROGRESS.md)。

**MP7-LD 通量保正候选：`precision_options.gpu_mp_positivity=off|flux`**

默认 `off`，保持原通量计算。`flux` 在 GPU 上构造局部 Lax--Friedrichs
低阶通量，并用界面统一系数限制高阶通量修正，检查密度和内能严格为正。
检查对象是每个 RK 阶段的完整 RHS，包含黏性和源项，不是对更新后的负值截断。
MPI 共享界面的五个守恒分量使用同一通量和限制系数。低阶完整更新仍无效、
输入无效且未开启修复、修复失败或有限精度下的最终候选无效时，集体报错停止，不自动减小步长。

首轮仅允许 GPU FP64、非反应五变量、`743e`、`recon_schem=5`、
`lchardecomp=t`、三维 RK3、z 周期；要求 `lfilter=f`，
不与浸入边界或可选守恒边界模块叠加。控制器后续打开主滤波会被拒绝。
允许显式开启 `lcracon=t`：边界构造或边界滤波后先检测守恒状态，
仅当存在非法输入时调用 GPU 邻点平均修复，随后协调共享节点、刷新 halo
及物性，再构造通量；保留 RK 阶段末修复。修复不重新调用随机吹吸，
不改 RK 起点缓存，也不在非法状态上继续计算通量。没有有效修复结果时仍停止。
该恢复操作不保证守恒或精确保留壁温、指定壁面速度，不能作为物理验证通过的依据。
新检查点在 `state.h5` 内按每64个节点一个64位整数保存修复历史标记，
不新增附属文件。GPU 只传输压缩标记，不回读完整场；同拓扑恢复保留历史。
精确续算要求修复开关匹配，且启用修复的源批次必须包含历史。
非精确续算允许从没有历史的批次启用修复，此时历史从空集开始。
独立的边界滤波、壁面赋值和海绵处理没有因此获得保正证明。
关闭时不分配此候选的通量数组；开启后需要额外的设备通量存储和界面交换，
修复的检测、邻点平均和临界节点历史均驻留 GPU；开启修复不再增加整场主机往返。
检测并行执行，异常行内按原 CPU 的 `k/j/i` 顺序串行修复，以保留相邻坏点的原位依赖。
常规修复只回读少量计数和诊断值。流体节点掩码在首次使用时上传，
后续临界节点历史不被主机旧副本覆盖；通信后端仍可按配置使用 halo 主机中转。
单圈后仍有非法节点时，按索引立方层扩大搜索，只使用有限且可重构为正密度、压力、温度和内能的供体。
扩展平均采用增量加权，避免先求和溢出；若扩大后平均仍无法通过有限精度检查，最后尝试最近合法层的单点均值。
跨 rank 修复只刷新面 halo，不先平均可能含 NaN 的共享节点；通过多轮传播获取远处的合法状态。
每轮必须修复至少一个节点才继续，不设置任意重试次数；没有进一步可用供体时明确终止，而不是无限循环或注入自由流状态。
扩展路径新增 halo 交换及标量判定，但不新增整场 ping-pong 工作数组、不改 RK 起点或重新抽取随机吹吸。
`ASTR_GPU_CRASHFIX_EXPANDED` 依次报告步号、阶段、传播轮数、扩展修复节点访问数、最大搜索层数和每 rank 单点回退次数的最大值。
扩大平均可能改变局部守恒量和壁面指定值，也不保证不同 MPI 分解下修复轨迹完全相同。
步前检查发现非法状态时也会先尝试恢复，不再仅因该检查而立即退出。
恢复前只刷新面 halo，并安全重建供体物性；恢复后协调共享节点、再次检查，若仍非法则重新进入恢复。
RK 阶段末只有实际修复过节点才额外执行上述协调，健康轨迹不增加这次通信。
已维护的非反应中心/MP7-LD 路径在边界修改状态后、物性和 RHS 使用前接入输入恢复。
特征平板路径若在装配出口 RHS 后又修复了状态，会清除并重建出口/顶面边界 RHS，
不重复执行滤波、壁面赋值或随机吹吸。`ASTR_NSCBC_RHS_REBUILT` 报告相应步号和 RK 阶段。
共享节点的均值先分别乘 0.5 再相加，避免有限大数在相加时先溢出；平均公式不变。
显式开启验证快照时，同一阶段的多次输入恢复使用 `post_input_crashfix`、`post_input_crashfix_2` 等标签，
`post_crashfix` 保存修复后最新设备状态。这些快照及整场诊断回读在普通生产运行中不启用。
模式写入精确重启契约，不能把旧模式检查点作为
新模式的精确续算。当前属于有界验证候选，不是已通过长时 M12 验收的默认格式。

MP7-LD 的边界输入修复由 `lcracon=t` 独立控制，不再依赖启用通量限制器。
显式设置 `precision_options.gpu_mp_positivity=off` 时，程序使用未加该可选限制器的 MP7-LD 通量，
仍保留坏边界输入和 RK 更新后的 GPU crashfix；修复失败仍报错，不保证全域守恒。

### 9.2 运行时选项

带组名前缀的项（如precision_options.gpu_precision_mode）写在input.case
对应namelist组内，只有ASTR_开头的项才是环境变量。下文默认指未配置时
的行为，不等于每个算例的推荐选择。各rank配置须一致；值按表中小写填写。
物理/数值字段只在初始化时读取，不能用旧环境变量覆盖或热改。

**精度：`precision_options.gpu_precision_mode`**

- `fp64`（默认）：使用双精度数值实现。
- `mixed_workspace`：主守恒状态和 RK 更新仍为 FP64，只将指定中间数组及对应计算改用 FP32。不是将整个求解器改为单精度。

`precision_options.gpu_mixed_candidate` 指定哪一类中间量使用 FP32，每次只能选一项：

| 取值 | 改动对象与使用条件 |
|---|---|
| `flux`（默认选择） | 物理空间迎风通量工作数组。要求 conschm=543e、recon_schem=1 或 3、lchardecomp=f、三个方向周期。 |
| `derivative` | 黏性计算使用的导数工作数组。要求 diffterm=t、difschm=643e、五方程、无组分和附加模式方程、RK3；不允许需要这些导数的激波传感器或特征重构。 |
| `viscous_flux` | 黏性通量工作数组。要求 diffterm=t、difschm=643e、五方程、无组分和附加模式方程、RK3。 |
| `characteristic_flux` | 特征空间迎风通量工作数组。要求 543e、MP7（3）、lchardecomp=t、五方程 RK3、lfilter=f；仅开放代码已检查的周期无黏、x 向物理边界或特定黏性平板组合。不是任意特征边界均可用。 |

这些条件还需同时满足算例本身的 GPU 支持检查。未启用 mixed_workspace 时，
默认 flux 不改变 FP64 计算；显式指定其他三项会报错。
AIR5 不在这里的混合精度支持范围。FP64构建的这些混合工作区模式仍保持FP64滤波，
没有单独的低精度滤波候选。原生FP32构建的滤波随构建精度，见第2.3节。
混合精度改变舍入误差，应先与同工况 FP64 比较，而非直接用于未检查的长时计算。

**滤波存储：`ASTR_GPU_FILTER_WORKSPACE`**

| 取值 | 实际作用 |
|---|---|
| `full` | 为全部守恒分量保留滤波工作数组，原状态和工作数组交替保存各方向结果。显式设置后恢复原存储方式。 |
| `scalar`（默认） | 逐分量滤波，重复使用一个三维工作数组；减少滤波工作区显存，不删除主状态的任何分量，也不降低精度。 |

这项选择不改变滤波系数，也不取消 AIR5 保正和能量检查。
省下的是滤波工作区，不能将整个程序的显存需求按分量数等比例缩小。
本版本默认 scalar；旧二进制的默认行为须核对启动日志。
运行脚本显式设置 full 时仍使用 full。lfilter=f 时，单组分仍可能
保留完整兼容工作数组，AIR5 则不分配滤波工作区，不能仅凭默认选项推算显存。

**同步：`ASTR_GPU_SYNC_MODE`**

| 取值 | 实际作用与限制 |
|---|---|
| `explicit`（默认） | 在通用核调用检查点执行设备同步，并检查启动错误。 |
| `selective` | 通用检查点保留启动错误检查，但不逐次等待设备完成；需要主机读取或跨执行流依赖的位置仍同步。仅允许三维周期 TGV，不能搭配 pinned-pipeline。 |
| `dependency` | 同样取消通用检查点的逐次等待，配合流水通信中的事件和执行流依赖保证先后顺序。必须使用 pinned-pipeline，因此要求多 rank 三维周期 TGV。 |

后二者不是关闭所有同步，强制同步点仍保留；不能用于当前 AIR5 或壁面算例。

**迎风核组织：`ASTR_GPU_FLUX_PAIR_MODE`**

- `split`（默认）：分开计算正、负方向的分裂通量。
- `fused`：合并正、负通量计算，减少重复读取和核调用。当前实际启用条件是三维无量纲周期 TGV、五方程、turbmode=none、543e/643e、recon_schem=1 或 3，且 lchardecomp、lfilter、diffterm 均为 false。不满足时不启用合并计算。该选项不更换空间离散格式，也不合并整个 RK 步。

**物性参数**

- `transport_options.perfect_gas_prandtl`：指定单组分理想气体的正 Prandtl 数，改变热传导与黏性输运的比例。
- `transport_options.sutherland_temperature_k`：指定 Sutherland 定律中的正温度常数，单位 K；不是自由来流温度或壁温。

未设置时保留原算例物性设置。改变这两项会改变物理模型，不应归入不改变结果的性能选项。

**槽道驱动：`transport_options.channel_force_mode`**

| 取值 | 实际作用 |
|---|---|
| `feedback`（默认） | 根据当前质量流率与目标值的偏差及壁面摩擦，更新驱动力。 |
| `fixed` | 保持给定驱动力；优先读取 transport_options.channel_force_fixed，未提供时使用现有 force 值，不自动生成推荐数值。 |
| `frozen`（也接受 freeze） | 首次调用时计算一次反馈驱动力，此后保持该值。不同于由用户直接指定固定数值。 |

`transport_options.channel_force_fixed` 是实数。一旦提供，即使 MODE=feedback 或 frozen，
也优先使用这个固定力值。它不是指定速度；动量方向和单位按槽道源项定义。
槽道源项采用体积力，动量源为F，总能量源为逐点机械功F·u，不是按密度
相乘的固定加速度，也不再使用全域bulk速度代替局部速度。新算例先将驱动力
置零；需要非零固定驱动时显式设置transport_options.channel_force_fixed，该值从首个RK阶段生效。
新检查点的驱动身份含`-localwork-v1`，不接受旧bulk功批次恢复到这一算法。
当前读取器对无法识别的 MODE 会落到反馈分支，因此尤其要检查拼写和实际驱动力。
外部脚本的 CHANNEL_FORCE_MODE 等别名不能直接当成求解器环境变量。

### 9.3 无场输出与计时

已准入的周期三维TGV或三维非反应平板benchmark可设置：

```bash
export ASTR_GPU_BENCHMARK_NO_FIELD_IO=on
export ASTR_GPU_RK_TIMING=on
```

这不是任意壁面/AIR5 的通用零输出开关，不适合需要 checkpoint 的长时生产。
benchmark 检查器保留 Shu-Osher 的分类，但当前默认新输出入口尚未准入
该算例，不能据此认为它可以使用本段的完整启动路径。
在已准入的 benchmark 中，该开关优先于新输出配置，关闭 checkpoint、
三维场和切片，即使这些产品已启用且到期也不写出。原位图像和正式统计
不由此关闭，须分别配置；该开关不意味着完全没有文件输出。
纯 CPU 对照使用 ASTR_CPU_RK_TIMING=on，同样要求无场输出 benchmark。
ASTR_COMPLETE_STEP_TIMING=on 记录完整时间推进调用的逐 rank 耗时；
ASTR_GPU_RANK_RK_TIMING=on 用于 GPU 分 rank RK 诊断。不同标签不混算。

对TGV和平板，可用`ASTR_GPU_STATISTICS_INTERVAL`控制原有GPU标量统计：
默认`1`保持每步计算和写出；正整数`N`只在步号为`N`倍数时执行；`0`关闭该计算和输出。
它不控制独立原位统计、场输出或平均流动累计，后者仍需在相应输入中关闭。
其他算例不接受非默认间隔，不能跳过槽道反馈驱动等含有物理作用的统计调用。

纯RK计时可再设`ASTR_BENCHMARK_BUFFER_OUTPUT=1`，同时启用`ASTR_GPU_RK_TIMING=1`。
该选项默认关闭，只把主机计时记录暂存到计算结束后输出，并将crashfix逐次日志改为结束时摘要。
修复检测、状态修复、有限正值检查和必要通信仍执行；不应在这种固定窗口计时中途扩大maxstep。
正式计时关闭原位模块、场输出和平均累计，设置GPU统计间隔为0。
初始化和预热不计入结果，显存采样及profiler另行运行。

`ASTR_TGV_CONSERVATION=1`显式启用笛卡尔三重周期TGV的轻量守恒监测，默认关闭。
它在已有TGV统计相位输出密度域均值及总能量密度域均值，分别除以参考密度和参考密度乘参考速度平方。
每次仅回读两个归约标量，数值归约使用构建精度，不建立FP64流场镜像。
输出文件为`tgv_conservation.dat`，并在结束日志给出完整步数、实际物理时间和步长。
它随GPU统计间隔采样，不改变场输出或checkpoint设置；原生归约的舍入也包含在所报告漂移中。

性能比较固定网格、数值、输出、同步和时间步，排除启动与预热。
并行一步应考虑最慢 rank，不能平均 rank 时间。
反应流完整步包括化学和输运，不等同仅 RK 输运计时。

## 10. 输出、统计与重启

默认且唯一的正常场文件/恢复入口为完整步新接口。第10.6节给出配置和
准入范围，旧checkpoint不再接受，不存在自动转换或旧格式回退。

### 10.1 文件含义

新场和checkpoint采用并行HDF5/XDMF接口，`iomode` 不选择或关闭该接口。
旧输入仍保留该字段；关闭文件产品应使用各自的 `enabled=f`，而非 `iomode=n`。
日志、监测量及统计属于独立用途，关闭三类流场产品不等于没有任何文件写入。

| 文件 | 含义 |
|---|---|
| run.log | 启动重定向日志、CFL、状态和异常 |
| flowstate.dat | 以表头为准；maxq1...maxq5 不是湍动能或时间平均 |
| output根/checkpoints/step############/ | 完整步恢复批次，默认轻量保存，显式 exact_restart=t 保存精确续算状态 |
| output根/resources/ | 共享几何、输入和冻结外部资源，恢复时必须保留 |
| monitor/ | 监测点及专用剖面、壁面量 |
| output根/fields、slices | 独立后处理产品及时间索引，不能代替checkpoint |

新产品均观察完整步状态。派生量从同一状态的私有副本计算，不改变推进场。
不能把历史旧场或RK内部诊断快照仅凭同一步号视为同相位数据。

### 10.2 统计与监测

lavg 和 feqavg 控制累计。五方程 bl/swbli 的受限 z 周期壁面组合有 GPU
紧凑统计路径，不应套用于所有算例和 AIR5。
平均前确定齐次方向、瞬态丢弃窗口、样本数及重启累计策略。

datin/monitor.dat 第一行为头行，后续为三元索引或坐标。读取器依数值格式区分
整数索引与物理坐标，不能混写。slice.dat 为头行后的 i/j/k 索引。
具体输入沿用读取器和已验证格式，不按文件后缀猜测。

ASTR_AIR5_FLOW_MONITOR_STRIDE 为正整数，用于已实现 air5hbl/air5sbli 监测。
它输出固定展向截面的三个剖面和壁面三点导数诊断，不是展向平均，
不自动等于 Favre/Reynolds 应力，也不是求解器离散壁面通量。
剖面不再变化不能证明三维湍流统计收敛。

### 10.3 重启步骤

1. 选择带有效 `MANIFEST/COMPLETE` 的完整新 checkpoint 目录。
2. 保留所引用的运行级 `resources/` 和历史产品段，使用匹配的程序与输入。
3. 主输入保持 `lrestart=f`，在 `datin/input.output` 的 `&output` 中填写
   `restore_directory`；由新入口验证并恢复，不复制旧场文件到默认文件名。
4. 设置绝对终止步号 `maxstep`，核对恢复步号、时间及下一步步长。
5. 先短跑检查 CFL、状态、统计续接和输出，再决定是否长跑。

AIR5 补偿余量、已登记边界历史和累计统计由同一批次负责恢复。
单独的可视化场不能代替 checkpoint，也不能用原始变量重新拼装低位余量。
不得将仍在写入的批次作为唯一恢复来源。配置及跨拓扑限制见10.6节。

### 10.4 重启文件配套与兼容边界

当前恢复入口只接受新格式完整批次。`flowfield.h5/auxiliary.txt`、旧序列场、
`restart_q*.bin`、旧原位配对恢复批次及旧AIR5 checkpoint均不再兼容。
没有自动转换或失败后的旧格式回退；旧结果若需续算，应保留匹配的旧程序。

每个新 checkpoint 保存 `state.h5` 和版本化控制/清单文件，按需保存统计、
动态入口及AIR5记录。输入和入口源在运行级resources/，精确模式及AIR5完整状态模式另存共享几何，
其余历史段由相对引用连接。整体搬移必须保留这些依赖，不能只拿一个HDF5。

检查点保存以实际文件写入和关闭成功为准，不计算 CRC 或程序、输入、资源
指纹，不在写完、发布、清理或重启前全量扫描文件。只有全部文件关闭成功后
才发布 `COMPLETE` 和最终目录。新清单仅记录文件名；已有带 CRC 的新式批次
仍能读取，但不再验证其中的校验值。因此，文件被外部修改或静默损坏不一定
会被发现。普通重启也不再回读整份几何文件作逐值比较。

三维场和切片归档也采用名称清单，发布时不再回读场文件或共享坐标
计算CRC。HDF5/XDMF布局、输出时钟、必需文件及写入/关闭/发布错误
检查仍保留。显式离线工具可检查文件结构；旧带CRC归档仍能离线校验，
新名称清单不能证明文件从未被外部改写。普通JPEG/EPS图片不再逐张
执行fsync，成功写出不代表已获得掉电持久性保证。

同后端同拓扑精确续算要求匹配程序、模型、网格、边界和统计契约。
不同二进制、CPU/GPU互换和未登记拓扑不在精确续算承诺内。已登记的
有界重分区能力见10.6节；不通过删标识、改步号或改文件名绕过验证。

### 10.5 正常停止与失败恢复

生产运行启动前在input.run设置累计max_steps或stop_time，并在input.output
配置checkpoint间隔。主rank按reload_steps在完整步后检查input.run，
下一完整步采用有效更新。结束条件达到时由统一结束事件处理最终输出；
不为凑输出时刻改变dt，也不在RK阶段中间停止。不要并发逐行改写input.run。

进程退出码为零仍需检查正常结束标记、错误信息、场是否有限和恢复文件是否
配套。文件写出失败、MPI 中止或强制终止后，不使用最新但未完成的文件组，
应选择上一套已确认完整的恢复点，在新目录短跑核验后再续算。
程序存在备份文件并不等于全部输出构成一个原子事务，不混用不同代次备份。

若升级后的二进制失败，保留失败日志与新目录，用原二进制、原输入、原环境
及升级前的完整 checkpoint 恢复。不要要求旧版本读取新版本新增的状态字段。
任何数值异常都先定位，不通过关闭报错检查或放宽保正容差恢复生产。

### 10.6 默认完整步输出与重启模式

启动时自动读取必需的 `datin/input.output`，配置 checkpoint、三维场及共享设置。
固定索引数值截面由独立 JSONL 产品清单定义。不需要设置环境变量；可选的 `ASTR_OUTPUT_CONFIG` 仅覆盖配置路径，
未设置或为空时均使用默认文件。缺失、损坏、各rank路径不一致时明确终止，
不回退旧输出，也不自动把旧controller频率转换成新产品调度。
保存相位位于完整时间步之后，不在 RK stage 之间。checkpoint 保存
权威守恒量、调度和必要历史，缓存及累计统计是否保存由以下开关决定；三维场和切片供后处理，
不能代替 checkpoint。普通文件输出不依赖 Catalyst 或 ParaView。

三维场和检查点的主状态默认沿 x 分区分批汇集，由每组的一个 rank 写入 HDF5；
x 不分区时各 rank 写自身数据。输入、文件布局及恢复方式不变，不需要额外设置写入模式。

`&output` 的两个开关相互独立：

| 设置 | 默认值 | 保存与恢复行为 |
| --- | --- | --- |
| `exact_restart` | `f` | 非反应五变量只保存唯一物理节点的守恒量，不保存六个物性缓存、场的 halo/共享节点副本或检查点专用 `geometry.h5`。恢复时重建物性和通信 halo，不承诺逐值续算。 |
| `exact_restart=t` | 显式启用 | 保存完整守恒场、物性缓存和重复节点，以及运行级几何资源；在已验证的同后端、同拓扑和数值配置下保持精确流场续算。 |
| `checkpoint_statistics` | `t` | 保存并恢复已启用的累计时间统计。设为 `f` 时不写、不加载 `statistics.h5`，重启后重新累计；运行时统计、标量监测及结果输出不关闭。 |

例如，精确流场续算但不保存累计统计：

```fortran
&output
 directory='outdat/output', exact_restart=t, checkpoint_statistics=f,
 host_budget_bytes=67108864, device_budget_bytes=67108864
/
```

省略两个设置即采用 `exact_restart=f, checkpoint_statistics=t`。
若恢复源没有保存累计统计，即使新运行设为 `checkpoint_statistics=t`，
也只能从恢复时刻开始新累计。统计积分仍受配置的物理时间窗口限制。
`exact_restart=t, checkpoint_statistics=f` 只承诺流场状态续接，不承诺累计统计续接。
精确模式不能从轻量检查点恢复；非精确模式可读取含 `ASTRIR07` 控制的完整检查点并重建物性。
新版本检查点始终保存动态产品控制，包括空清单；不再兼容此前的控制格式。
随机吹吸 RNG、驱动和调度状态及已有的压缩修复历史仍保存，不能删去。
轻量实现仍限非反应五变量。AIR5的exact_restart=f不启用轻量存储：
仍完整保存守恒量、化学补偿余量、子步历史、物性缓存、halo及共享几何。
它采用当前input.run的步长控制并建立新的时间统计窗口，不承诺精确数值轨迹。
exact_restart=t才恢复原步长控制及统计历史。AIR5机理、边界及化学策略仍须
与源批次一致，当前不提供跨精度或CPU/GPU切换恢复；本轮非精确数值验证
覆盖CPU/GPU各NP2x同拓扑。仅字段归档而不保存/恢复检查点不受此存储选择影响。
轻量检查点不提供现有只读预览/离线导出所需的完整几何和物性布局；
这些工具仍使用精确检查点，常规后处理请独立开启三维场或切片归档。

这是已完成首期有界本地验收的可选接口，不是所有算例和拓扑的通用保证。
首期交付范围按用户确认的方案A冻结，见输出重设计计划第10.77–10.78节；
controller已退出运行入口，不再使用lwsequ/lwslic/feqchkpt/feqavg配置。
input.run独立控制热更新、日志和完整步时间统计；每步自动估计波速。
关闭checkpoint/三维场分别设enabled=f，关闭数值截面则发布仅含格式头的空清单，
仍需提供合法配置和当前接口要求的预算，不能靠删除文件关闭输出。

**固定索引数值截面**

`&output` 可设 `product_catalog='input.products.jsonl', product_poll_steps=10`，
这也是默认值。每个条目独立给出字段、全局 i/j/k 索引、另两轴的整数范围及步数/物理时间频率。
同一类型可定义多个产品。只有 rank 0 在完整步边界观察清单；运行中修改后须原子发布，
未改变的产品不重置时钟。坏条目只停用对应产品，文件级错误保留先前有效清单。
缺省文件尚未发布时不创建数值截面，不替代必需的 `input.output`。

```bash
python scripts/insitu/product_catalog.py publish candidate.jsonl input.products.jsonl
python scripts/insitu/slice_archive.py list /path/to/slice/segmentXXXXXX
```

用 `scripts/output/input.products.tgv.example.jsonl` 或 AIR5 示例准备清单，
按实际网格修改索引。仅保存明确选择的二维原生精度字段，不额外保存速度向量，
不需要 Catalyst。新增私有诊断使用内点及 MPI 接口六阶中心差分，物理边界七节点六阶闭合，
CURVE 使用现有网格度量；不调用求解器梯度或为每个截面建立整场诊断副本。
原有 Reynolds/Favre 均值仅按现有累计器提供，不自动启动统计或补造缺失字段。

每个产品版本及续算新段自带二维坐标、独立时刻 HDF5 与 `series.xdmf`。
重启恢复已生效清单、版本、时钟和启用请求，但建立自包含新段，不自动引用旧段。
检查点恢复后，磁盘清单不会直接覆盖已恢复定义，需重新发布。
可隔离的分配或写盘错误只停用该产品；再次尝试需显式提高 `enable_request`，不自动重试。
本通道不新增任意显存/磁盘围栏，也不修改以下三维场资源配置。
完整字段、来源、发布、恢复和离线工具说明见
[固定索引截面说明](scripts/output/INDEX_SLICE_ARCHIVES.md)，验证状态见
[执行记录](documents/ASTR_INDEX_SLICE_ARCHIVE_PROGRESS.md)。

**瞬时 lambda2/lambda_ci 等值面**

动态清单可选 `kind='lambda2_surface'` 或 `kind='lambda_ci_surface'`。
两者使用当前完整步的私有六阶物理速度梯度，不读取 RK 阶段缓存。
lambda2 为 $S^2+\Omega^2$ 的中间特征值，lambda_ci 为速度梯度特征值的
非负虚部幅值，量纲分别为速度梯度的平方和一次方。
`sampling.mode='volume_index'` 用三轴 `index_ranges` 指定提取前区域，
求导仍读取区域外所需模板，不把选区边框当作物理边界。

`extraction.isovalue` 是必填固定阈值。若同时给出正的
`reference_length/reference_velocity`，输入阈值分别对应
`lambda2*(L/U)^2` 或 `lambda_ci*L/U`；不同时更新为局部边界层尺度。
着色字段由 `field` 独立选择，阈值字段不等同于着色字段。
两产品的状态/区域相同时共享采样，九分量梯度只作临时工作区。

首轮已验证非反应 FP64 笛卡尔 TGV 和小型平板/SBLI，NP1、NP2 x/y/z
及 NP4 混合分解。图像使用 `standard-device` 或 `direct-device`，场和
最终几何不回读；不提供本产品的主机兼容渲染准入或 CURVE/AIR5/FP32
专项资格。真实内存检查、连续/重启和动态清单结果见
[专项进展](documents/ASTR_INSITU_TURBULENT_BOUNDARY_LAYER_PRODUCTS_PROGRESS.md)。
32³ TGV 的两产品 JPEG 示例为
`scripts/output/input.products.tgv.vortex.example.jsonl`；按实际网格调整
索引、物理范围和阈值，并使用启用设备处理及 GPU 导数的合法渲染会话。

**索引线时空图与探针频谱**

动态清单支持 `kind='time_space'` 和 `kind='probe_spectrum'`，需要启用
`statistics=t, products='catalog_stats'` 的原位会话。数值 CSV 不依赖
Catalyst；图片使用既有 Catalyst 管线。首轮验证范围为非反应 FP64 笛卡尔
网格，不因此增加 AIR5、CURVE 或 FP32 专项资格。

时空图用 `sampling.mode='grid_index'` 指定恰好一个方向变化的全局网格线；
探针用 `grid_node` 指定单个全局节点。`temporal.sample_steps` 控制完整步
采样间隔，`schedule` 只控制结果发布，两者独立。时空线按
`temporal.block_samples` 分块保存启用期间的全部数值历史。探针默认只保留
流式频谱所需历史；完整原始序列须显式设置 `temporal.archive_samples=true`。

Welch 采用偶数段长、周期 Hann 窗、逐段去均值和 50% 重叠，仅使用
`statistics_window` 闭区间内的实际完整步样本，不插值补边界、不补齐未完成
段。自动变步长保存真实时间戳及值，但不生成首版 Welch 估计。窗口结束后
谱停止累计，已有估计仍可按产品周期发布；原始探针存档和时空历史不因此
裁剪。谱文件分别记录原始采样及窗内输入的数量/起止身份。

数值均值/脉动索引线另外保存每个样本的实际均值覆盖。统计块、Welch
重叠和累计谱沿用 `checkpoint_statistics` 的保存选择，不新增附属文件。
没有保存统计时，从恢复状态建立新历史，不能称为旧统计的精确续接。
部分时间块可能与续算完整块重叠，须使用随库读取器合并，不直接拼接 CSV。
配置、示例及读取方法见[时域产品说明](scripts/output/TEMPORAL_PRODUCTS.md)，
当前数值/生命周期范围见[专项进展](documents/ASTR_INSITU_TURBULENT_BOUNDARY_LAYER_PRODUCTS_PROGRESS.md)。

**既有三维场归档**

以下整组字段、资源选项及父链说明针对原生 volume 路径，不代表新截面仍使用旧组级配置。
基础字段已覆盖周期 TGV、bc41 槽道、已登记静态/动态 CURVE 平板、固定
AIR5 HBL/SBLI 的代表性短测。文件梯度、涡量、Q_rs 和散度目前准入
16³、五变量、无量纲、FP64、黏性开启、643e 求导、NP=1/2 的以下路径：
内部生成的周期 TGV；y 方向完整的 bc41 槽道；y 方向完整的已登记静态或
动态入口 CURVE 平板。前两者使用 643e 对流和显式滤波，平板使用 543e
对流。槽道和平板的双 rank 派生输出验证覆盖 x/z 分区，动态入口代表为 z。
内部用六阶中心差分，物理边界附近沿用求解器的二阶单边/二阶中心/四阶
中心闭合，再通过网格度量得到物理坐标梯度。

固定 AIR5 派生量另开放 16³、SI 单位、十一守恒量、五组分双温、
643e/643e、黏性及显式滤波开启、bc=[11,50,41,51,1,1] 的内部生成网格：
HBL 的 NP=1/2 z，SBLI 的 NP=1/2 x，y 方向均须完整。
九分量梯度、三分量涡量和散度单位为 s^-1，Q_rs 为 s^-2。
全部选择时，输出十二个基础标量及十四个派生标量，另有速度向量。
同相位独立离散参考及 CPU/GPU 差按计划第 10.61 节固定物理尺度检查，
不是用无量纲容差直接比较 SI 原值。其他尺寸或未登记组合仍拒绝；
已有基础字段支持不等于派生量支持。

启动顺序：

1. 按正常算例准备input.case和input.run，initialization组保持lrestart=f。
2. 建立新的 `outdat/new`，其产品子目录不能预先存在。
3. 从 `scripts/output/input.output.tgv.example` 选择基础字段，或从
   `input.output.tgv.derived.example` 选择派生量，作为 `datin/input.output`。
4. 按正常命令astr run datin/input.case启动，不再要求设置输出环境变量。
   主输入中的 `use_gpu` 仍决定 CPU/GPU，示例频率和预算不是生产推荐值。

AIR5 登记短测可用 `scripts/output/input.output.air5.derived.example`，
但该文件只配置输出，不代替 AIR5 物理输入、补偿及特征顶面的匹配设置。

`&output` 的 `device_budget_bytes` 限制受控设备工作区，
`device_reserve_bytes` 是另一个可选设置，指定 GPU 字段打包分配后必须
剩余的设备空闲字节数。后者默认 `0`，基础字段不新增空闲量查询；本地
16³ TGV 的 NP=1/2，以及已登记槽道、静态/动态 CURVE、AIR5 HBL/SBLI
的 NP=2 代表短测显式使用 `device_reserve_bytes=1073741824`。
启用后，在打包分配前和释放后查询 `cudaMemGetInfo`，记录各 rank 的
空闲量、计划分配量和保留量。查询失败或不足时集体终止，不发布失败帧，
不降低分辨率或改用 CPU。失败目录可能保留 `.tmp` 和空的索引表头，
这些不是可用帧。派生量分配继续至少保留 1 GiB；显式设置更大值时采用
更大的保留量。该选项不保护 checkpoint 的全部工作区，也不替代
`&insitu_run` 中原位处理的独立资源配置。CPU 路径不执行 CUDA 查询。
检查的是整个设备在这两个时点的空闲量，不能保证本作业独占显存或
捕获阶段内部所有瞬时峰值。此资源配置不改变文件格式、数值路径或
输出调度，可以按当前启动环境设置，不需要 `restart_output='override'`。

`&checkpoint`、`&volume` 各自支持 `mode='steps'` 或 `mode='time'`。
前者只设 `interval_steps`，后者只设 `interval_time`。文件记录实际完成步
时间，跨越调度阈值不会插值为阈值时刻。初末帧可独立选择；启用
checkpoint 时正常结束必须保存末步。`keep=1|2` 只轮换 checkpoint，
已发布三维场和切片全部保留。当前恢复源受保护，因此目录数可超过 keep。

重启时保持主输入的 `lrestart=f`，由 `&output` 的
`restore_directory='/path/to/run/checkpoints/step000000000005'` 选择新格式
批次，而非读取旧 HDF5 恢复文件。保留源根的 `resources`、所选完整批次
和其引用的历史段，不只复制 `state.h5`。新目标根须按配置新建；已验证的
同根续算会创建新段，不覆盖已有帧。`maxstep` 是恢复后的绝对终止步号。
`restart_output='saved'` 继承已保存调度。改变输出间隔、字段选择等须显式
选择 `restart_output='override'`，不能用它绕过物理/数值配置不匹配。JSONL 截面不使用此覆盖入口，
按其已保存的有效状态恢复，再通过重新发布清单调整。

每段的 `series.xdmf` 只索引本段。布局兼容时，另自动生成
`lineage.xdmf`，按显式父链索引祖先保留帧和当前帧；祖先在各次恢复点
之后的帧不会混入新的分支。用 ParaView 的 XDMF3 Reader 打开该文件。
索引仍引用历史 HDF5 和共享坐标，不复制流场；搬移须保留完整相对引用树。
合法覆盖改变字段集合或切片布局时，日志报告统一索引不可用，本段及
历史段的 `series.xdmf` 继续可用，旧帧不删改，不自动补字段或取交集。
来源缺失、指纹错配或损坏会终止，不按布局变化忽略。当前原生父链最多
128 段、每个祖先段最多 8192 帧，路径上限 1200 字符；超过会明确拒绝。
这两个索引文件分别替换，不是双文件事务；失败残留须检查，不作为恢复状态。

16³ 动态入口 CURVE z、固定 AIR5 HBL z/SBLI x 的 CPU/GPU NP=2 短测已
覆盖整体搬移后续算、keep=1 保护恢复源及轮换、已停止段索引修复和父链
读回；入口历史、化学补偿及各自累计统计与连续运行一致。搬移须包含完整
相对引用树。该检查不放行改变 MPI 分解或在求解器运行时修复索引，详见
`scripts/output/README.md`。

同后端同拓扑的登记组合已通过精确续算检查。重新分区开放已验证的
周期五变量 TGV NP=1↔2 x/y/z 和 NP=2 分解方向互换。
另开放严格限定的槽道短测配置：内部生成 16³ 网格、ninit=3、无量纲、
bc=[1,1,41,41,1,1]、643e/643e、滤波和黏性开启、
transport_options.channel_force_mode=fixed、transport_options.channel_force_fixed=1.d-4，
支持同后端 NP=1↔2 x/z 及 NP=2 x↔z。源/目标 y 方向都不能分区，
不支持反馈/冻结驱动、紧致或原位累计统计；CPU 已登记 mean44 可迁移。
静态 CURVE 剖面平板另有已验证的有界配置：16³、无量纲、ninit=0、
turbinf=prof、bc=[11,21,41,51,1,1]、543e/643e、MP7 物理空间重构、
无湍流模型、滤波和黏性开启，不含渲染迁移。支持同后端 NP=1↔2 x/z
及 NP=2 x↔z；源/目标 y 方向必须完整。实际验收网格为 warp_x=0.08、warp_y=0.04
的三维挤出平板，dt=1e-5，不代表任意曲线网格或其他工况。
该配置允许 lavg=t 的 CPU mean44/GPU 紧凑累计统计迁移，采样身份不重置。
GPU 统计 HDF5 根数据保存当前分区的新增累计，`inherited/` 保存全域继承
历史。读取总累计时，继承历史只加一次，再加根数据的 z 分区和；几何
长度不能重复相加。迁移后不能改用旧 binary sidecar 保存统计历史。
同拓扑仍逐值精确恢复。该全域二维主机基线仅通过 16³ 有界验收，
不代表任意生产网格的容量或长期统计认证。详见输出工具说明。
动态入口 CURVE 另通过相同 16³ 挤出网格、dt=6e-6 的限定配置，
冻结十二份非多项式时序源，实际四帧缓存及换帧窗口随检查点保存。
支持同后端 NP=1↔2 x/z、NP=2 x↔z 和已登记累计统计的联合迁移。
恢复按新分区读取实际缓存，不重插值过去的帧，不清空或重新采样过去的统计。
入口窗口、时间戳、槽位、采样身份及调度保持一致；同拓扑仍逐值一致。
冻结源资源随检查点相对引用树搬移后，不再依赖原始入口目录。
本门槛不开放其他动态入口配置、y 分区、跨后端或渲染迁移。
固定 AIR5 HBL 另有有界周期 z 重分区门槛：16³、SI 单位、ninit=0、
bc=[11,50,41,51,1,1]、643e/643e、recon_schem=5、lchardecomp=f、
滤波和黏性开启，可携带已登记 mean44 累计统计及 GPU 全局守恒历史，
不含原位累计统计或渲染迁移；使用 coupled 化学源项、
compensation=on、symmetric_species 对流限制、layered 扩散限制及
characteristic 顶面，仍须填写正的松弛时间。支持同后端 NP=1↔2 z，
源/目标 x/y 都必须完整。实际验收域长为 0.08/0.01/0.002 m、
初始 rho=0.05 kg/m³、T=3000 K、N2/O2=0.767/0.233、dt=1e-10 s，
CPU scalar/GPU full；不是任意 AIR5 工况的跨拓扑认证。
mean44 按物理节点重分区，保留采样次数与首末样本身份，不重新采样过去。
GPU 守恒基线已是全域量，按原值恢复，不按目标 rank 数再求和或重建基线。
同拓扑仍逐值一致；跨拓扑累计矩按固定物理尺度乘样本数比较，守恒积分
按固定守恒尺度乘域体积比较，不能直接对有量纲字段套用统一绝对差。
这项能力只通过十二步的有界续算验收，不替代反应流长期物理验证。
固定 AIR5 SBLI 另支持同后端 NP=1↔2 x，源/目标 y/z完整。
保持上述16³、SI、边界/滤波/黏性/化学补偿配置，改用 recon_schem=3，
入口速度4*a_ref、入射角25°、顶面交点x=0.035 m及已冻结初场/Tv剖面。
mean44 和 GPU 全域守恒历史直接迁移，纯恢复逐值一致；跨拓扑场和累计量
按对应固定物理尺度检查，不是任意激波工况的迁移认证。详见输出工具说明。
其他壁面、CURVE y 分区、未登记动态入口、AIR5 HBL x/y 或 SBLI y/z 重分区、
CPU/GPU 互迁和渲染重新分区仍不开放。
滤波后缓存时序已修正，原滞后缓存轨迹的程序批次不能用于新程序精确续算。

已登记16³ TGV的CPU/GPU NP=1/2还通过同时开启检查点、三维场、三方向
索引切片及正式原位统计的联合短测，GPU可同时使用既定EGL渲染预设。
各产品独立调度，同拓扑5+7步续算与连续12步一致，关闭场/切片/渲染
不改变推进和统计。原位输出目录须与新文件输出根目录分开。
首期渲染主线为GPU TGV同拓扑，含下述有界静态CURVE及bc41壁面候选。
CPU渲染、一般AIR5三维渲染及任何渲染重新分区属于后续目标，当前仍明确拒绝，
也不表示生产长序列容量已经验证。

已验收的有界 IS8 `processing_backend='device'` 配置要求另行显式选择
`postprocess_transport='device-aware'` 或 `'pinned'`，不继承求解器 halo
通信设置。前者交给 MPI 设备缓冲，实际是否直传须检查 MPI/硬件；后者只将
共享节点面和 halo 面经固定页锁定主机缓冲中转，不允许下载整场作归属处理。
本地壁面追踪已观察到device-aware的MPI内部小面中转；应用暂存计数为零
不等于整个MPI路径没有主机复制，应与整场/几何回读分开核对。
该入口要求根构建同时开启 `ASTR_WITH_CUDA`、`ASTR_WITH_CATALYST` 和
默认关闭的 `ASTR_WITH_INSITU_DEVICE`，另提供 CUDA/FP64/MPI Viskores依赖。
几何常驻渲染另需默认关闭的 `ASTR_WITH_INSITU_DEVICE_RENDERING` 及相匹配、
已应用设备数组/绘制补丁的ParaView/VTK。不能直接使用未修补的普通安装。
TGV准入为内部生成的32³周期笛卡尔TGV、FP64、643e/643e、NP=1或NP=2 x/y/z，
所选产品为固定z=pi/4索引速度切片、Q_rs=0.25等值面及瞬时、Reynolds/Favre
速度流线。必须启用渲染、选择`derivative_backend='gpu'`并显式填写正的资源预算。
缺失/非法/各rank不一致的传输选择及未支持范围会报错，不退回CPU过滤器。
采样、节点归属、halo、梯度/Q、插值和提取在GPU执行。渲染入口如下：

| `rendering_pipeline` | 设备处理开启渲染时的行为 |
|---|---|
| `standard-device`（此时缺省选择） | 经Conduit/VTK设备数组进入标准绘制路径；几何、连接、颜色和已接受流线留在设备，不下载供主机整理。使用`device_render_pipeline.py`。 |
| `direct-device` | 同一设备几何进入专用VTK Mapper，仍由Catalyst/ParaView出图。使用`device_render_pipeline.py`；具体产品仍受其既有准入约束，`boundary_layer`预设及M12只读预览仅允许`standard-device`。 |
| `compatible` | 显式选择原紧凑几何回读路径，使用`tgv_pipeline.py`；保留VTK几何导出，不具备几何常驻保证。 |

二维截面及平面壁面图默认不使用光照调制标量颜色；三维Q等值面、流线和
曲壁保留明暗效果。同一序列的主图使用固定色标。M12高清诊断预设另可自动
输出独立的弱扰动增强图，记录时刻、实际极值及独立量程，不能据不同量程下的
颜色深浅比较扰动幅值；具体触发范围见M12接入计划14.9节。

严格入口禁止几何writer和完整三维统计导出供渲染。JPEG/EPS编码、颜色/深度
图像回读及主机合成、有界元数据和每rank每轮至多2 KiB粒子续接状态仍存在；
pinned模式另有面暂存，不能称总D2H为零。正式设备统计累计及显式检查点
状态传输独立存在。未编译所选入口时直接报错，缺省选择也不会自动降级。
同后端同拓扑精确续接要求传输选择一致；只改传输须显式选择
`restart_output='override'`，保留累计统计和输出时钟，重建临时缓冲。
默认仍是`processing_backend='host'`，兼容路径不是全设备后处理。
X4另外完成了16³内部笛卡尔bc41槽道的有界设备壁面图片验证：
`products='channel_walls'`、`derivative_backend='gpu'`、
`processing_backend='device'`，显式选择两种面通信之一，采用
`standard-device`或`direct-device`及`device_render_pipeline.py`。
范围为FP64、643e/643e、x/z周期且y上下bc41、NP=1/2 x/y/z，
批准的物理盒为x∈[0,2π]、y∈[0,2]、z∈[0,π]。壁面压力、x向剪切
及入气体热流使用IS5原定义，在GPU从壁面及两层内点状态计算；
字段、三角形和显示颜色不回读供主机整理，仍保留图片及显式检查点I/O。
该设备壁面入口可选择`statistics=t`，直接由GPU壁面字段累计压力、
剪切及热流的时间均值、方差和RMS。同时选择`wall_mean_render=t`
可在GPU读取累计均值并渲染平均图片，不下载壁面场供主机整理。
仍要求`wall_separation=f`，该bc41入口不支持设备分离诊断。
统计窗口及完整步采样权重不变。显式统计导出/检查点会下载累计状态，
与采样和图片路径的传输分开计账。`processing_backend='host'`的
既有壁面统计/均值渲染不受此限制。设备壁面字段、双入口图像及同拓扑4步/3+1续算已有
有界证据，不能据此宣称长期槽道统计或全部X4已完成。

另准入32³静态y-wavy CURVE bc41 TGV短测的同三类瞬时壁面图片，
仍要求FP64、643e/643e、NP=1/2 x/y/z及`wall_separation=f`，
可选择`statistics=t`的GPU壁面累计和`wall_mean_render=t`的设备平均图。
该几何夹具不代表湍流槽道物理验证。其字段和两入口4步/3+1续算
已分别验证，固定短测色标为压力[80,120]、剪切[-0.2,0.2]、热流[0,15000]。
上述32³静态周期CURVE TGV现还可选择`products='q_surface'`，
FP64、643e/643e、NP=1/2 x/y/z、统计关闭、共用固定时钟，支持
两入口及两面后端。Q阈值0.25、u色标[-1,1]保持原预设。物理坐标
与字段共用边插值比例，最终几何在设备绘制；不是六阶几何重构。
非有限或零面积几何直接报错，不删面或合并不同边。该Q产品准入不含
独立PF/AP时钟、AIR5、256³或渲染重分区。

32³ y-wavy bc41曲壁夹具现也可使用上述`q_surface`产品。仅此新增
设备Q供给在物理壁面附近使用七节点六阶单边/偏置导数，内点和MPI
接口仍为六阶中心差分，然后以完整网格度量投影到物理坐标。不改变
求解器离散、原有输出导数或壁面剪切/热流公式。当前真实场验收覆盖
NP=2 x/y/z的standard-device/pinned及direct-device/device-aware组合，
并验证同拓扑精确续算；该预设仍使用Q=0.25。

`products='curve_demo'`另提供Q=0及瞬时流线，按速度模长着色，固定
1280×960及[0,1]色标。仅准入上述静态periodic/y-wavy TGV、FP64、
643e/643e，关闭统计，使用共用时钟及严格设备入口；不开放PF/AP独立
时钟。32³、64³、128³的NP=2 x分解已有短测，新增尺度使用dt=2e-5并逐步检查
CFL<=0.5。两入口/两面后端交叉、独立参考、开关隔离、同拓扑精确
续算和内存/传输检查通过。CURVE流线仍使用h=2π/32定义物理积分
步长，不随网格加密缩小；其余RK45参数不变，默认仍为16个双向种子。
64³/128³预算为附加显存6 GiB/卡、主机16 GiB/节点、设备空闲至少2 GiB，
不是生产默认。64³/128³的半步长诊断已完成，不改变正式积分设置；
端点差包含不同末段接受弧长及折线插值误差，不作为积分误差上界。
此前256³候选仅开放NP=2 x分解，periodic及Tw=273.15的y-wavy在
direct-device/device-aware的独立
参考、CPU/GPU、开关隔离及同拓扑精确续算已通过。两映射memcheck及
两入口/两面后端八项短窗资源/传输检查也已通过，无整场或最终几何
回读；附加显存采样峰值约5.27 GiB/卡。采用新增显示缓冲容量复用补丁后，
周期映射的256³、100步每步双图direct-device/device-aware已完成，
沿用默认16种子和上述预算。旧y-wavy同规模关闭渲染时在第29步因滤波
后负温度终止，失败证据保留。该夹具`nondimen=t`下的
Tw=273.15是无量纲壁温，不是273.15 K。本轮规模夹具已获准显式采用
Tw=1，不改变32³及历史默认。新参数64³/128³的场差、Q独立参考、
开关隔离及3+1精确续接通过，64³/128³/256³双rank memcheck均零错误；
64³/128³两入口/两面后端八组短窗传输及资源检查通过，无整场/最终
几何回读，保留图像、控制及所选pinned面缓冲传输。
256³新壁温的数值/精确续算及四组合传输/资源短测也已通过；四组合
各五轮四步计时及所选standard-device/device-aware的100步ON/OFF
完成，完整窗口分别为267.534/70.125 s。该长窗含20 ms资源观测，
不是纯渲染时间或干净五轮值。200张JPEG及200份EPS、CFL和原资源
预算通过，无整场或最终几何回读；帧后显存首末每rank增加2 MiB，
保持有界，不称为逐字节恒定。生产规模准入仅为256³、NP=2 x、
默认16种子的periodic/Tw=1 y-wavy两夹具，不宣称任意曲壁长窗
稳定或物理统计收敛。短测、配置与规模结果见原位计划第5.5节。
新壁温64³/128³另已补做半步长敏感性诊断，正式RK45设置保持不变。

32³静态周期及上述y-wavy CURVE TGV另可选择`products='streamlines'`，
仍为FP64、643e/643e、NP=1/2 x/y/z、共用固定时钟、两严格入口及
两面后端。GPU用真实物理六面体反求与三线性插值，不按均匀索引网格
追踪。`mean_streamline_render`默认`f`；同时设置`statistics=t`及
`mean_streamline_render=t`时，额外供给原Reynolds/Favre平均速度流线。
不得用瞬时场替代零覆盖的均值；图片元数据保留实际累计起止与时长。
此选择不计算未请求的Q，不同时开放`all`中的其它CURVE产品。
物理坐标和最终轨迹不下载供主机整理，单元归属查询另允许每rank
每轮默认最多256 B，与原2 KiB续接状态分别计账。固定相机、默认种子和原RK45
门槛不变，场、几何、图片和精确续接已有有界证据。仍不准入任意
CURVE工况、独立PF/AP时钟、AIR5流线、256³或渲染重分区。

周期TGV的严格设备流线入口新增可选撒布：在`&insitu_run`中设置
`streamline_seeds='tgv-stratified'`。计算盒内8×8×4个分层中心形成256
种子，每帧坐标和编号固定，双向共512条方向轨迹；瞬时及已请求的
平均流线采用此布局，恒定场跨分区诊断仍用原16个单向种子。
省略该参数或设置`streamline_seeds='line16'`保持默认回归配置。
新预设仅支持`standard-device`/`direct-device`及含流线的TGV产品，
不支持主机/紧凑几何回读入口，不用于非周期壁面、AIR5或入口工况。
RK45设置、误差目标和轨迹终止规则不变；512方向轨迹每rank每轮
续接控制最多32 KiB，CURVE归属查询另计4 KiB，几何不为此回读。
布局进入MPI配置一致性及重启身份检查，更换布局需显式输出配置
覆盖，不能作为原布局的逐值一致续接。小规模验证与生产规模验收
分别记录；本轮不提高资源预算。

该选项已通过32³单卡笛卡尔及双卡笛卡尔/周期CURVE短测，包括
瞬时、Reynolds/Favre平均流线、场隔离、3+1精确续接及双卡内存检查。
这是可选的固定分层预设，不是种子数的最优解或性能改进保证。
新布局的256³预览及长窗尚未验收，不自动用于其它算例。
逐轨迹单元缓存优化后，本地32³、NP=2 x分解、direct-device/device-aware
五轮四步窗口中位数为周期CURVE约6.000 s、y-wavy约7.302 s，分别较
同输入冻结基线快2.21和2.41倍。窗口含统计及四类流线两帧，不代表
纯求解器加速或生产规模保证。扩大规模仍需逐级容量与正确性验收。

16³内部笛卡尔非催化AIR5平板底壁现可选择严格设备图片：
`products='air5_walls', processing_backend='device', derivative_backend='gpu'`，
采用`device_render_pipeline.py`及`standard-device`或`direct-device`，
显式选择pinned/device-aware面通信。要求SI双温五组分、643e/643e、
边界[11,50,41,51,1,1]、NP=1/2 x/y/z。
`statistics=t`可启用18项壁面标量的GPU时间累计；同时选择
`wall_mean_render=t`可输出十类平均壁面图片。严格设备入口暂不准入
`air5_volume_statistics=t`；原AIR5三维统计仍可在主机兼容入口显式选择。
本夹具物理盒为x∈[0,0.08] m、y/z∈[0,0.002] m，验收dt=1e-10 s、
四个完整步；根构建另需`ASTR_WITH_AIR5_CHEMISTRY=ON`。
GPU从底壁和两层内点的守恒状态重建物性，输出压力、T/Tv、五组分、
x剪切和入气体总热流十类JPEG/EPS；不下载壁面字段或三角形供主机
整理，不写VTK几何。保留原SI单位、固定相机及真实40:1平板比例。
状态/化学补偿及3+1精确续算已有有界证据。此热气体夹具入口速度为零，
不验证湍流、分离或生产SBLI。配合`statistics=t`可选择
`wall_separation=t`：GPU沿真实z长度积分有符号x剪切，只回读随x
变化的一维积分和有限性状态，沿用原CSV/零区间规则。该夹具仍
记录`not_applicable_no_positive_inflow`，不能解释为物理上没有分离。
这一选择不支持bc41/CURVE或任意AIR5工况。既有主机诊断及统计
入口保留，不能将其主机三层采样称为设备常驻。

上述三类设备壁面平均图使用与瞬时图相同的相机、色标及单位，文件名
增加`mean_`前缀。平均值采用原时间窗口裁剪后的累计权重，输出元数据
保留窗口和实际覆盖时长；覆盖时长为零时不输出平均图片，也不以瞬时
值替代。法向符号来自静态几何，不参与平均。均值端点的通信仍可使用
已选择的面后端，pinned及本机MPI内部面暂存、图片回读和显式统计/
检查点I/O分别计账。设备平均图的字段、隔离、4步/3+1精确续接和
双入口图片已在上述小网格验证，不代表长期生产统计或任意CURVE工况。

32³周期Cartesian或上述静态periodic CURVE TGV还可显式选择物理平面。
在已配置路径、渲染、预算和共用固定调度的`&insitu_run`中加入：

```fortran
 products='velocity_slice', statistics=f,
 processing_backend='device', derivative_backend='gpu',
 rendering_pipeline='standard-device', postprocess_transport='pinned',
 slice_definition='plane',
 slice_origin=3.d0,0.d0,0.d0,
 slice_normal=1.d0,0.25d0,-0.125d0,
```

也可显式选择`direct-device`或`device-aware`。origin是物理点，不能单位化；
normal由rank0单位化并广播，最大绝对分量统一为正，平局按x/y/z。
所有rank原始输入须一致；零/非有限法向及不可表示的规范化或几何均报错。
该路径使用一致四面体分解和FP64线性插值，不是六阶切片重构。
切片按全局顶点/边键去重并固定绕序，不下载几何供主机整理，不计算Q。
NP=1/2 x/y/z、两入口/面后端、4步与3+1精确续接及空产品已有短测证据。
此候选要求统计关闭，不支持独立产品时钟、壁面/AIR5平面、256³或重分区。
未填写`slice_definition`仍为既有`index`模式；plane模式不要同时填写
旧`slice_axis/slice_index`。续接须保持六个规范化平面值一致，改变平面
需显式输出override。不同边交点若舍入为同一坐标而形成退化面片，
程序停止，不自动吸附、合并、删面或改变平面。

唯一更大网格例外为
另行验收的256³、NP=2 x分解`products='tgv256_demo'`，只输出Q=0与瞬时
速度流线，不开累计原位统计、检查点、整场、切片或VTK几何写出。
其本地预算为附加6 GiB/GPU、16 GiB/节点、设备空闲至少2 GiB，不是
生产规模默认。依赖、实测与范围见`documents/ASTR_INSITU_IS8_RESIDENT_ACCEPTANCE.md`。

#### 各原位产品独立的固定输出周期

在已有的 `&insitu_run` 配置中可填写以下数组。示例省略了已有的依赖路径、
资源预算和渲染设置，不能作为完整启动输入使用：

```fortran
 products='all', statistics=f,
 rendering_pipeline='compatible',
 step_interval=0, time_interval=0.d0,
 initial_frame=f, final_frame=f,
 product_ids='q_surface.image','q_surface.geometry','instantaneous_streamlines.image',
 product_modes='steps','steps','time',
 product_steps=6,12,0,
 product_times=0.d0,0.d0,0.008d0,
```

此例每六个完整步输出 Q 图片，每十二步输出 Q 的 VTK 几何，每隔
0.008 个模拟时间单位输出瞬时流线图片。物理时间到期时取首个达到
目标时间的完整步状态；一个步跨过多个目标时只输出当前状态，不补造过去帧。
未列入 `product_ids` 的产品不输出。`products` 仍限定可选场景范围。

产品标识由下表场景加 `.image` 或 `.geometry` 构成。`.image` 默认仅编码
和发布 JPEG，不生成 EPS 或其暂存文件。显式设置
`ASTR_INSITU_WRITE_EPS=1` 才同时输出 EPS，两种格式共用同一时钟。
未设置或设为 `0` 时仅输出 JPEG，其他值报错。
各 MPI rank 应使用相同设置，图片记录中的
`image_formats` 标明实际选择。此开关不影响求解器状态、产品调度、
像素分辨率或 JPEG 质量。该规则适用于 `compatible`、
`standard-device` 和 `direct-device` 渲染入口。
`.geometry` 写出 VTK
几何，仅允许 `compatible` 入口；严格设备入口仍禁止几何回读和写出。

| 场景标识 | 对应内容 |
|---|---|
| `q_surface` | 已有 Q 等值面预设 |
| `velocity_slice` | 已有速度切片预设 |
| `instantaneous_streamlines` | 同完整步瞬时速度流线 |
| `crossing_streamlines` | 恒定速度跨分区诊断流线，不是另一种实际流场 |
| `mean_reynolds_streamlines` | 已累计的 Reynolds 平均速度流线，要求 `products='all'`、`statistics=t` |
| `mean_favre_streamlines` | 已累计的 Favre 平均速度流线，要求 `products='all'`、`statistics=t` |

数组从第一项连续填写，长度一致，每项选择 `steps` 和正的 `product_steps`，
或 `time` 和有限正的 `product_times`；另一种间隔必须为零。不允许同时
设置共用的正 `step_interval/time_interval`、重复或未支持的标识。
同一组条目的排列顺序不影响配置身份。`initial_frame/final_frame` 共用于
所有已列产品。没有这些数组时，原共用时钟行为保持不变。

到期产品由原生调度层决定，脚本不另设周期；Q 导数和各类流线只在请求时
计算，均值只供给当步请求的种类。平均覆盖尚未建立时记录未覆盖，不用
瞬时流线代替。可在所有 rank 安全收敛的单产品提取、渲染、编码或文件
输出错误会停用该产品，其余产品和主计算继续。图片与兼容几何分别停用，
不重试失败产品、不生成替代结果。CUDA 上下文损坏和 MPI 故障仍终止。

产品时钟、最近尝试/成功/缺帧身份、缺帧原因和下一目标随现有检查点保存，
不增加独立续算文件。同配置同拓扑精确续接；只改变后处理通信方式，仍须
显式 `restart_output='override'`，但保留各产品时钟。其他获准配置变更需
显式覆盖，并以检查点完整步/时间重新建立产品时钟，不追补旧输出。
覆盖不绕过能力准入；渲染入口互换续算和渲染重分区仍拒绝。

该独立调度首轮仅用于非反应、周期笛卡尔 TGV，不准入壁面、CURVE 或
AIR5。验证为 16³ CPU/GPU 推进与统计隔离，加既有 32³ GPU 实际产品，
NP=1/2 x 分解。几何常驻入口的原范围不变；256³展示预设仍只允许原已
批准的两个图片产品，不因配置可解析而扩大性能或重启认证。
检查点、原生三维场/切片和正式统计沿用各自调度。可变频率见下一节。
详见 `documents/ASTR_INSITU_PF_ACCEPTANCE.md`。

#### 事件和重要时窗驱动的可变输出周期

该功能默认关闭。首版只准入内部生成的 16³/32³、周期笛卡尔、非反应
TGV。CPU 可使用原生场/切片和监测，实际图片仍要求既有 GPU/Catalyst
渲染入口。壁面、CURVE、AIR5、256³展示和渲染重分区未准入。
可分别加密已开启的三维场、切片、图片对及兼容入口的 VTK 几何。
正式统计采样、检查点周期和求解器时间步不变，不自动开启关闭的产品。

共享配置是 `datin/input.output` 最后的可选 `&adaptive_output` 组，
不需要 Catalyst 也可解析。首期指标为 `tgv_kinetic_energy`，定义为
`0.5*mean(rho*(u*u+v*v+w*w))/(roinf*uinf*uinf)`。在完整 RK 步结束后、
渲染和文件产品调度前，从权威守恒状态计算；周期节点只计一次，halo
不参与平均。GPU 上两级归约后，每 rank 每次监测仅回读两个 FP64 标量
共 16 字节，再做标量 MPI 归约，不为判断事件下载三维场。

| 共享字段 | 可选值或约束 |
|---|---|
| `enabled` | 缺省 `f`；设 `t` 才启用。 |
| `indicator` | 当前仅 `tgv_kinetic_energy`。 |
| `monitor_mode` | `steps` 配正 `monitor_steps`，或 `time` 配有限正 `monitor_time`，另一间隔为零。独立于任何写出周期。只有窗口、没有事件时，两间隔为零且不计算动能。 |
| `event_ids` | 最多8个连续填写的独立事件标识，使用1至63个字母、数字、下划线或短横线；不重复。当前均消费同一次动能监测，可用不同参考尺度和阈值。 |
| `s_ref`,`t_ref` | 与事件逐项对应的有限正参考尺度，与动能指标和模拟时间同量纲。无量纲输入采用同一无量纲约定，不使用当前指标幅值作分母。 |
| `r_on`,`r_off`,`hold_time` | 逐项对应。`0<=r_off<r_on`，保持模拟时长有限且非负，不是墙钟时间。 |
| `window_ids`,`window_modes` | 最多8个连续填写的独立窗口标识；每项可单独选 `steps` 或 `time`。 |
| `window_steps(:,i)`,`window_times(:,i)` | 该窗口的 `[start,end)`，非负且递增；未选的另一种范围为零。 |

初始化只建立首个动能历史。随后使用实际有效监测时间差计算
`r=(t_ref/s_ref)*abs((s_new-s_old)/(t_new-t_old))`。
`r>=r_on` 进入加密。最短保持时长达到后，只在新监测得到
`r<=r_off` 时退出，不在中间步用旧变化率退出。多个关联事件和窗口
取并集，不采用所有事件同时满足的条件。相邻完整步跨过整个窗口时，
记录已跨过，不补造窗内状态。无效指标、非正时间差或中间运算溢出报错。

产品仍在各自配置中给出常规间隔，并增加以下字段：

| 产品配置 | 新字段 |
|---|---|
| 原生 `&volume` | `adaptive=t`，`dense_interval_steps` 或 `dense_interval_time`，`event_ids` / `window_ids`。 |
| JSONL 数值截面 | `schedule.events` / `schedule.windows` 关联已登记标识，显式设置较小的 `dense_interval`。 |
| 原位 `&insitu_run` | 对应 `product_ids(i)` 的 `product_adaptive(i)=t`，`product_dense_steps(i)` 或 `product_dense_times(i)`，`product_events(:,i)` / `product_windows(:,i)`。 |

常规和加密间隔必须同一种口径，加密间隔严格较小。至少关联一个已登记
事件或窗口；未知标识、MPI 配置不一致、未启用却填写加密参数均拒绝。
配置顺序不改变身份。`&checkpoint` 不接受自适应参数。

进入加密时立即输出当前完整步状态，同步命中多个条件也只写一次。
已经加密时新增条件不额外插帧。每次成功输出后，从其实际步/时间起算
下一目标；退出后改用常规间隔，不强制退出帧。可恢复的产品错误直接
停用相应输出，不再按周期重试。最近成功身份不变，停用状态随现有检查点
保存。未失败产品继续各自的调度；主计算的数值和 MPI 错误仍终止。

监测历史、事件保持、窗口位置及产品成功/失败时钟保存在已有检查点
控制文件内，不新增附属文件。同配置恢复逐值续接；变更仍要求显式
`restart_output='override'`。修改事件只重设依赖它的产品，修改窗口亦然；
改产品间隔或关联只重设该产品。正式累计统计和不受影响的固定时钟
保留。仅变后处理通信保留监测和全部时钟。重设日志含标识及原因。

原生短测示例：`scripts/output/input.output.tgv.adaptive.example`。
原位模板：`scripts/insitu/presets/tgv32/adaptive.nml.in`，需填入相匹配的
Catalyst 实现和脚本路径。示例阈值仅检验 Re=1、dt=1e-3 的短程调度，
不是通用湍流事件判据或生产默认。32³图片短测使用独立冻结的阈值配置。
可选 `ASTR_INSITU_TIMING=1` 分别记录监测、事件时钟/更新、产品时钟及
原生产品的包含性耗时；不得与其内部子阶段相加。
范围、续接和实测证据见 `documents/ASTR_INSITU_AP_ACCEPTANCE.md`。

原位首版 IS7 的有界能力矩阵、依赖条件和完整阶段耗时见
`documents/ASTR_INSITU_IS7_ACCEPTANCE.md`。独立短测入口为
`scripts/insitu/start_tgv_acceptance.py`，要求显式指定程序、MPI 和 Catalyst
实现路径；`--prepare-only`生成待检查输入，`--off`仅关闭新原位功能，
不会同时关闭检查点。模板32³、四个完整步、NP=1/2只用于本地验收，
不应直接作为生产规模默认值。已有算例目录拒绝覆盖。
设备入口可追加`--processing-backend device --postprocess-transport pinned`，
或显式选`device-aware`；缺省采用标准设备入口，可追加
`--rendering-pipeline direct-device`或`--rendering-pipeline compatible`。
不要把这两个后处理通信选项代入求解器halo选项。
可选`ASTR_INSITU_TIMING=1`记录完整窗口及后处理阶段耗时，不改变场或
统计续接、不增加逐阶段MPI屏障。包含子阶段的计时不能相加；记录首次
建立管线/视图的成本，不把小型首帧耗时当成长期生产平均。

可选 `products='channel_walls'` 支持内部笛卡尔 bc41 槽道的两张壁面，
输出壁压、沿 +x 的有符号黏性应力、壁面传向气体的导热热流。
切向为 +x，内法向下壁 +y、上壁 -y；保留求解器无量纲尺度，
不自动换算 Cf/St，不将短窗零剪切解释为分离。
当前准入尺寸不超过32、NP=1/2、643e显式差分，实际短测为16³。
壁面诊断要求 `derivative_backend='cpu'`；GPU只下载每壁三层五变量，
在主机计算壁面量，不是全GPU后处理。渲染仍需GPU求解与EGL。
可开启完整步速度及三项壁面标量统计，CPU/GPU均支持；GPU在设备累计，仅在导出
统计或保存检查点时下载累计数组。两壁节点各自保留，拉伸y网格按
真实坐标求积，不当作均匀方向。已验证四步与3+1步同拓扑精确续接，
不外推为长时间统计定常或更大网格性能认证。

主机诊断另有有界 `products='air5_walls'`，仅支持内部生成的笛卡尔非催化
AIR5平板底壁，边界 `[11,50,41,51,1,1]`、SI物性、643e，尺寸≤32、
NP=1/2；实际验收为16³、四个完整耦合步。要求
`processing_backend='host', derivative_backend='cpu'`；渲染要求GPU/EGL，CPU统计须 `render=f`。
GPU下载底壁三层11变量，在主机复用AIR5状态重建与输运物性，供给
ρ、三速度、T/Tv、压力、五组分、剪切和各热流贡献等18字段。
输出压力、T/Tv、五组分、剪切及总热流的JPEG/EPS/VTK预设，保留SI
单位和完整步身份；空壁面rank正常参加。总热流正方向为壁面向气体，
本静止非催化壁面组分焓通量为零。可选 `statistics=t` 和递增的
`statistics_window`，累计底壁18字段的时间均值、方差和RMS；默认渲染
瞬时字段。GPU主机壁面诊断之后上传紧凑壁面字段用于设备累计，不逐步
下载完整三维场。累计状态保存在现有 `statistics.h5` 内，同后端同拓扑
精确续接，统计重分区仍拒绝；最终标量结果见
`sample.wall_statistics.step*.rank*.bin`，布局见 `scripts/insitu/README.md`。
可显式增加 `air5_volume_statistics=t`，累计三维 T/Tv/五组分及速度
Reynolds/Favre 均值、协方差、密度加权应力。默认关闭，不给壁面
配置自动增加三维数组。三维节点包含物理 x/y 上端，周期 z 端点只
计一次，按真实坐标求积。可另设 `air5_volume_reduction=t` 输出全域
几何平均速度信号的 RMS 与局部方差体积汇总，两类诊断独立命名；
默认不作空间归约，也不据此假设全域统计均匀。该选项要求三维统计。
三维原始累计仍保存在 `statistics.h5`，精确续接时必须保持选择一致。
逐点最终结果为 `sample.air5_statistics.step*.rank*.bin`，区域结果为
`sample.air5_volume_rms.step*.csv`。GPU 直接读取设备物性缓存并累计，
每端点下载64字节归约量，累计数组只在保存或导出时下载。
此能力限上述小型 Cartesian 验收范围，不能作为任意AIR5边界、
生产物理验证或全GPU后处理的声明。

可选 `wall_mean_render=t` 为上述两种壁面产品增加时间平均图，要求同时
开启统计和渲染，默认关闭。采用与瞬时图相同的相机和固定色标；覆盖
时长为正才生成平均图，JPEG/EPS/VTK 文件名增加 `mean_` 前缀。
VTK 保留各壁面字段的均值、方差、RMS、统计窗口和覆盖时长；
图像只输出预设字段的均值，不自动生成三维平均场图。共享接口和周期
接缝补值来自私有统计副本，不改变流场。NP=1/2 的 x/y/z 分解、空壁面
rank、同后端同拓扑精确续接和内存安全已有短测证据。

可选 `wall_separation=t` 仅用于上述 AIR5 底壁统计，默认关闭。
沿 +x 定义切向，以真实 z 长度加权平均有符号壁面剪切，逐完整步输出
`sample.wall_separation.step*.csv`。相邻非零节点正变负识别为分离，
负变正识别为再附，位置用线性插值；精确零值保留为区间，未成对零点
不报告完整分离泡。当前热气体短测入口速度为零，文件明确标记
`not_applicable_no_positive_inflow`，不能把它解释为物理上没有分离。
零点算法由独立合成序列验收，未新增或认证生产 SBLI 工况。

原位配置可选 `derivative_backend='gpu'`，默认仍为 `'cpu'`。GPU派生量
候选准入32³周期TGV、GPU求解、NP=1/2；笛卡尔路径另允许NP=4的2×2×1分解，
以及643e显式差分，
计算完整步速度梯度、Q、散度及旋度，使用私有halo，不改变推进状态。
该有界候选通过数值、内存安全、实际出图及同后端精确续接检查；重启时
切换派生量后端需显式输出配置覆盖。默认 `products='all'` 仍传基本场及
全部派生量。可显式选择 `products='q_surface'`、`'streamlines'` 或
`'q_streamlines'`，仅向既定TGV预设供给速度及必要的Q。流线预设仍含
明确命名的恒定速度跨分区诊断图，该图不是物理流场。
选定产品共用原渲染调度，不改变统计累计或检查点时刻；紧凑产品不导出
平均流线，开启的统计仍保留。产品选择改变也需显式重启配置覆盖。
当前仍下载密度和三分量动量，在主机按完整步所有权重建速度；Q产品
还需上传私有速度及下载Q，因此只是减少字段供给，不是全GPU可视化。
更大网格和其他边界不在准入范围。自定义流水线需支持新增的产品参数，
详见[原位预设说明](scripts/insitu/README.md)。

静态CURVE原位统计候选限32³ TGV、NP=1或NP=2的x/y/z分解，显式643e和FP64。
仅图片的设备`curve_demo`另有64³ NP=2 x短测，不能据此扩大统计准入。
周期基准使用 `generate_curvilinear_tgv_grid.py --mapping periodic --amplitude 0.15`；
曲壁基准使用 `--mapping y-wavy --amplitude 0.15`，即
`x=xi, y=eta+0.15*sin(xi)*sin(zeta), z=zeta`，上下y边界为bc41，x/z周期。
网格通过输入文件的 `lreadgrid=t` 和 `gridfile` 读取，不由原位配置生成。
曲壁基准是几何诊断检查，不是已充分发展的槽道或湍流物理验收。
周期配置支持既有TGV产品和体积速度统计；曲壁须选择
`products='channel_walls', derivative_backend='cpu'`，可累计速度及壁面统计，
并可选择 `wall_mean_render=t`。渲染要求GPU/EGL，CPU可关闭渲染后累计统计。

CURVE速度梯度使用完整九项逆度量映射到物理坐标，Q/散度不使用计算坐标导数代替。
曲壁内法向由几何切向叉积并指向域内，剪切沿全局+x在壁面切平面的单位投影，
热流为沿内法向的导热通量；`wall_normal_y` 是该单位法向的y分量，通常不等于±1。
保留三层、二阶单边壁面闭合，周期切向使用六阶差分，不修改推进器的边界格式。
空间统计将每个三线性八节点单元的2×2×2 Gauss体积等分到八节点，
周期末端贡献合并至唯一节点。壁面四节点面使用双线性2×2 Gauss面积等分到四节点；
`ASTR_INSITU_CURVE_WALL` 记录每张壁面的面积及三个瞬时面积加权均值，
不表示该壁面在空间上统计均匀。所有积分点Jacobian必须严格为正。

静态网格冻结至新输出的 `resources/grid.h5`，续算不再依赖原输入网格路径，
必须保留完整资源目录和COMPLETE批次。32³、四步与3+1步同拓扑续接、
物理字段和独立测度已有短测检查；曲壁面积的解析截断误差另做16/32/64几何收敛。
恒定物理速度(1,0,0)流线只用于跨x=pi及直线/端点验证，不修改求解器；
实际TGV流线用于字段、接缝和续接检查，不作为解析粒子轨迹。
不准入CURVE NP=4、任意曲壁/AIR5曲线产品、移动网格或生产规模认证。

非关键后处理产品在可安全收敛的失败边界统一停用，并输出
`ASTR_INSITU_PRODUCT_DISABLED`，记录产品、步号、时间和原因。
图片失败不关闭仍能输出的兼容 VTK 几何；几何写盘失败不关闭图片。
缺帧 JSON、帧说明 JSON、生命周期 JSON 和资源 CSV 写盘失败仅报告警告，
不能因诊断文件失败再次终止主计算。资源预算检查仍执行。
共享后端初始化、无法安全收敛的分布式提取、CUDA 上下文或 MPI 故障，
以及求解器数值检查、正式统计和检查点写盘失败仍属致命错误。
此机制不恢复崩溃进程，也不承诺磁盘满后仍能保存检查点。
同配置续算保留停用状态；正常检查点不表示所有图片均已写出。

保存过程被中断时，没有COMPLETE标记的临时批次不能用于恢复。应显式
选择上一个完整checkpoint目录，不拼接不同完整步的流场、统计或渲染
控制文件；即使重新生成校验文件，跨步时钟不一致也会拒绝恢复。
32³ TGV的NP=2/4有界检查已覆盖这一流程，不表示生产任务MPI故障容错。

同一32³周期TGV、GPU、NP=1/2或NP=4的2×2×1范围还可选择轻量速度切片：

```fortran
 products='velocity_slice', derivative_backend='gpu',
 slice_axis='z', slice_index=4,
```

这些条目加入现有 `&insitu_run`，继续配置资源预算和步数或物理时间调度。
方向可选 `x/y/z`，索引为全局节点的0到31，默认 `z,4` 对应z=π/4。
不插值任意平面，不重复选择周期上端点32。GPU只打包该平面的密度和
三分量动量，主机完成端点一致性及速度重建，不下载三维场。切片不经过
的rank仍参与集合调用，分区面切片仅由一侧提供，避免重复单元。
输出JPEG/EPS及VTK几何；切片方向或索引改变需显式重启配置覆盖。
这不是全GPU渲染，也未开放壁面量、曲线网格、AIR5或平均场切片。

ParaView 使用 XDMF3 读取单帧 `data.xdmf` 或段内 `series.xdmf`。
移动目录须连同共享坐标和父段一起移动。仅在求解器及其他写入者均停止
后，才可用 `repair_series.py` 重建段内索引、`combine_series.py` 创建
独立父链索引。它们不修改流场或修复数值状态，也不保证断电耐久性。
完整配置、目录结构和离线导出说明见
[输出工具说明](scripts/output/README.md)，验收范围见
[输出与重启计划](documents/ASTR_OUTPUT_RESTART_REDESIGN_PLAN.md)。
根 CMake 安装会携带这三项工具、说明和两份配置示例；单独安装使用
`cmake --install <build> --prefix <prefix> --component OutputTools`。

## 11. 算例选择与专用处理

完整可启动包见 [GPU_Quickstart](examples/GPU_Quickstart/README.md)：
提供单组分TGV、槽道、平板，以及AIR5 TGV、平板的input.case/input.run、
启动脚本和附加数据生成器。可选 CPU/GPU、NP=1/2、full/scalar，
不依赖 tests/。默认仅三次更新，用于安装和启动检查。
当前没有可直接启用的 AIR5 槽道实现，不能只改 lcomb 来构造反应槽道。

| 类别/名称 | 用途 | 限制 |
|---|---|---|
| tgv | 首次启动、周期验证、性能基线 | 小网格短跑后扩大，统计定义需匹配 |
| 2dvort、hit | 输运及周期流场 | 按已验证三维配置与可复现初场 |
| channel | 壁面、驱动、多 rank | 明确力、壁温、方向和统计窗口 |
| LDC、rti | 多面壁面/重力 | 使用对应现有 flowtype，不凭标题改名 |
| sod、shuosher | 激波捕获 | 程序检查格式、边界、黏性和滤波组合，不支持的组合会停止运行 |
| openshock | 受控开放边界 | 不是任意入射激波通用模板 |
| bl、swbli | 平板及激波边界层 | 剖面、参考量、入口与远场共同定义工况 |
| AIR5 系列 | 固定五组分研发验证 | 不列为全面完成的生产物理能力 |

OpenSBLI 专用模式固定 Mach 2、Re=950、壁温 1.676194、顶面分界 x=40 等，
不是自由参数接口。其他 GPU 支持条件检查也可能依赖 flowtype。
合理的专用物理处理需要保留，配置检查不应通过删代码绕过。

### 11.1 二维挤出平板的原随机壁面吹吸

专项组合使用 `flowtype=bl`、`ninit=2`、`lreadgrid=f`、`743e` MP7-LD
对流、`643e` 黏性、RK3、Sutherland 和 `11/21/41/50/1/1` 边界，关闭滤波。
根 CMake 的 `ASTR_USERDEFINE_SOURCE` 选择提供二维网格挤出逻辑的用户模块。
首次启动需要 `datin/grid.2d`、`flowini2d.h5`、`inlet.prof`、`wallbs.dat`，
并明确设置 `boundary_options.wall_blowing_mode=legacy_random`。此模式在每次实际底壁
更新时重新抽样，CPU/GPU 共用主机生成器，GPU 只接收本地二维壁面速度。
临时种子为1，rank种子为rank+1；默认 `current` 是其他模态/空间扰动模式，
不能用它替代原随机驱动。

新检查点将各rank的完整随机状态及首次调用标记保存到已有 `control.bin`，
四个输入资源与网格度量随批次冻结。不需要额外RNG或精确q附属文件。
恢复仍设置 `lrestart=f`，在 `datin/input.output` 中指定 `restore_directory`，
保留来源根 `resources` 和完整批次，使用同一可执行文件、同一MPI拓扑及
同一随机模式。旧格式检查点和不同随机运行时身份明确拒绝。不能通过更改
输出策略将原随机轨迹迁移到其他拓扑。此挤出组合的其他驱动模式续算未准入。

本地已验证64×32×24区间、dt=0.02、连续10完整步对5+5续算，CPU/GPU
NP=1/2/4八种拓扑各自的同后端连续/恢复状态、缓存、随机序列及控制精确一致；GPU第5/10步
三个设备产品及解码图像精确续接。原尺寸、A800环境和长时物理统计仍待独立
验收，不能把这些短测当成生产DNS已通过。范围及证据见
[专项计划第13节](documents/ASTR_M12_C13_GPU_INSITU_INTEGRATION_PLAN.md#13-m12-r-原随机吹吸精确续算及图片续接)。

## 12. AIR5 使用条件与配置

固定 N2/O2/N/O/NO 双温模型，保留总密度与 N-1 独立质量分数物理架构，
按其专用十一变量布局使用；十一分量不是十一种组分。
ROS-2 局部 6x6 求解属于化学积分，与空间紧致格式的线系统相互独立。

已列出反应 flowtype 进入化学半步、输运步、化学半步。
air5reactor、air5postshock、air5normalshock、air5tgv、air5hbl、air5sbli
与冻结输运类型需区分；lcomb=t 不保证任意 flowtype 启用同样的反应路径。

| input.case字段或执行环境变量 | 可选值 | 默认/限制 |
|---|---|---|
| chemistry.source_mode | coupled / chemical / vt / frozen | 默认 coupled；各值含义见下文，仍受 flowtype 控制 |
| chemistry.convection_limiter | full_state / species_budget / consistent_species / symmetric_species | 默认 full_state；各值采用不同的界面通量限制方法，见下文 |
| chemistry.diffusion_limiter | full_state / layered | 默认 full_state；全通量共用限制系数，或分开限制组分扩散及能量 |
| chemistry.compensation | off / on | 默认 off；on 保存并传播浮点更新中损失的低位余量，不是添加物理补偿源项 |
| chemistry.compensation_restart | initialize | 旧恢复接口参数；不用于新批次，旧checkpoint恢复已关闭 |
| chemistry.top_mode | prescribed / characteristic | 默认 prescribed，直接指定顶面状态；characteristic 按特征波传播方向推进顶面状态 |
| chemistry.top_tau | 有限正实数，秒 | characteristic 必须给定的松弛时间尺度；减小值会增大基础松弛率 1/tau，不是自动优化参数 |
| ASTR_AIR5_PRIMITIVE_REUSE | off / chemistry | 默认 off，重新恢复原始变量；chemistry 复用化学积分已恢复的同一状态原始变量，避免重复计算 |
| ASTR_AIR5_CHEMISTRY_REDUCTIONS | baseline / packed | 默认 baseline；有诊断的半步用4次归约，packed 合并为2次。report-steps 的非报告半步只作1次失败状态归约，两种模式都不跳过失败检查 |
| chemistry.source_evaluation | joint / source-only | 默认 joint；source-only 仅供 GPU，将 ROS-2 第二阶段改为只计算实际使用的源项，不计算未使用的 Jacobian |
| ASTR_AIR5_CHEMISTRY_BLOCK_SIZE | 128 / 32 | 默认 128；GPU 化学核的每块线程数，不改变节点对应关系或单元内运算顺序 |
| ASTR_AIR5_CHEMISTRY_DISPATCH | general / specialized | GPUFusion 上 project 默认 specialized，其余默认 general。specialized 由主机按同一标志选择报告或非报告入口，不改数值计算和诊断频率；在已测 gfx906 平台不建议给 project 显式指定 general |
| ASTR_AIR5_FLUX_HALO | separate / packed / packed-overlap | 默认 separate，分别交换扩散通量字段；packed 合并为每方向一组 27/33 分量；packed-overlap 还在当前 MPI 请求期间预打包下一 MPI 方向。复用原传输后端，不改变物理节点、hm 层数或数值格式；增加按面面积增长的私有缓冲。已有本地短窗正确性及五轮完整步成本记录，不代表生产规模或 A800 性能验收 |
| chemistry.low_activity_threshold | 非负实数，0关闭 | 默认0。正阈值按每化学半步的组分生成/消耗、化学和振动松弛能量、温度影响联合指标，决定是否保持该单元整个热化学半步不变。本地研究阈值1e-4已通过G1/G2留出、CPU/GPU及同策略精确续算；强活性短窗未触发跳过且没有整步收益，不推荐直接用于生产。精确和非精确恢复均要求同阈值、算法版本及化学策略；不支持恢复时切换筛选策略 |
| ASTR_AIR5_LAUNCH_TUNING | fixed / auto | 默认 fixed，沿用原线程块；auto 在每次启动前期按 rank、化学半步及体内/顶面分别学习，扩散通量核单独学习，收齐样本后固定，不改变数值公式；已通过本地 NP1/NP2 功能及数值检查，平台和总体性能待测 |
| ASTR_AIR5_CHEMISTRY_DIAGNOSTICS | every-step / report-steps | 默认 every-step；report-steps 只在报告步计算工作计数和极值，化学失败检查仍在每个半步执行 |
| chemistry.chemistry_tolerance | baseline / loose / tight | 默认 baseline；三档 ROS-2 局部误差参数，具体数值见下文，不是完整 CFD 误差保证 |
| chemistry.step_history | off / previous | 默认 off；previous 用上一化学调用的建议子步作为下一次试探初值，仍执行接受、拒绝和物理检查 |
| chemistry.ros2_terminal_policy | project / reject-only | FP64 AIR5 C++ GPU 默认 project；CPU 和 CUDA Fortran 仍用 reject-only。只处理化学子步末态，合法末态沿原路径处理 |
| chemistry.filter_mode | legacy / conservative-flux | 默认 legacy；conservative-flux 是显式选择的新保守通量式滤波，只有 lfilter=t 才施加滤波 |

**化学求值与积分控制**

`source-only` 不改变第一阶段 Jacobian、6x6 LU、ROS-2 系数和误差估计。
第二阶段仍检查实际源项、T/Tv、压力及模型有效域，但不再因未使用的
Jacobian 非有限而拒绝该阶段。CPU 路径使用 `joint`。

`project` 只在 ROS-2 子步末态出现负组分时尝试修正。投影保持密度、
元素质量、总能量和候选振动能；若不能满足误差预算或恢复有效的双温状态，
仍拒绝该化学子步。精确续算必须和检查点使用相同策略。缺少策略字段的
既有 AIR5 检查点，C++ GPU 精确恢复时须在输入中显式指定 `reject-only`。
GPUFusion 的 AIR5 化学耦合编译单元用独立 `-O1` 设备镜像规避已复现的
gfx906 高优化级设备访问错误；其余计算模块保持原编译选项。

三档容差的 `(rtol, atol_factor)` 分别为 `baseline=(1e-9,1e-13)`、
`loose=(1e-8,1e-12)`、`tight=(1e-10,1e-14)`。组分与振动能使用各自的
绝对尺度，不能将 `atol_factor` 当作所有守恒分量共用的有量纲误差。
局部误差控制不保证每个痕量组分的相对精度。当前本地窗口中三档容差
没有产生可靠性能差异，不能把 `loose` 直接推荐为更快的生产设置。

`previous` 保存逐节点建议步长，首次没有历史时使用基线初值。建议值限制
到当前化学半步长度，试探失败不提交历史。历史不参与共享节点平均或
空间滤波；启用后纳入现有检查点。该选项在当前本地窗口略增耗时，保留
作为可选对照，不默认开启。

**保守滤波候选**

`conservative-flux` 将滤波修正写成相邻节点之间的成对交换，结合逐组分
预算、质量一致性和双温能量约束，不对负组分逐点截零。内部保留十阶
中心滤波，物理边界采用已批准的五阶因子化闭合；与 `legacy` 是不同
数值算法，不是滤波存储方式的同义选项。两者均可选择
`ASTR_GPU_FILTER_WORKSPACE=scalar|full`，默认仍为 `scalar`。
压力保护使用模型导出的凸充分条件，接近压力下界时可能比原有效域更保守。

新候选已有周期纯滤波、多方向 MPI、补偿、完整耦合短步和精确续算证据。
最新完整场误差及成本窗口为本地64³区间、24步、`dt=1e-10 s`；不能据此
认定长时反应平板或 SBLI 已验证。另有64×128×16节点、NP2 x-slab、
dt=0.25 ns的两组24000步/6 us发展窗：工程配置的初末状态及监测
逐值一致，但尚未定常，不是独立物理参考验证。模式、积分容差、历史开关及源项求值
模式记录在现有 `air5_config.bin`；精确续算必须保持这些数值身份一致。
GPU 线程块和报告频率不因此成为新的物理模型。

`ASTR_AIR5_LAUNCH_TUNING=auto` 的化学候选为每块 32、64、128、256 个线程，
扩散候选为 `(8,8,8)`、`(32,2,1)`、`(32,4,1)`、`(32,4,2)`、`(32,8,2)`。
先排除设备或核资源不允许的配置，不以最低占用率淘汰合法候选。
本次启动的前 5 个完整步使用原配置，之后每候选轮换采样 6 次，按同 stream
GPU 事件的中位数选择。第 64 个完整步结束时只采用已完成的平衡轮次，
没有完整轮次则保留原配置，不中止求解。未调用的顶面上下文也不导致失败。
化学原配置由 `ASTR_AIR5_CHEMISTRY_BLOCK_SIZE` 决定，扩散原配置为 `(8,8,8)`。

重启后重新预热和学习，不保存跨运行调优缓存，不为此增加检查点数据。
`AIR5_TUNING_*` 输出包含候选合法性、全部样本、启动内步号、均值、范围和
最终选择。多 rank 验证或需要完整保存这些记录时，使用 MPI 的逐 rank 日志，
例如 Open MPI 的 `--output-filename mpi_output`，避免合并 stdout 的切块交错。
核事件时间不包含 MPI 等待，也不代表完整步加速；总体收益须包含学习成本另测。

诊断入口特化可与 `auto` 组合，仍使用原四个化学逻辑上下文，不按入口符号
增加学习状态。该上下文的候选线程块必须同时满足报告和非报告入口的资源
要求，并按正常调用得到的事件样本选择。`specialized` 不是跳过化学计算或
关闭错误检查；报告/非报告步仍由 `ASTR_AIR5_CHEMISTRY_DIAGNOSTICS` 决定。

通量合包仅适用于 AIR5 扩散通量：应力 6、能量 3、物种 15、振动能 3，
共 27 分量；分层扩散限制另有 6 个能量分量，共 33。有效 halo 数据量不因
合包而减少，减少的是消息组、打包和散包调用；不平均通量物理共享节点。
传输仍由 `ASTR_GPU_HALO_TRANSPORT` 选择。host-staged 模式复用固定主机
发送/接收槽，pinned 模式使用一次分配、循环复用的页锁定内存；device-aware
模式直接传设备缓冲，不分配这些主机槽。

每个发生跨 rank 交换方向的额外设备缓冲约为
`4 * hm * 横向节点数A * 横向节点数B * 分量数 * sizeof(real_kind)` 字节，主机暂存
模式另有同量级主机缓冲。这里只包含面 halo，不是全场缓存，但长条子域的
横向大面仍可能需要较多内存。合包不会扩大原通用缓冲，也不会减少有效网络
负载。空邻居 `MPI_PROC_NULL` 侧不作无用 D2H。

只有至少两个 MPI 分解方向时才有下一方向可预打包；单方向 slab 的
`packed-overlap` 仍执行合包，没有该重叠机会。调用返回前完成所需接收和散包，
不在未到位的 halo 上计算 RHS。私有缓冲不进入检查点，切换这些通信选项不
改变数值配置；已通过本地同拓扑精确续算检查，不代表目标平台的性能准入。

GPU AIR5 的保守滤波和对称组分通量消息沿用
`ASTR_GPU_HALO_TRANSPORT`。`device-aware` 直接向支持CUDA的MPI传入
连续设备缓冲；其他取值使用一次分配、循环复用的固定pinned私有缓冲，
不在每次通信中分配或注册主机内存。`pageable` 对公共halo的含义不变，
不把AIR5私有缓冲改为pageable。同rank的周期消息在设备内复制，
没有远端邻居的物理方向不传输私有面数据。唯一面仅发送实际使用的
11分量通量，共享端点仅发送22分量q及补偿，不重复发送完整滤波条带。
设备指针接口不保证MPI内部一定使用P2P，也不意味着输出或检查点无回读。

私有通信以最大横向节点数`A`预分配缓冲。相对旧实现，设备端新增
`528*A`字节的唯一面/端点缓冲；主机暂存路径另新增`4752*A`字节
固定pinned缓冲（hm=5、FP64），device-aware不分配这组主机镜像。
例如64³区间的NP1或NP2 x分解，`A=65*65`，每rank分别新增约
2.13 MiB设备内存和19.15 MiB pinned内存。旧CPU工作缓冲仍保留，
因此减少主机传输不等于减少进程总内存。

这两种私有通信路径已有CPU/GPU、scalar/full、NP1、NP2三方向和
NP4/8混合拓扑的本地短测证据；NP4/8共享两张卡，仅证明正确性。
`chemistry/packed`组合的本地64³区间五轮完整步中位耗时为pinned
单/双卡2.315811/1.404472秒、device-aware为2.314148/1.373335秒。
packed单项无可辨别的整步收益，仍可显式选择以减少报告归约次数。
物性复用默认off、归约默认baseline均不变；不据此保证其他算例或
硬件上的收益。完整范围和样本见
[阶段实施记录第61节](documents/ASTR_AIR5_STAGE_COORDINATION_LOCAL_RESULTS_20261013.md#61-2026-10-18-le1-le3本地交付与五轮成本)。

本地工程对照的推荐候选如下。在input.case的对应组内设置字段，不重复创建已有组：

```fortran
&precision_options
 gpu_precision_mode='fp64'
/
&chemistry
 source_evaluation='source-only',chemistry_tolerance='baseline',
 step_history='off',filter_mode='conservative-flux'
/
```

执行配置仍可在环境中设置：

```bash
export ASTR_GPU_SYNC_MODE=explicit
export ASTR_GPU_HALO_TRANSPORT=pinned ASTR_GPU_FILTER_WORKSPACE=scalar
export ASTR_AIR5_CHEMISTRY_BLOCK_SIZE=32
export ASTR_AIR5_CHEMISTRY_DIAGNOSTICS=report-steps
```

这不是独立的算例启动脚本。输入仍需显式启用 AIR5、滤波及其已登记
边界组合，并匹配下文的组分限制器、补偿和特征顶面配置。
复现相同AIR5轨迹时设置exact_restart=t；非精确模式的完整状态与新统计窗口规则见10.6节。
上述候选仅推荐用于复现本地
已验证的误差/成本对照，不改变程序默认值，也不代表 A800 性能推荐。
完整基线/候选参数、五轮命令和本地交付清单见
[阶段协同实施记录](documents/ASTR_AIR5_STAGE_COORDINATION_LOCAL_RESULTS_20261013.md#53-2026-10-17-本地交付收口结论)。

**反应与能量交换：chemistry.source_mode**

- `coupled`：启用化学反应和振动-平动能量交换。
- `chemical`：仅保留化学反应源项，不保留独立的振动-平动松弛源项；不意味着反应与能量无关。
- `vt`：仅保留振动-平动能量交换，关闭改变组分的化学反应源项。
- `frozen`：关闭上述两类局部源项。空间输运是否启用仍由算例和 diffterm 等设置决定，不是冻结整个流场。

**对流通量限制：chemistry.convection_limiter**

限制器在高阶更新可能产生负组分或不可接受的双温状态时，减少高阶通量修正。
它改变离散结果，不是可以任意互换的性能选项。

| 取值 | 算法区别 |
|---|---|
| `full_state` | 对同一界面的全部 11 个守恒分量使用共同限制系数；组分非负及热力学约束共同决定这个系数，痕量组分可能因此影响动量通量。 |
| `species_budget` | 仍共用全部 11 分量的界面系数，但组分非负由各单元允许流出的组分量约束，去掉辅助面状态中重复的组分检查；密度和热力学检查保留。 |
| `consistent_species` | 先限制流体通量，再在固定流体通量下限制总和为零的组分修正；N2 通量仍由总质量通量减去其他组分通量得到。保留用于对照，不因已实现就认为压力平衡和长时物理误差已达标。 |
| `symmetric_species` | 对五个组分对称构造候选通量，联合约束组分非负、总质量通量一致性及气体常数加权通量，并同步修正组分携带的能量；不再让一个痕量组分直接决定全部流体分量的共用系数。 |

**扩散通量限制：chemistry.diffusion_limiter**

- `full_state`：组分、动量和能量扩散采用共同的界面限制系数。
- `layered`：先限制组分扩散并一致修正其携带的能量，再根据热力学可接受性检查能量相关修正。不是取消能量约束，也不是让各分量完全独立更新。

AIR5 受控验证采用 `symmetric_species + layered`，但程序默认仍是
`full_state + full_state`。要复用前者必须显式设置两个变量，不能依赖默认值。
交付范围和未关闭的物理门槛见
[部署能力边界](documents/ASTR_RELEASE_PROD_CAPABILITY_SCOPE.md)。具体生产配置
另附对应版本的验证记录，不将开发分支的全部历史验证作为随包能力承诺。

**补偿及顶面设置的条件**

COMPENSATION=on 要求 AIR5、11 分量、三维 air5hbl/air5sbli、RK3，
不使用浸入边界或海绵层。它额外保存低位余量并参与重启，不能理解为放宽保正容差。
TOP_MODE=characteristic 使用局部法向传播速度区分传入和传出波，并对需要指定的
传入状态采用松弛；TOP_TAU 只是基础时间尺度，实际强度还由边界处理决定。
这些 AIR5 顶面设置与第 6 节的单组分 boundary_options.nscbc_farfield_mode 不是同一接口。

ASTR_AIR5_FILTER_VALIDATION=on、ASTR_AIR5_TOP_GPU_VALIDATION=on、
ASTR_AIR5_TOP_RESTART_VALIDATION=on 分别允许程序进入 AIR5 滤波组合、
GPU 特征顶面和特征顶面重启。需要这些功能但未明确设置时，相应检查会停止运行。
它们不会执行验证，也不会自动证明算例正确，不应为消除报错而全部打开。
AIR5 full/scalar 滤波已有实现；使用补偿、滤波和特征顶面的组合时，
仍须核对对应工况的短窗、重启及多 rank 对照记录。

HBL 使用 datin/air5_hbl_profile.dat 等专用输入。
域长文件 datin/air5_hbl_domain.dat 格式：

```text
air5_hbl_domain_v1
Lx Ly Lz
```

实际文件第二行填写数值，不是字母。当前 AIR5 要求 nondimen=f、
num_species=5、turbmode=none；使用有量纲状态，不照搬无量纲 TGV 参考量。

剖面 datin/air5_hbl_profile.dat 每个数据行固定 13 列：

```text
y rho u v w p T Tv Y_N2 Y_O2 Y_N Y_O Y_NO
```

此处为字段说明，不是可直接写入数据区的标题。空行和 # 注释可用，
# x_origin=... 可记录正的流向起点。采用 SI 单位：位置 m、密度 kg/m³、
速度 m/s、压力 Pa、温度 K，质量分数无量纲。
y 必须严格递增，组分非负且和为 1，rho/p/T 必须满足当前混合气体状态方程。
读取后按 y 线性插值，密度由插值后的 p、T 和组分重建；
超出剖面范围使用端点状态，因此必须检查剖面是否覆盖实际网格。

入射文件 datin/air5_incident_shock.dat 的结构为：

```text
air5_incident_shock_v1
x_top y_top normal_x normal_y normal_z
q1 q2 q3 q4 q5 q6 q7 q8 q9 q10 q11
q1 q2 q3 q4 q5 q6 q7 q8 q9 q10 q11
```

后三行为数值占位说明。两行 q 分别为上游、下游守恒状态，
存储顺序是 rho、三个动量密度、总能量密度、五个组分密度
（N2/O2/N/O/NO）、振动能量密度。五个组分槽位的存储不改变 N-1 独立组分约束。
总能量定义必须使用当前热化学模型，不能自行用常 gamma 公式替代。
当前读入器要求正的 x_top/y_top、单位法向且 normal_z 近零，
并检查压缩激波状态与法向守恒通量一致性。此文件不能用单组分 51 行代替。

新格式AIR5批次自动恢复权威q、carry及已登记缓存/历史，不依赖旧字段文件。
域文件和入口剖面必须存在；二维`air5_hbl_initial_field.dat`可省略，
此时从入口剖面生成沿x均匀的初态。检查点只冻结实际存在的二维初场，
不会因选择剖面初始化而要求补造文件；SBLI的入射激波文件仍为必需。
旧补偿checkpoint和以 `initialize` 把旧文件转为零carry的恢复方式已关闭。
不得通过清零补偿或删除版本字段修复不完整批次。

单位状态、短窗、拓扑、重启和声学通过不代替真实反应 SBLI 长时验收。
仍需检查模型适用性、分辨率、入口、热流/摩阻、元素和能量收支、滤波与统计敏感性。
非有限量、状态码或保正失败应定位原因，不靠截断组分或放宽容差强行跑完。

## 13. 故障处理

| 现象 | 首先检查 |
|---|---|
| 找不到测试源文件 | BUILD_TESTING=OFF 是否生效，是否复用了旧缓存 |
| 找不到 examples | 精简包仍需保留原示例目录 |
| HDF5 模块/链接错误 | Fortran ABI、HL/Fortran 库、MPI 是否匹配 |
| 计算节点缺库 | 计算节点环境、模块和挂载路径；登录节点 ldd 不足以保证 |
| MPI_Init/PMIx 错误 | 启动器、MPI 库、临时目录和权限；不一律归因 GPU profiling |
| GPU 不可见/误绑定 | 调度资源、CUDA_VISIBLE_DEVICES、local rank |
| device-aware 拒绝 | 编译查询、运行栈和 MPI 前预绑定 |
| 零场、CFL=0/Inf | flowtype、九字段顺序、CRLF、剖面和网格 |
| Unsupported configuration | 逐项核查格式、边界、方向、拓扑，不能删除配置检查来强行运行 |
| monitor 文件存在 | 新目录续算与 status=new；保留旧证据 |
| 重启字段缺失 | checkpoint 与辅助/补偿/顶面元数据是否成套 |
| 内存不足 | halo、工作区、host 缓冲和统计内存，不只估五变量物理场 |
| 统计突变 | 输出相位、累计重置、重启和实际物理开关 |

保留完整日志、输入、环境、版本和最后完整 checkpoint，记录首次失败步号和 rank。
启动依赖故障与科学数值失败分开处理，不自动修改物理条件来消除错误。

## 14. 部署验收及复现记录

部署不绑定某一超算平台。已有验证记录仅适用于记录中的环境和
二进制，不能替代新部署环境的验收；CUDA Fortran 版本仍要求受支持的 NVIDIA
GPU 和 NVHPC 工具链，不代表已经支持 AMD/DCU。

最小顺序：独立构建与依赖检查 -> 单 rank 短跑与设备绑定 ->
CPU/GPU 同相位 -> 多 rank 与目标通信 -> 输出重启 -> 目标物理长窗。

依赖检查不能只查 `ldd` 是否出现 `not found`。还要核对 MPI 启动器、
Fortran 编译包装器、HDF5 构建记录和二进制实际加载的 MPI 库是否属于
同一套兼容环境。编译器运行库及 MPI 动态加载的通信组件也需在实际计算节点
验证。登录节点检查通过不证明驱动、GPU 绑定或 CUDA-aware 传输可用。
平台模块名、路径、GPU 架构及调度器启动方式应由部署方填写，不能照搬
示例中的本地路径。先通过主机中转通信，再对 device-aware 单独验收。

更换编译器、MPI/UCX、驱动、GPU 或数值配置，按影响面重新验证。
文档更新无需重跑昂贵生产任务。生产包不带测试，可由开发分支的外部验收工具
检查同一二进制。

每个运行包记录：

- 源码版本、自定义修改记录、构建选项、二进制校验值。
- 编译器、MPI、HDF5、驱动、GPU、CPU/GPU 资源及拓扑。
- 输入、网格/入口版本、生效环境变量。
- 时间步、恢复时间、实际物理终点、输出和平均策略。
- 误差定义、比较相位、阈值，以及通过/失败/未测试结论。

校验值可写离线清单，不要求程序启动打印 SHA256。
对外共享运行记录前，移除账户、凭据、内部主机名及个人目录信息。

## 15. 源码与配套文档索引

| 主题 | 实现 |
|---|---|
| 构建 | CMakeLists.txt、src/CMakeLists.txt |
| 命令和输入/I/O | src/astr.F90、src/cmdefne.F90、src/readwrite.F90 |
| 初场/网格/分解 | src/initialisation.F90、src/gridgeneration.F90、src/parallel.F90 |
| 边界和支持条件检查 | src/bc.F90、src_gpu/boundary_gpu.cuf、src_gpu/case_capability_gpu.cuf |
| OpenSBLI 特例 | src/conservative_boundary_runtime.F90 |
| 设备和通信 | src_gpu/device_runtime_gpu.cuf、src_gpu/halo_transport_gpu.cuf |
| 推进和计时 | src/mainloop.F90、src_gpu/mainloop_gpu.cuf、src/benchmark_runtime.F90 |
| AIR5 | src/chemistry_runtime.F90、src/chemistry_boundary_state.F90、src/chemistry_boundary.F90 |
| 统计 | src/statistic.F90、src_gpu/production_statistics_gpu.cuf、src/chemistry_monitor.F90 |

配套文档：

- [算例生成与启动](examples/GPU_Quickstart/README.md)：非反应流和实验性 AIR5 示例。
- [输入数据字典](documents/ASTR_DEPLOYMENT_INPUT_CONTRACT.md)：网格、入口、初场及专用状态字段。
- [能力边界](documents/ASTR_RELEASE_PROD_CAPABILITY_SCOPE.md)：物理模型与可选组合限制。
- [部署验收清单](documents/ASTR_RELEASE_READINESS_CHECKLIST.md)：目标计算环境的检查顺序。
- [验证结果摘要](documents/ASTR_RELEASE_LOCAL_REGRESSION_20260929.md)：已执行检查及其适用范围。
- [源码许可说明](documents/ASTR_RELEASE_SOURCE_PROVENANCE_REVIEW.md)：已有版权声明与待核实事项。

新工况应另外准备单位与参考量说明、网格及入口数据、时间步依据、输出计划和
预先确定的误差判据。不要将示例成功运行直接作为目标工况物理正确性的证明。
