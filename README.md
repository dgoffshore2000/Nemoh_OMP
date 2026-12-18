# Nemoh_OMP

**语言 / Language:** [中文](#chinese) · [English](#english)

**仓库 / Repository:** <https://github.com/dgoffshore2000/Nemoh_OMP>

<a name="chinese"></a>

---

## 中文

### 简介

Nemoh_OMP 是 [NEMOH](https://gitlab.com/lheea/Nemoh) 的第三方维护分支（unofficial fork）。NEMOH 是基于边界元法（BEM）的频域水动力求解器，计算浮体的一阶波浪载荷（附加质量、辐射阻尼、绕射力）与二阶 QTF。本分支在原版之上加入 OpenMP 并行、求解器与内存优化、输入格式简化、网格水线自动裁剪（水线以上部分不参与计算）、近场/远场二阶漂移力、QTF 全链单进程，以及可切换的 Green 函数内核。改动只涉及新增功能与性能，**既有输入的结果保持不变**——每次升级都以逐字节回归为验收线，见 [`CHANGELOG.md`](CHANGELOG.md)。

> ### 非官方分支声明
>
> 本仓库由第三方独立维护，与 [École Centrale de Nantes](http://www.ec-nantes.fr)（Centrale Nantes）、LHEEA 实验室、FLOATECH 项目组及 NEMOH 原作者**均无隶属、合作或背书关系**。"NEMOH" 是上游项目名，此处仅用于指明来源。
>
> 问题反馈请在本仓库提 issue，请不要提交给上游作者。

> ### 依据 GNU GPL v3 第 5(a) 条的修改声明
>
> 本作品已由第三方修改。上游基线为 NEMOH v3 系列（<https://gitlab.com/lheea/Nemoh>）。修改自 2026 年 11 月起持续进行，内容包括：BEM 主链 OpenMP 并行化（含 QTF 三阶段）、线性求解器替换（Gauss-Jordan 全逆改为 LU 分解 + 多右端回代）、`nemoh.conf` 统一配置与日志、`Nemoh.cal` 简化输入格式、二阶平均漂移力（近场 Pinkster 压力积分 + 远场 Kochin 动量法）、QTF 单进程链路、差频 QTF 虚部改 AQWA/WAMIT 约定、网格水线自动裁剪（`preProcessor/Mesh.f90`）、健壮性加固（坏输入显式失败、NaN 自检、拓扑检查），以及可选的 `libDelhommeau` Green 函数内核（Apache-2.0，见 [`THIRD_PARTY_NOTICES.txt`](THIRD_PARTY_NOTICES.txt)）。
>
> 每次修改的日期与范围逐条记录在 [`CHANGELOG.md`](CHANGELOG.md)；每个被修改的源文件头部另有 `Modified by` 与 `Changes in this file` 说明。

### 上游项目与署名

NEMOH 由 Centrale Nantes 的研究人员开发逾 30 年，是最早的开源 BEM 水动力软件之一，典型用途为浮式结构（含浮式风机基础、波浪能装置）的动力响应评估与性能分析。

Copyright © 2022 Ecole Centrale de Nantes

This product has been developed at [Ecole Centrale de Nantes](http://www.ec-nantes.fr) by
G. Delhommeau, A. Babarit, J. Singh, P. Guével, J.C. Daubisse, R. Kurnia.

上游代码与文档：<https://gitlab.com/lheea/Nemoh>

推荐引用：Kurnia, R., Ducrozet, G. (2023). *NEMOH: Open-source boundary element solver for computation of first- and second-order hydrodynamic loads in the frequency domain.* Computer Physics Communications, 292, 108885.

### 相对上游的主要改动

下表是逐项改动与它的证据。**每一行都对应源码里可查的改动**：该列出的文件在头部另有 `Changes in this file` 逐条说明（见上一节的修改声明）。

| 方面 | 改了什么 | 主要文件 | 实测 / 验收 |
|---|---|---|---|
| 并行 | BEM 主链按 problem 级 OpenMP 并行，QTF 三阶段同样并行；面元的临时数组改为线程私有、每线程分配一次，不再 N² 次；取出的源面元缓存复用 | `Solver/Core/GREEN_2.f90`、`Solver/NEMOH.f90`、`QTF/Solver/MQSolver.f90`、`QTF/PreProcessor/MQpreprocessor.f90` | 16 线程 vs 1 线程末位差 ~1e-6（浮点求和次序），线程数不改变算法 |
| 求解器 | Gauss-Jordan 全逆改为 LU 分解 + 多右端回代（`solver = lu`，默认）；保留 `gauss` 与 legacy `invert`；影响矩阵可共享或私有（`matrix = auto`） | `Solver/Core/M_SOLVER.f90`、`Solver/Core/SOLVE_BEM_DIRECT.f90`、`Common/MConfig.f90` | 大网格求逆降约 25 倍；`invert` 只为复现 2026 年前的结果 |
| 配置 | 一个 `nemoh.conf` 管全链（pre / solver / post / QTF），查找顺序 `$NEMOH_CONF` → 算例目录 → exe 目录；优先级 内置 < `input_solver.txt` < 环境变量 < `nemoh.conf` | `Common/MConfig.f90` | 启动横幅打印实际生效的配置文件与线程数 |
| 日志 | 统一控制台版式：横幅、编号小节、对齐的 key = value、pip 式进度条；警告计数并落盘 | `Common/MReport.f90`、`Common/MLog.f90`、`Common/Logfile.f90` | 纯 ASCII（GBK 控制台），`progress = plain\|bar\|off` |
| 输入 | `Nemoh.cal` 支持简化布局：点/面数自动统计、DOF 掩码、静水力开关；经典布局仍兼容 | `Common/MNemohCal.f90`、`preProcessor/Main.f90`、`preProcessor/BodyConditions.f90` | 上游算例不改一行即可运行（现仓库只留 `testMPV`） |
| 网格 | `preProc` 读入网格后在 z = 0 自动裁剪：水面以上的面板删除，跨水线的面板切成 z ≤ 0 的四边形 / 三角形；z = 0 的平面面板（去除不规则频率用的 lid）原样保留并把节点钉在 z = 0（下游以 `XM(3) < 0` 或面板最小 z < 0 判湿表面，lid 必须保持 z = 0），水线交点若与已有 z = 0 节点重合则复用它，湿表面与 lid 共节点；只把 z ≤ 0 的表面写入 `mesh/L10.dat`、`L12.dat`，后续各阶段都用这份网格；输入网格文件不改，全在水下的网格零改动 | `preProcessor/Mesh.f90`（`CLIP_WATERLINE`、`COMPUTE_MESH_GEOMETRY`、`REPORT_WATERLINE_CLIP`）、`preProcessor/Main.f90` | 无 z > 0 节点时 698 个结果文件与上一版逐字节一致；整箱体裁剪后与显式湿表面网格逐字节相同（62 → 36 面板，排水 4.0 m³）；斜切箱体、ISYM=1 半体同样一致；带 z = 0 lid 的箱体（含无 z = 0 节点环的网格，78 / 68 面板均 → 42）与显式共形 lid 网格全链逐字节一致 |
| 二阶漂移力 | 近场 Pinkster 压力积分（可逐体）、远场 Kochin 动量法；`n_z = 0` 使水平分量严格用远场；`Near-field = 2` 另写组合文件 `Drift_Force_unified.tec` | `postProcessor/MPP_NearField.f90`、`MPP_FarField.f90`、`MPP_DriftCombine.f90`、`QTF/Solver/MQSolverPreparation.f90` | 远场 Fx/Fy 与 AQWA 相关系数 1.000、MAE 0.14 / 0.10（分母取联合峰值）；组合输出与离线重算逐点 max\|Δ\| = 0 |
| QTF | `QTFall` 单进程跑 preProc → solver → postProc；差频虚部改为 AQWA/WAMIT 约定；新增 Pinkster 解析项，`Contrib` 1/2/3/4 分别对应 DUOK / +Pinkster(仅差频) / +HASBO / 全量（才需自由面网格）；超出的一阶表上限的和频半支置零 | `QTF/All/Main.f90`、`QTF/Solver/MQSolverPinkster.f90`、`MQSolverAsymp.f90`、`QTF/PreProcessor/MInfluenceMatrix.f90` | 相对 1.75 的 689 个输出文件逐字节一致（含 5 张 QTF 表） |
| 相位参考 | `phase refer 0\|1` 选原点或 COG，`φ_cog = φ_org + k[(x_G − X_eff)cosβ + (y_G − Y_eff)sinβ]`，只在写文件那一刻平移 | `Common/MNemohCal.f90`、`postProcessor/MPP_Compute_RAOs.f90`、`postProcessor/Main.f90` | 默认 0 时输出与旧版逐字节相同 |
| 单进程 | `NemohAll` 一次跑完三阶段，`--upto=pre\|solver\|post` 可分阶段停；`--- Hydrostatic ---` 只算静水力 | `SolverAll/NemohMain.f90`、`Solver/EntrySolver.f90`、`preProcessor/EntryPre.f90`、`postProcessor/EntryPost.f90` | 与原三个独立可执行的结果一致 |
| 健壮性 | 坏输入一律显式失败而非静默出错值；结果 NaN 全矩阵自检；网格拓扑检查；`X0(0)` 在 `Y = 0` 时未初始化（上游缺陷）改为显式置 0 | `Common/Elementary_functions.f90`、`preProcessor/Mesh.f90`、`Common/Mesh.f90`、`Common/Identification.f90` | 修 `X0(0)` 后 ASYMP 与总 QTF 不再在对角 `w1 = w2` 行出现 NaN |
| 内核 | 可选 `libDelhommeau`（Apache-2.0）Green 函数实现：路线 A 取 Rankine + APD 表 + 渐近式，路线 B 另取波部；运行期开关 `NEMOH_GREEN_LIB`，默认 native | `Solver/Core/M_GREEN_LIB.f90`、`GREEN_1.f90`、`GREEN_2.f90`、`INITIALIZE_GREEN.f90` | 默认设置下与 1.75 逐字节相同；路线 A 总 QTF 最大偏差 2.05E-05 |
| 验收 | 逐字节回归线：同一算例、同一线程数，`results/`、`mesh/`、`Motion/`、`Mechanics/`、`QTFPreprocOut/` 全部比对 | `TestCases/testMPV` | MPV（43 周期 × 9 浪向 + 五张 QTF 表）689 个文件全等 |

### 本仓库不含二进制文件

源码仓库里没有 exe / dll，请自行编译；GPLv3 允许分发二进制，但分发时必须同时提供 Corresponding Source，本仓库只托管源码，因此天然满足。

本仓库的 `.gitignore` 排除 `*.exe` 与 `*.dll`，二进制不进版本历史。Windows 预编译包以 zip 形式挂在 [**Releases**](https://github.com/dgoffshore2000/Nemoh_OMP/releases) 页：两个 exe、六个 DLL（MinGW-w64 运行库 + OpenBLAS）与一份 `nemoh.conf`，解压即可运行，无需 Fortran 工具链。

Windows 注意：默认构建链为 MinGW-w64 + gfortran，产物依赖 `libgomp-1.dll` 等运行库。把 `exe` 单独拷到其他机器会因缺库而无法启动，需一并复制运行库，或自行加 `-static` 链接。

### 编译

用 CMake 编译全部可执行文件（在仓库根目录执行）：

```shell
cmake -S. -Bbuild
cmake --build build
```

产物在 `bin` 目录。

只编其中一个目标时用 CMake 的 `--target`。主目标有两个：

- `NemohAll` —— 整个一阶链路（preProc → solver → postProc）在一个进程里跑完
- `QTFall` —— 整个 QTF 链路（QTFpreProc → QTFsolver → QTFpostProc）在一个进程里跑完

分阶段的独立可执行文件（`preProc`、`solver`、`postProc`、`QTFpreProc`、`QTFsolver`、`QTFpostProc`）只在给出 `-DNEMOH_STAGE_EXES=ON` 时才构建，它们就是把上面两条链拆开。

相关 CMake 选项：

| 选项 | 默认值 | 含义 |
|---|---|---|
| `NEMOH_OPENMP` | `ON` | 频率循环的 OpenMP 并行 |
| `NEMOH_STAGE_EXES` | `OFF` | 同时构建分阶段独立可执行文件 |
| `NEMOH_DOUBLE_PRECISION` | `OFF` | 把默认 `REAL`/`COMPLEX` 提升为双精度 |
| `EXECUTABLES_OUTPUT_DIR` | `bin` | 可执行文件的输出目录 |

编译器由 CMake 自行选择，也可在配置阶段用 `CMAKE_Fortran_COMPILER` 指定，例如：

```shell
cmake -S. -Bbuild -DCMAKE_Fortran_COMPILER=gfortran
```

上游声明用 GNU `gfortran` 与 Intel `ifort` 测过。本分支只在 Windows 上用 MinGW-w64 `gfortran` 构建与验证（GCC 16.2、`-O3`、OpenMP）；CMake 文件里的 `ifort` 分支（`-Qopenmp`）是继承自上游的，本分支未实际验证。

### QTF 输出的符号约定（AQWA / WAMIT）

`QTFsolver` 写出的**差频** QTF 采用 AQWA/WAMIT 的虚部约定：各 `QTFM_*` 分量文件与 `OUT_QTFM_N.dat` 里的 `Im(QTF)`，相对原始 Nemoh 输出取了共轭。**和频** QTF（`QTFP_*`、`OUT_QTFP_N.dat`）保持原符号；实部与浪向映射未动。

这条规则集中在一处，即 `QTF/Solver/MQSolverOutputFiles.f90` 的 `DIFF_QTF_IM_SIGN = -1.0` 与 `SUM_QTF_IM_SIGN = +1.0`。把 `DIFF_QTF_IM_SIGN` 改回 `+1.0` 再重编，即可恢复历史约定。在 FPU 73×73×9 网格上与 AQWA `ANALYSIS.QTF` 对比：慢漂移差频虚部的相关系数由 −0.518 变为 +0.518，复相关系数由 0.236 变为 0.605；和频虚部本来就是对的。下游时域链路**不得**对差频 QTF 再做一次共轭；本次改动之前产生的任何 `.QTF` 导出、相位图或时间序列都需要重新生成。

### 运行期配置：`nemoh.conf`

一个 `nemoh.conf` 控制整条链（`preProc`、`solver`、`postProc`、`QTFpreProc`、`QTFsolver`、`QTFpostProc`）——不再有按可执行文件分开的选项文件。查找顺序如下，第一个存在的生效：

| # | 位置 | 用途 |
|---|---|---|
| 1 | `$NEMOH_CONF` | 脚本 / CI 显式指定 |
| 2 | `<算例目录>/nemoh.conf` | 单个算例的覆盖（`Nemoh.cal` 所在文件夹） |
| 3 | `<exe 目录>/nemoh.conf` | 一份控制文件管整个安装 |

所以放在可执行文件旁边的那份对所有算例生效，而算例目录里的那份会压掉它。启动横幅会打印实际取用的文件，例如 `[conf]  source: nemoh.conf  (build\output\nemoh.conf)`。

取值优先级，后者覆盖前者：内置默认 < `input_solver.txt` < 环境变量（`NEMOH_*`、`OMP_NUM_THREADS`）< `nemoh.conf`。各层都是可选的，因此只有 `input_solver.txt` 的老算例行为完全不变。

```ini
! nemoh.conf - 注释以 ! 或 # 开头
threads         = 8          ! OpenMP 线程数；0 或缺省 = 沿用 OMP_NUM_THREADS
gq_order        = 2          ! 高斯阶数 N，1..4（每面元 N*N 个点）
eps_zmin        = 0.001      ! zmin = eps_zmin * 物体直径
green_max_kr    = 99.7       ! 第二类 Green 函数的制表 kR 上限
solver          = lu         ! lu | gauss | invert（legacy）
matrix          = auto       ! auto | shared | private
matrix_limit_mb = 512        ! auto 在超过此 MB 时选 "shared"
progress        = plain      ! plain | bar | off
log             = console    ! console | file（追加到 logfile.txt）
```

#### `nemoh.conf` 之外的三个开关

有三个控制项故意不放进该文件：

| 开关 | 位置 | 取值 |
|---|---|---|
| `phase refer` | `Nemoh.cal`，后处理块中"输出频率类型"那一行的下一行（可选） | `0` = 原点（历史 NEMOH 行为），`1` = 各体 COG。缺省即 `0`，所以这一行出现之前写的文件照旧读取。要与 AQWA 比较相位（AQWA 以 COG 为零点）时用 `1` |
| `Near-field` | `Nemoh.cal`，后处理块 | `0` 关闭，`1` 只做近场压力积分，`2` 另写 `results/Drift_Force_unified.tec`（水平 Fx/Fy/Mz 取远场 Kochin 法，垂向 Fz/Mx/My 取近场积分，全部绕 COG） |
| `NEMOH_GREEN_LIB` | 环境变量 | 不设或 `none` = 原生 Nemoh 内核（默认，与 1.75 逐字节相同）；`A` = Rankine / APD 表 / 渐近式取自 libDelhommeau；`B` = 四部分全取；也可给 `rankine,apd,asym,wave` 的任意逗号组合 |

内核开关是运行期选择而非编译选项，所以同一个二进制能在同一算例上做 A/B 对比——启动横幅会打印每个部分取自哪个实现。`A` 是唯一验证过可投产的组合；`B` 仅供诊断，二阶 QTF 精度会掉一到三个数量级。

### `Nemoh.cal`：两种布局

两种布局都接受，`preProc`/`solver`/`postProc`/QTF 逐行自动判断用的是哪一种。既有模型不改一行照常运行。

**网格可以包含水面以上的部分。** 带干舷或甲板的网格直接用即可：`preProc` 读入后按 z = 0 裁剪，删掉水面以上的面板、把跨水线的面板切成 z ≤ 0 的四边形或三角形，再计算面积、形心、法向与静水力。写出的 `mesh/L10.dat`、`mesh/L12.dat` 只含 z ≤ 0 的表面，solver、QTF、postProc 都用这份网格；输入网格文件本身不被修改。网格已全在 z ≤ 0 时跳过裁剪（输出与旧版逐字节相同）；若所有面板都在水面以上，`preProc` 报错退出。

**去除不规则频率用的 z = 0 平面网格（lid）照常可用。** 全部顶点都在 z = 0 的面板原样保留，节点钉在 z = 0：下游以 `XM(3) < 0` 或面板最小 z < 0 判湿表面（面元条件、体积分、近场积分），lid 面板必须保持精确的 z = 0，否则会被误当成湿表面参与积分；保持为 0 时 lid 照旧不参与辐射/绕射积分。若船体网格没有 z = 0 节点环、跨水线切出的交点正好落在 lid 边界节点上，程序复用该节点而不是新建重合节点，裁剪后的湿表面与 lid 在交界处共节点、拓扑闭合，效果与显式共形的 lid 网格相同。控制台摘要会单独列出保留的 z = 0 面板数。

#### 简化布局（推荐）

```
--- Environment ---------------------------------------------------------------
1025.0          ! 流体密度 kg/m^3
9.81            ! 重力加速度 m/s^2
80.0            ! 水深 m
--- Description of floating bodies --------------------------------------------
1               ! 物体数
--- Body 1 ---
MPV.dat         ! 网格文件名
39.600 0.000 2.000   ! COG，X, Y, Z
1 1 1 1 1 1     ! 运动 DOF，0 表示不计算
1 1 1 1 1 1     ! 力 DOF，0 表示不计算
0               ! 附加信息行数
--- Hydrostatic ---
1               ! 静水力，0 = 跳过恢复力/惯性阶段
--- Load cases to be solved ---
1 30 0.3 2.0    ! 频率类型 1,2,3=[rad/s,Hz,s]，频率/周期数，最小，最大
5 0 180         ! 浪向数，最小，最大（度）
--- Post processing ---
0               ! 输出频率类型，0,1,2,3=[同工况,rad/s,Hz,s]
1               ! RAO，0,1=[不计算,计算]
1               ! 远场
1               ! 近场
0 0 0 0         ! 自由面升高：Nx Ny Lx Ly
0 0 0           ! IRF 计算（0 = 不计算），时间步长与时长
0               ! 显示压力
--- QTF ---
0               ! QTF 开关
```

相对经典布局的差异：

* **没有 `XEFF YEFF` 行。** 波浪测点默认 `(0,0)`。若水深那一行紧跟的两个数是数字，仍按 `XEFF YEFF` 读取，所以经典文件保留原值。
* **没有点/面数行。** 点数与面数从 `.dat` 文件本身统计（`preProcessor/Mesh.f90` 的 `COUNT_MESH_FILE`），因为文件才是唯一事实来源。仍带这一行的老文件也接受：声明的数字会与文件核对，不一致时打印警告，但一律以文件为准。
* **`COG, X, Y, Z` 行。** 物体的参考点：roll/pitch/yaw 自由度的转动中心，也是静水力质量矩阵的重心。它取代 `Mesh.cal`——后者**已不再被链上任何程序读取**。
* **`Motion DOF` / `Force DOF` 掩码。** 用 0/1 标志取代六行 7 个数字。第 k 位是第 k 个标准自由度（surge、sway、heave、roll、pitch、yaw），写 `0` 即关闭该自由度。转动绕 COG 行取。**不需要"自由度数"行**：自由度数就是掩码的位数（1..6），生效的是其中的 `1`。两个掩码长度必须相同。掩码前若有 legacy 的 `6   ! Number of degrees of freedom` 行仍然接受（跳过并与掩码核对），老文件照旧可用。**经典**布局中那两行"自由度数"仍然是必需的——它们说明后面还有几行 7 个数字的 DOF/力行。
* **`--- Hydrostatic ---` 块。** 位于物体与工况之间的一个 0/1 开关。`1`（块缺失时的默认）跑 `preProc` 的恢复力/惯性阶段；`0` 跳过，`mesh/Kh.dat`、`mesh/Inertia*.dat`、`mesh/Hydrostatics.dat` 保持原样，供静水力另有来源的模型使用。`RAO = 1` 与 `Hydrostatic = 0` 同时出现时 `preProc` 会警告，因为 `postProc` 需要 `Kh.dat`。
* **后处理顺序**为 `频率类型 → RAO → 远场 → 近场 → 自由面 → IRF → 压力`。远/近场是普通 0/1 开关；远场方向网格默认 73 个方向覆盖 0..360 度。`频率类型 = 0` 表示"与工况同一单位"。

#### 经典布局（仍支持）

每个物体用同样的 7 数字行格式声明两张表：

```
ICase   Dx Dy Dz   Ax Ay Az     ! comment
```

| ICase | 含义 | (Dx,Dy,Dz) | (Ax,Ay,Az) |
|---|---|---|---|
| 1 | 平动 | 运动/力的方向 | 不用（写 `0 0 0`） |
| 2 | 转动 | 转动轴 | 轴上一点 |

第一张表（`NRadiation` 行）是*辐射模态*：附加质量与阻尼矩阵的行/列，以及绕射问题的右端项。第二张表（"Number of resulting generalised forces" 之后的 `NIntegration` 行）是*输出通道*：压力力的哪个投影写入 `results/Forces.dat`、`FKForce.dat` 与 `DiffractionForce.dat`。两张表长度与顺序可以不同。

因为有 ICase，转动行里的点 `(Ax,Ay,Az)` 就是 `preProc` 取作物体参考点（COG）的位置，用于静水力恢复项。roll/pitch/yaw 行与力块中对应的力矩行必须写同一个点，否则力矩与运动参考的不是同一点。

**七个数全部必填**，即使该点用不到：这些行按文本读取并校验，因为 Fortran 的表控输入否则会顺延到下一条记录，把整块数据静默地挪三位。

经典布局的后处理块顺序为 `IRF → 压力 → 远场 → [近场] → 自由面 → RAO → 频率类型`；可选的近场开关靠取值个数与自由面行区分（1 个 vs 4 个）。

#### 布局如何判定

| 位置 | 经典 | 简化 |
|---|---|---|
| 水深之后 | 2 个数（`XEFF YEFF`） | 其他任何内容（一行表头） |
| 网格文件之后 | 2 个整数，再一个数（自由度数） | （可选的 2 个整数，然后）3 个数（COG） |
| 第一条后处理行 | 3 个数（IRF） | 1 个数（输出频率类型） |

`--- Hydrostatic ---` 块在两种布局里都是可选的：最后一个物体之后的若那一行不是含 `HYDROSTATIC` 的表头，就按 `--- Load cases` 表头处理，开关取默认 `1`，即这个块出现之前写的每个文件行为都完全不变。

判定不一致时报错并指出出错的行，绝不猜测。

### 输出：`results/Summary.dat`

静水力阶段运行（`Hydrostatic = 1`）时，`preProc` 会写一份人读的报告到 `results/Summary.dat`，同时在屏幕上回显同样内容：

```
1.Model Summary
  DB name  is              : FPU
  Model name is            : FPU
  Symm of model is         : 2 1          <- ISYM，物体数
  Total model node number is : 2826
  Total model panel number is: 2765

2.Hydrostatic Summary
 2.1 Basic Floating        XB/YB/ZB（浮心），XG/YG/ZG（参考点），
                           GMX/GMY = KH(rr)/(rho*g*displacement)
 2.2 Hull inertia          排水量、水线面面积、IX/IY/IZ（kg.m2）
 2.3 Still water stiffness KH 的 heave / roll / pitch 行
4.Inertia data             只有算 RAO 时才有（RAO = 1 或跑 QTF）：
                           质量矩阵，以及附加阻尼与附加刚度矩阵
                           ——后两者只在非全零时出现（"if any"）
```

多体模型中第 2 节按体重复（`-- Body n --`），第 4 节始终是全局 `Nradtot × Nradtot` 矩阵组，与 `Mechanics/Inertia.dat`、`Mechanics/Badd.dat`、`Mechanics/Km.dat` 一致。

`Hydrostatic = 0` 时不写该文件，已有的也保持原样——与其他静水力输出一致。

### 二阶 QTF：`Contrib` 选什么

`Nemoh.cal` 的 QTF 块决定保留多少二阶项：

| `Contrib` | 项 | 说明 |
|---|---|---|
| 1 | DUOK | 只保留二阶（一阶 × 一阶）项 |
| 2 | DUOK + PINKSTER | 加上二阶势的解析替代项（AQWA 手册 5.6 节），**仅差频** |
| 3 | DUOK + HASBO | 加上物体上的二阶势 |
| 4 | DUOK + HASBO + HASFS + ASYMP | 全量 QTF；**需要自由面网格** |

引入 Pinkster 项时编号做过一次重排（旧布局是 1 = DUOK、2 = DUOK + HASBO、3 = 全量）。按旧编号写的文件必须改：2 → 3、3 → 4。`Contrib = 3` 却带了自由面网格名时 `preProc` 会警告，因为那是旧"全量"算例的特征；`Contrib = 4` 却没有自由面网格则直接报错停止。

#### `Contrib = 4` 的自由面网格

自由面网格是 QTF 块网格行上单独指定的文件。格式与物体网格同为静态 Nemoh 格式，但有硬性几何约束：原点居中、外边界是半径 `Rext` 的圆弧、内外环闭合、没有面元跨过物体水线。

本仓库不带生成器——程序只读取这种网格，生成属于用户侧前处理。任何满足上述四个几何条件、并写出 `ISym / Npoints / Npanels / NbdyLines` 头的网格器都能被读取，极坐标或分块的结构化网格即可。本分支早前版本带过一个针对具体算例的生成器，需要时可以从版本历史中取回。

#### 漂移力的事后合并

`Near-field = 2` 时求解器自己写出 `results/Drift_Force_unified.tec`：水平分量（Fx、Fy、Mz）取自 `results/Farfield_Force.tec`，垂向分量（Fz、Mx、My）取自 `results/Nearfield_Force.tec`，力矩绕 COG。两份来源都是按浪向分块的普通 Tecplot 表，所以想要别的口径——例如水平取近场、力矩绕原点——事后重新组合这些列即可，不必重跑求解。

### 运行示例算例

`TestCases/testMPV` 是一个完整、可直接运行的算例：1201 节点 / 1132 面元的船体，43 个周期（3.5–30 s），9 个浪向（−180 到 180 度），含静水力恢复力、以 COG 为零点的 RAO、并入 `results/Drift_Force_unified.tec` 的远场与近场漂移力，以及 `Contrib = 2`（DUOK + Pinkster）的二阶 QTF。

在算例目录内运行两个可执行文件：

```shell
cd TestCases/testMPV
/path/to/NemohAll.exe          # 前处理、求解、后处理
/path/to/QTFall.exe            # 二阶 QTF；读上一步的 results/
```

`NemohAll` 在一个进程里跑完三个阶段并写出 `results/`；加 `--upto=pre` 或 `--upto=solver` 可在某个阶段后停下。QTF 一步需要一阶结果，所以第二步才跑。两者都是 OpenMP 并行，用 `nemoh.conf` 的 `threads` 或环境变量 `OMP_NUM_THREADS` 控制核数。桌面机上大约几分钟，单线程会明显更久。

`nemoh.conf` 请放在可执行文件旁边，不要放进算例目录：放在 `TestCases/testMPV` 里会压掉安装级那份（见上面的查找顺序）。

这些输出不与存档的参考数据比对，所以本算例是演示、也是自建模型的模板，而非通过/失败式测试。[`CHANGELOG.md`](CHANGELOG.md) 里引用的逐字节回归是用外部脚本跑出来的。

### 许可

本程序按 **GNU General Public License, version 3 or later** 分发，全文见 [`LICENSE.txt`](LICENSE.txt)。它是 NEMOH 的修改版本，修改声明与日期见本文开头与 [`CHANGELOG.md`](CHANGELOG.md)；每个被修改的源文件头部另有 `Modified by` 与 `Changes in this file` 逐条说明。

第三方组件与其许可：[`THIRD_PARTY_NOTICES.txt`](THIRD_PARTY_NOTICES.txt) 列了全部条目、在本程序中的使用范围与对应的许可义务。其中 `libDelhommeau`（Apache-2.0）的许可副本在 [`external/libDelhommeau/LICENSE`](external/libDelhommeau/LICENSE)；预编译包另在 `licenses/` 下携带 Apache-2.0、OpenBLAS 的 BSD-3-Clause 与 GCC Runtime Library Exception 三份文本，供只下载二进制的用户一并取得。

对外分发二进制时，按 GPLv3 第 6 条须同时提供 Corresponding Source，即本仓库（含全部修改）的源码与构建脚本。

### 问题反馈与贡献

请在本仓库的 [issue 区](https://github.com/dgoffshore2000/Nemoh_OMP/issues) 报告问题、提出对代码或文档的改进建议，以及提问。

欢迎外部贡献。改动涉及数值内核的，请先开 issue 讨论——求解器与 QTF 链的验收标准是与上一版逐字节一致的回归，这一点事先谈清楚比较容易。

<a name="english"></a>

---

## English

### Overview

Nemoh_OMP is an unofficial fork of [NEMOH](https://gitlab.com/lheea/Nemoh). NEMOH is a frequency-domain boundary-element (BEM) hydrodynamic solver: it computes first-order wave loads (added mass, radiation damping, diffraction force) and second-order QTFs of floating bodies. On top of the original this fork adds OpenMP parallelisation, solver and memory optimisations, a simplified input format, waterline preprocessing of the mesh (the part above the waterline does not take part in the calculation), near-field and far-field second-order drift forces, a single-process QTF chain, and a switchable Green-function kernel. The changes add features and performance only — **results for an existing input are unchanged**, and every release is accepted against a byte-identical regression line (see [`CHANGELOG.md`](CHANGELOG.md)).

> ### Unofficial fork notice
>
> This repository is maintained independently by a third party. It is **not affiliated with, endorsed by, or supported by** [École Centrale de Nantes](http://www.ec-nantes.fr), the LHEEA laboratory, the FLOATECH project, or the original NEMOH authors. "NEMOH" is the name of the upstream project and is used here only to state where this code comes from.
>
> Please report problems in this repository's issue tracker, not to the upstream authors.

> ### Modification notice under GNU GPL v3, section 5(a)
>
> This work has been modified by a third party. The upstream baseline is the NEMOH v3 series (<https://gitlab.com/lheea/Nemoh>). Modifications have been made continuously since November 2026 and comprise: OpenMP parallelisation of the BEM chain (including the three QTF stages), replacement of the linear solver (Gauss-Jordan full inverse replaced by LU factorisation with multiple right-hand sides), a single `nemoh.conf` for configuration and logging, a simplified `Nemoh.cal` input format, second-order mean drift forces (near-field Pinkster pressure integration plus far-field Kochin momentum method), a single-process QTF chain, the AQWA/WAMIT sign convention for the imaginary part of the difference-frequency QTF, waterline clipping of the mesh (`preProcessor/Mesh.f90`), robustness hardening (bad input fails loudly instead of silently producing wrong values, NaN self-check on whole matrices, topological mesh checks), and an optional `libDelhommeau` Green-function kernel (Apache-2.0, see [`THIRD_PARTY_NOTICES.txt`](THIRD_PARTY_NOTICES.txt)).
>
> Dates and scope of each change are recorded item by item in [`CHANGELOG.md`](CHANGELOG.md); every modified source file also carries a `Modified by` and `Changes in this file` block in its header.

### Upstream project and credits

NEMOH has been developed at Centrale Nantes for over 30 years and is one of the earliest open-source BEM hydrodynamic codes. It is typically used to assess the motion response and performance of floating structures, including floating wind foundations and wave energy converters.

Copyright © 2022 Ecole Centrale de Nantes

This product has been developed at [Ecole Centrale de Nantes](http://www.ec-nantes.fr) by
G. Delhommeau, A. Babarit, J. Singh, P. Guével, J.C. Daubisse, R. Kurnia.

Upstream code and documentation: <https://gitlab.com/lheea/Nemoh>

Suggested citation: Kurnia, R., Ducrozet, G. (2023). *NEMOH: Open-source boundary element solver for computation of first- and second-order hydrodynamic loads in the frequency domain.* Computer Physics Communications, 292, 108885.

### What differs from upstream

The table below is the itemised list of changes, with the evidence for each. **Every row corresponds to a change you can find in the source**: the files named in it carry a `Changes in this file` block in their header (see the modification notice above).

| Area | What changed | Main files | Measured / accepted |
|---|---|---|---|
| Parallelism | The BEM chain is parallelised with OpenMP at problem level, and so are the three QTF stages; per-panel scratch arrays are thread-private and allocated once per thread instead of N² times; the source panels taken out are cached and reused | `Solver/Core/GREEN_2.f90`, `Solver/NEMOH.f90`, `QTF/Solver/MQSolver.f90`, `QTF/PreProcessor/MQpreprocessor.f90` | 16 threads vs 1 thread: last-digit difference ~1e-6 (floating-point summation order); the thread count does not change the algorithm |
| Solver | Gauss-Jordan full inverse replaced by LU factorisation with multiple right-hand sides (`solver = lu`, default); `gauss` and the legacy `invert` are kept; the influence matrix can be shared or private (`matrix = auto`) | `Solver/Core/M_SOLVER.f90`, `Solver/Core/SOLVE_BEM_DIRECT.f90`, `Common/MConfig.f90` | About 25× faster inversion on large meshes; `invert` exists only to reproduce pre-2026 results |
| Configuration | One `nemoh.conf` drives the whole chain (pre / solver / post / QTF), looked up as `$NEMOH_CONF` → case directory → exe directory; precedence built-in < `input_solver.txt` < environment < `nemoh.conf` | `Common/MConfig.f90` | The start-up banner prints the file actually used and the thread count |
| Logging | One console layout throughout: banner, numbered sections, aligned `key = value`, pip-style progress bar; warnings are counted and written to disk | `Common/MReport.f90`, `Common/MLog.f90`, `Common/Logfile.f90` | Pure ASCII (GBK console), `progress = plain\|bar\|off` |
| Input | `Nemoh.cal` accepts a simplified layout: point/panel counts counted from the mesh, DOF masks, hydrostatic switch; the classic layout still works | `Common/MNemohCal.f90`, `preProcessor/Main.f90`, `preProcessor/BodyConditions.f90` | Upstream cases run without editing a line (only `testMPV` is kept in this repository) |
| Waterline mesh | `preProc` clips the mesh at z = 0 as soon as it is read: panels above the waterline are removed, panels crossing it are cut into quads or triangles at z ≤ 0; planar panels at z = 0 (a lid for irregular-frequency removal) are kept as they are with their nodes pinned to z = 0 (downstream tests `XM(3) < 0` or a panel's minimum z < 0 for wetted; a lid panel must stay exactly at z = 0), and a waterline intersection coinciding with an existing z = 0 node reuses that node, so hull and lid share nodes; only the surface at z ≤ 0 is written to `mesh/L10.dat` and `mesh/L12.dat`, which every later stage uses; the input mesh file is not changed, and a mesh already below the waterline is untouched | `preProcessor/Mesh.f90` (`CLIP_WATERLINE`, `COMPUTE_MESH_GEOMETRY`, `REPORT_WATERLINE_CLIP`), `preProcessor/Main.f90` | With no node above z = 0: 698 result files byte-identical to the previous release; a full box clipped matches the explicit wetted-surface mesh byte for byte (62 → 36 panels, displacement 4.0 m³); sheared box and ISYM=1 half body agree as well; a box with a z = 0 lid (with or without a z = 0 node ring on the hull, 78 / 68 panels both → 42) matches the explicit conforming lid mesh byte for byte over the full chain |
| Second-order drift | Near-field Pinkster pressure integration (per body) and far-field Kochin momentum method; `n_z = 0` makes the horizontal components strictly far-field; `Near-field = 2` also writes the combined `Drift_Force_unified.tec` | `postProcessor/MPP_NearField.f90`, `MPP_FarField.f90`, `MPP_DriftCombine.f90`, `QTF/Solver/MQSolverPreparation.f90` | Far-field Fx/Fy vs AQWA: correlation 1.000, MAE 0.14 / 0.10 (normalised by the joint peak); combined output vs offline recomputation: point-by-point max\|Δ\| = 0 |
| QTF | `QTFall` runs preProc → solver → postProc in one process; the difference-frequency imaginary part follows the AQWA/WAMIT convention; a Pinkster analytic term was added, with `Contrib` 1/2/3/4 selecting DUOK / +Pinkster (difference frequency only) / +HASBO / full (the last needs a free-surface mesh); the sum-frequency half branch is zeroed where it exceeds the first-order table limit | `QTF/All/Main.f90`, `QTF/Solver/MQSolverPinkster.f90`, `MQSolverAsymp.f90`, `QTF/PreProcessor/MInfluenceMatrix.f90` | 689 output files byte-identical to 1.75 (including the five QTF tables) |
| Phase reference | `phase refer 0\|1` selects the origin or the COG, `φ_cog = φ_org + k[(x_G − X_eff)cosβ + (y_G − Y_eff)sinβ]`, applied only at the moment the file is written | `Common/MNemohCal.f90`, `postProcessor/MPP_Compute_RAOs.f90`, `postProcessor/Main.f90` | With the default `0` the output is byte-identical to the previous release |
| Single process | `NemohAll` runs all three stages in one go; `--upto=pre\|solver\|post` stops after a stage; `--- Hydrostatic ---` computes the hydrostatics only | `SolverAll/NemohMain.f90`, `Solver/EntrySolver.f90`, `preProcessor/EntryPre.f90`, `postProcessor/EntryPost.f90` | Identical to the original three separate executables |
| Robustness | Bad input fails loudly instead of silently producing wrong values; NaN self-check on whole result matrices; topological mesh checks; `X0(0)` left uninitialised when `Y = 0` (upstream defect) is now explicitly zero | `Common/Elementary_functions.f90`, `preProcessor/Mesh.f90`, `Common/Mesh.f90`, `Common/Identification.f90` | With `X0(0)` fixed, ASYMP and the total QTF no longer turn NaN on the `w1 = w2` diagonal |
| Kernel | Optional `libDelhommeau` (Apache-2.0) Green function: route A takes the Rankine part, the APD tables and the asymptotic form from the library, route B also takes the wave part; run-time switch `NEMOH_GREEN_LIB`, native by default | `Solver/Core/M_GREEN_LIB.f90`, `GREEN_1.f90`, `GREEN_2.f90`, `INITIALIZE_GREEN.f90` | Byte-identical to 1.75 under the default; route A: maximum total-QTF deviation 2.05E-05 |
| Acceptance | The regression line is byte comparison of `results/`, `mesh/`, `Motion/`, `Mechanics/` and `QTFPreprocOut/` for the same case at the same thread count | `TestCases/testMPV` | MPV (43 periods × 9 headings plus five QTF tables): 689 files identical |

### No binary files in this repository

There are no exe / dll files in the source repository; please build them yourself. GPLv3 permits distributing binaries, but requires the Corresponding Source to be offered at the same time — this repository hosts the source, so that obligation is met by construction.

The repository's `.gitignore` excludes `*.exe` and `*.dll`; binaries never enter the version history. A pre-built Windows package is attached as a zip on the [**Releases**](https://github.com/dgoffshore2000/Nemoh_OMP/releases) page: the two exe files, six DLLs (MinGW-w64 runtime plus OpenBLAS) and a `nemoh.conf`, ready to run with no Fortran toolchain.

Windows note: the default build chain is MinGW-w64 + gfortran, and the executables depend on runtime DLLs such as `libgomp-1.dll`. Copying an `exe` alone to another machine will fail to start; copy the runtime libraries with it, or link with `-static` yourself.

### Compilation

Compile all Nemoh executables using CMake (from the root of the repository):

```shell
cmake -S. -Bbuild
cmake --build build
```

The resulting executables are in the `bin` directory.

To compile only one of the executables, use the `--target` option of CMake. The main targets are:

- `NemohAll` — the whole first-order chain (preProc → solver → postProc) in one process
- `QTFall` — the whole QTF chain (QTFpreProc → QTFsolver → QTFpostProc) in one process

The stand-alone stage executables (`preProc`, `solver`, `postProc`, `QTFpreProc`, `QTFsolver`, `QTFpostProc`) are only built when `-DNEMOH_STAGE_EXES=ON` is given. They are the two chains split into their stages.

Relevant CMake options:

| Option | Default | Meaning |
|---|---|---|
| `NEMOH_OPENMP` | `ON` | OpenMP parallelisation of the frequency loop |
| `NEMOH_STAGE_EXES` | `OFF` | Also build the stand-alone stage executables |
| `NEMOH_DOUBLE_PRECISION` | `OFF` | Force default `REAL`/`COMPLEX` to double precision |
| `EXECUTABLES_OUTPUT_DIR` | `bin` | Where the executables are written |

The choice of the compiler is left to CMake, but can be overridden by setting the `CMAKE_Fortran_COMPILER` at the configuration step, e.g.:

```shell
cmake -S. -Bbuild -DCMAKE_Fortran_COMPILER=gfortran
```

Upstream reports testing with GNU `gfortran` and Intel `ifort`. This fork is built and validated with MinGW-w64 `gfortran` on Windows only (GCC 16.2, `-O3`, OpenMP); the `ifort` branch of the CMake files (`-Qopenmp`) is inherited and has not been exercised here.

### QTF output sign convention (AQWA / WAMIT)

`QTFsolver` writes the **difference-frequency** QTF with the AQWA/WAMIT imaginary-part convention: `Im(QTF)` in every `QTFM_*` component file and in `OUT_QTFM_N.dat` is conjugated relative to the original Nemoh output. The **sum-frequency** QTF (`QTFP_*`, `OUT_QTFP_N.dat`) keeps its original sign; real parts and the wave-heading mapping are untouched.

The rule lives in one place, `QTF/Solver/MQSolverOutputFiles.f90`, as `DIFF_QTF_IM_SIGN = -1.0` and `SUM_QTF_IM_SIGN = +1.0`. Set `DIFF_QTF_IM_SIGN` back to `+1.0` and rebuild to restore the historical convention. AQWA `ANALYSIS.QTF` comparison on the FPU 73x73x9 grid: the slow-drift difference-frequency Im correlation changes from -0.518 to +0.518 and the complex correlation from 0.236 to 0.605, while sum-frequency Im is already correct. Downstream time-domain chains must **not** conjugate the difference-frequency QTF a second time; any `.QTF` export, phase plot or time series produced before this change needs to be regenerated.

### Run-time configuration: `nemoh.conf`

One `nemoh.conf` controls the whole chain (`preProc`, `solver`, `postProc`, `QTFpreProc`, `QTFsolver`, `QTFpostProc`) — there is no per-executable option file any more. It is looked up in this order, first hit wins:

| # | Location | Use |
|---|---|---|
| 1 | `$NEMOH_CONF` | explicit path for scripts / CI |
| 2 | `<case dir>/nemoh.conf` | per-case override (the folder holding `Nemoh.cal`) |
| 3 | `<exe dir>/nemoh.conf` | one control file for the whole installation |

A file beside the executables therefore applies to every case, and a case-local one wins over it. The start-up banner prints the resolved file, e.g. `[conf]  source: nemoh.conf  (build\output\nemoh.conf)`.

Value precedence, later wins: built-in defaults < `input_solver.txt` < environment (`NEMOH_*`, `OMP_NUM_THREADS`) < `nemoh.conf`. All layers are optional, so an existing case with only `input_solver.txt` behaves exactly as before.

```ini
! nemoh.conf - comments start with ! or #
threads         = 8          ! OpenMP threads; 0/absent = keep OMP_NUM_THREADS
gq_order        = 2          ! Gauss order N, 1..4  (N*N points per panel)
eps_zmin        = 0.001      ! zmin = eps_zmin * body diameter
green_max_kr    = 99.7       ! tabulated kR limit of the 2nd Green function part
solver          = lu         ! lu | gauss | invert (legacy)
matrix          = auto       ! auto | shared | private
matrix_limit_mb = 512        ! auto picks "shared" above this many MB
progress        = plain      ! plain | bar | off
log             = console    ! console | file (append to logfile.txt)
```

#### Options outside `nemoh.conf`

Three controls are deliberately not in that file:

| Switch | Where | Values |
|---|---|---|
| `phase refer` | `Nemoh.cal`, optional line directly below the "output frequency type" line of the post-processing block | `0` = origin (historical NEMOH), `1` = COG of each body. Omitted means `0`, so files written before this line existed still load unchanged. Use `1` to compare phases with AQWA, which references to the COG |
| `Near-field` | `Nemoh.cal`, post-processing block | `0` off, `1` near-field pressure integration only, `2` also write `results/Drift_Force_unified.tec` (horizontal Fx/Fy/Mz from the far-field Kochin method, vertical Fz/Mx/My from the near-field integration, all referred to the COG) |
| `NEMOH_GREEN_LIB` | environment variable | unset or `none` = native Nemoh kernel (default, reproduces 1.75 byte for byte); `A` = Rankine / APD table / asymptotic part from libDelhommeau; `B` = all four parts; any comma-separated subset of `rankine,apd,asym,wave` |

The kernel switch is a runtime choice, not a build option, so a single binary can A/B the two implementations on the same case — the start-up banner prints which source each part came from. `A` is the only combination validated for production use; `B` is diagnostic and loses one to three orders of magnitude on the second-order QTF.

### `Nemoh.cal`: the two layouts

Two layouts are accepted, and `preProc`/`solver`/`postProc`/QTF auto-detect which one a file uses, line by line. Existing models keep working unchanged.

**The mesh may include parts above the waterline.** A mesh with freeboard or a deck can be used as it is: after reading it, `preProc` clips it at z = 0, removing the panels above the waterline and cutting the panels that cross it into quads or triangles at z ≤ 0, then computes areas, centroids, normals and the hydrostatics. The written `mesh/L10.dat` and `mesh/L12.dat` hold only the surface at z ≤ 0, and solver, QTF and postProc all use that mesh; the input mesh file itself is not modified. A mesh already at or below z = 0 skips the clip (byte-identical output to the previous release); if every panel is above the waterline, `preProc` stops with an error.

**A planar z = 0 lid for irregular-frequency removal keeps working.** Panels whose four vertices are all at z = 0 are kept unchanged with their nodes pinned to z = 0: downstream tests `XM(3) < 0` or a panel's minimum z < 0 for wetted panels (body conditions, volume integrals, near-field integration), so a lid panel must stay at exactly z = 0 or it would be taken for a wetted panel; kept at 0, it stays out of the radiation/diffraction integrals exactly as before. When the hull has no node ring at z = 0 and a cut crossing lands on a lid boundary node, that node is reused instead of adding a coincident duplicate, so the clipped wetted surface meets the lid on shared nodes with closed topology — the same as an explicitly conforming lid mesh. The console summary lists the number of z = 0 panels kept.

#### Simplified layout (recommended)

```
--- Environment ---------------------------------------------------------------
1025.0          ! Fluid density kg/m^3
9.81            ! Gravity m/s^2
80.0            ! Water depth m
--- Description of floating bodies --------------------------------------------
1               ! Number of bodies
--- Body 1 ---
MPV.dat         ! Name of mesh file
39.600 0.000 2.000   ! COG, X, Y, Z
1 1 1 1 1 1     ! Motion DOF, 0 no calculation
1 1 1 1 1 1     ! Force DOF, 0 no calculation
0               ! Number of lines of additional information
--- Hydrostatic ---
1               ! Hydrostatic, 0 = skip the restoring / inertia stage
--- Load cases to be solved ---
1 30 0.3 2.0    ! Freq type 1,2,3=[rad/s,Hz,s], Number of wave frequencies/periods, Min, and Max
5 0 180         ! Number of wave directions, Min and Max (degrees)
--- Post processing ---
0               ! output freq type, 0,1,2,3=[the same with loadcases,rad/s,Hz,s]
1               ! Response Amplitude Operator (RAO), 0,1=[no calculation, calculated]
1               ! Far-field
1               ! Near-field
0 0 0 0         ! Free surface elevation: Nx Ny Lx Ly
0 0 0           ! IRF calculation (0 for no calculation), time step and duration
0               ! Show pressure
--- QTF ---
0               ! QTF flag
```

Differences from the classic layout:

* **No `XEFF YEFF` line.** The wave measurement point defaults to `(0,0)`. If the
  line right after the water depth holds two numbers it is still read as `XEFF
  YEFF`, so classic files keep their value.
* **No point/panel count line.** They are counted from the `.dat` file itself
  (`COUNT_MESH_FILE` in `preProcessor/Mesh.f90`), because the file is the only
  source of truth. An old file that still carries the line is accepted: the
  declared numbers are compared with the file and a warning is printed on a
  mismatch, but the file always wins.
* **`COG, X, Y, Z` line.** The body's reference point: rotation centre of the
  roll/pitch/yaw DOFs, and centre of gravity of the hydrostatic mass matrix. It
  replaces `Mesh.cal`, which is **no longer read by any program** of the chain.
* **`Motion DOF` / `Force DOF` masks.** 0/1 flags instead of six 7-number
  lines. Position `k` is the k-th standard DOF (surge, sway, heave, roll, pitch,
  yaw); a `0` switches that DOF off. Rotations are taken about the COG line.
  **No `Number of degrees of freedom` line is needed**: the number of DOFs is
  the number of entries on the mask (1..6), and the active DOFs are the `1`s.
  Both masks must have the same length. A legacy line
  `6   ! Number of degrees of freedom` in front of the masks is still accepted
  (skipped and checked against the masks), so older files work unchanged.
  In the **classic** layout the two "number of degrees of freedom" lines are
  still required - they say how many 7-number DOF/force lines follow.
* **`--- Hydrostatic ---` block.** One 0/1 switch between the bodies and the load
  cases. `1` (the default when the block is absent) runs the restoring / inertia
  stage of `preProc`; `0` skips it and leaves `mesh/Kh.dat`,
  `mesh/Inertia*.dat` and `mesh/Hydrostatics.dat` untouched, for models whose
  hydrostatics come from elsewhere. `preProc` warns when `RAO = 1` is combined
  with `Hydrostatic = 0`, because `postProc` needs `Kh.dat`.
* **Post-processing order** is `freq type → RAO → far field → near field → free
  surface → IRF → pressure`. Far/near field are plain 0/1 switches; the far-field
  direction grid is the default 73 directions over 0..360 deg. `freq type = 0`
  means "same unit as the load cases".

#### Classic layout (still supported)

Each body declares two lists with the same 7-number line format

```
ICase   Dx Dy Dz   Ax Ay Az     ! comment
```

| ICase | meaning | (Dx,Dy,Dz) | (Ax,Ay,Az) |
|---|---|---|---|
| 1 | translation | direction of the motion / force | unused (write `0 0 0`) |
| 2 | rotation | axis of rotation | a point on that axis |

The first list (`NRadiation` lines) are the *radiation modes*: the rows/columns of the
added-mass and damping matrices, and the right-hand sides of the diffraction problem.
The second list (`NIntegration` lines, after "Number of resulting generalised forces")
are the *output channels*: which projection of the pressure force is written to
`results/Forces.dat`, `FKForce.dat` and `DiffractionForce.dat`. Both lists may differ in
length and order.

Because of ICase, the point `(Ax,Ay,Az)` of a rotational line is what `preProc` takes as
the body's reference point (COG) for the hydrostatic restoring terms. Keep it identical on
the roll/pitch/yaw lines and on the corresponding moment lines of the force block,
otherwise the moment is referred to a different point than the motion.

All **seven** values are mandatory even when the point is unused: the lines are read as
text and validated, because Fortran list-directed input would otherwise continue on the
next record and silently shift the whole block by three numbers.

The classic post-processing block is `IRF → pressure → far field → [near field] →
free surface → RAO → freq type`; the optional near-field switch is told apart from
the free-surface line by its number of values (1 vs 4).

#### How the layout is detected

| position | classic | simplified |
|---|---|---|
| after the water depth | 2 numbers (`XEFF YEFF`) | anything else (a header line) |
| after the mesh file | 2 integers, then one number (number of DOFs) | (optional 2 integers, then) 3 numbers (COG) |
| first post-processing line | 3 numbers (IRF) | 1 number (output freq type) |

The `--- Hydrostatic ---` block is optional in both: when the line after the last
body is not a header containing `HYDROSTATIC`, it is taken as the `--- Load cases`
header and the switch defaults to `1`, i.e. every file written before the block
existed behaves exactly as it did.

A mismatch is reported with the offending line, never guessed.

### Outputs: `results/Summary.dat`

When the hydrostatic stage runs (`Hydrostatic = 1`), `preProc` writes a
human-readable report to `results/Summary.dat` and echoes the same text on
screen:

```
1.Model Summary
  DB name  is              : FPU
  Model name is            : FPU
  Symm of model is         : 2 1          <- ISYM, number of bodies
  Total model node number is : 2826
  Total model panel number is: 2765

2.Hydrostatic Summary
 2.1 Basic Floating        XB/YB/ZB (buoyancy), XG/YG/ZG (reference point),
                           GMX/GMY = KH(rr)/(rho*g*displacement)
 2.2 Hull inertia          displacement, waterplane area, IX/IY/IZ (kg.m2)
 2.3 Still water stiffness KH rows heave / roll / pitch
4.Inertia data             only when the chain computes RAOs (RAO = 1 or a QTF
                           run): mass matrix, plus the additional damping and
                           added stiffness matrices - those two only when they
                           are not all zeros ("if any")
```

Section 2 is repeated per body in a multi-body model (`-- Body n --`), while
section 4 is always the global `Nradtot x Nradtot` matrix set, identical to
`Mechanics/Inertia.dat`, `Mechanics/Badd.dat` and `Mechanics/Km.dat`.

With `Hydrostatic = 0` the file is not written and an existing one is left
untouched, like every other hydrostatic output.

### Second-order QTF: what `Contrib` selects

The QTF block of `Nemoh.cal` picks how many second-order terms are kept:

| `Contrib` | Terms | Notes |
|---|---|---|
| 1 | DUOK | quadratic (first-order x first-order) only |
| 2 | DUOK + PINKSTER | adds the analytic replacement of the second-order potential (AQWA manual 5.6), **difference frequency only** |
| 3 | DUOK + HASBO | adds the second-order potential on the body |
| 4 | DUOK + HASBO + HASFS + ASYMP | full QTF; **requires a free-surface mesh** |

The numbering was renumbered when the Pinkster term was introduced (the old layout was
1 = DUOK, 2 = DUOK + HASBO, 3 = full). A file written for the old numbering must be
edited: 2 -> 3 and 3 -> 4. `preProc` warns when `Contrib = 3` comes with a free-surface
mesh name, because that is the fingerprint of the old "full" case, and stops with an
error when `Contrib = 4` has none.

#### Free-surface mesh for `Contrib = 4`

The free-surface mesh is a separate file named on the mesh line of the QTF block. Its
format is the same static Nemoh format as the body mesh, but with a hard geometric
contract: centred on the origin, outer boundary a circular arc of radius `Rext`, inner
and outer rings closed, and no panel crossing the body waterline.

This repository ships no generator for it — the program only reads such a mesh, and
building one is left to the user: any mesher that honours the four geometric
conditions and writes the `ISym / Npoints / Npanels / NbdyLines` header will be read,
a structured grid in polar or block form is enough. An earlier revision of this branch
carried a generator for the case at hand; it can be recovered from the version history
if needed.

#### Offline drift-force combination

With `Near-field = 2` the solver writes `results/Drift_Force_unified.tec` itself:
horizontal components (Fx, Fy, Mz) taken from `results/Farfield_Force.tec`, vertical
ones (Fz, Mx, My) from `results/Nearfield_Force.tec`, moments referred to the COG.
Both sources are plain Tecplot tables with one block per heading, so a different
convention—horizontal from the near field, moments about the origin—can be produced by
recombining those columns afterwards, without re-running the solve.

### Running the example case

`TestCases/testMPV` is a complete case, ready to run: a 1201-node / 1132-panel ship,
43 periods from 3.5 to 30 s, 9 wave headings from -180 to 180 degrees, hydrostatic
restoring, RAO with the phase referred to the COG, far-field and near-field drift force
combined into `results/Drift_Force_unified.tec`, and the second-order QTF with
`Contrib = 2` (DUOK + Pinkster).

Run the two executables from inside the case directory:

```shell
cd TestCases/testMPV
/path/to/NemohAll.exe          # pre-processing, solving, post-processing
/path/to/QTFall.exe            # second-order QTF; reads results/ from the step above
```

`NemohAll` runs the three stages in one process and finishes by writing `results/`;
add `--upto=pre` or `--upto=solver` to stop after a stage. The QTF step needs the
first-order results, so run it second. Both are OpenMP-parallel; set `threads` in
`nemoh.conf` or `OMP_NUM_THREADS` to control the core count. Expect a few minutes on a
desktop, considerably longer single-threaded.

Keep `nemoh.conf` beside the executables, not inside the case directory: a file in
`TestCases/testMPV` would take precedence over the installation-wide one (see the
lookup order above).

The outputs are not compared against stored reference data, so this case is a
demonstration and a template for your own model rather than a pass/fail test. The
byte-exact regressions quoted in [`CHANGELOG.md`](CHANGELOG.md) were produced with an
external harness.

### License

This program is distributed under the **GNU General Public License, version 3 or later**; the full text is in [`LICENSE.txt`](LICENSE.txt). It is a modified version of NEMOH — the modification notice and dates are at the top of this file and in [`CHANGELOG.md`](CHANGELOG.md), and every modified source file carries its own `Modified by` and `Changes in this file` block in its header.

Third-party components and their licences: [`THIRD_PARTY_NOTICES.txt`](THIRD_PARTY_NOTICES.txt) lists every entry with its scope of use in this program and the obligation it carries. The licence copy for `libDelhommeau` (Apache-2.0) is at [`external/libDelhommeau/LICENSE`](external/libDelhommeau/LICENSE); the pre-built package additionally carries Apache-2.0, the OpenBLAS BSD-3-Clause text and the GCC Runtime Library Exception under `licenses/`, so that users who download only the binaries get them as well.

When redistributing binaries, GPLv3 section 6 requires the Corresponding Source to be provided at the same time — that is this repository, complete with all modifications and its build scripts.

### Bugs, improvements and questions

Please use the [issue tracker](https://github.com/dgoffshore2000/Nemoh_OMP/issues) of this
repository to report bugs, suggest improvements to the code or documentation, and ask
questions.

External contributions are welcome. For changes that touch the numerical core, please open an
issue first — the acceptance criterion for the solver and the QTF chain is a byte-identical
regression against the previous release, and that is easier to agree on up front.
