# Nemoh_OMP

Nemoh_OMP 是 [NEMOH](https://gitlab.com/lheea/Nemoh) 的第三方维护分支（unofficial fork）。NEMOH 是基于边界元法（BEM）的频域水动力求解器，计算浮体的一阶波浪载荷（附加质量、辐射阻尼、绕射力）与二阶 QTF。本分支在原版之上加入 OpenMP 并行、求解器与内存优化、输入格式简化、近场/远场二阶漂移力、QTF 全链单进程，以及可切换的 Green 函数内核。改动只涉及新增功能与性能，**既有输入的结果保持不变**——每次升级都以逐字节回归为验收线，见 [`CHANGELOG.md`](CHANGELOG.md)。

> ### 非官方分支声明
>
> 本仓库由第三方独立维护，与 [École Centrale de Nantes](http://www.ec-nantes.fr)（Centrale Nantes）、LHEEA 实验室、FLOATECH 项目组及 NEMOH 原作者**均无隶属、合作或背书关系**。"NEMOH" 是上游项目名，此处仅用于指明来源。
>
> 问题反馈请在本仓库提 issue，请不要提交给上游作者。

> ### 依据 GNU GPL v3 第 5(a) 条的修改声明
>
> 本作品已由第三方修改。上游基线为 NEMOH v3 系列（<https://gitlab.com/lheea/Nemoh>）。修改自 2026 年 11 月起持续进行，内容包括：BEM 主链 OpenMP 并行化（含 QTF 三阶段）、线性求解器替换（Gauss-Jordan 全逆改为 LU 分解 + 多右端回代）、`nemoh.conf` 统一配置与日志、`Nemoh.cal` 简化输入格式、二阶平均漂移力（近场 Pinkster 压力积分 + 远场 Kochin 动量法）、QTF 单进程链路、差频 QTF 虚部改 AQWA/WAMIT 约定、健壮性加固（坏输入显式失败、NaN 自检、拓扑检查），以及可选的 `libDelhommeau` Green 函数内核（Apache-2.0，见 [`THIRD_PARTY_NOTICES.txt`](THIRD_PARTY_NOTICES.txt)）。
>
> 每次修改的日期与范围逐条记录在 [`CHANGELOG.md`](CHANGELOG.md)。

## 上游项目与署名

NEMOH 由 Centrale Nantes 的研究人员开发逾 30 年，是最早的开源 BEM 水动力软件之一，典型用途为浮式结构（含浮式风机基础、波浪能装置）的动力响应评估与性能分析。

Copyright © 2022 Ecole Centrale de Nantes

This product has been developed at [Ecole Centrale de Nantes](http://www.ec-nantes.fr) by
G. Delhommeau, A. Babarit, J. Singh, P. Guével, J.C. Daubisse, R. Kurnia.

上游代码与文档：<https://gitlab.com/lheea/Nemoh>

推荐引用：Kurnia, R., Ducrozet, G. (2023). *NEMOH: Open-source boundary element solver for computation of first- and second-order hydrodynamic loads in the frequency domain.* Computer Physics Communications, 292, 108885.

## 相对上游的主要改动

下表是逐项改动与它的证据。**每一行都对应源码里可查的改动**：该列出的文件在头部另有
`Changes in this file` 逐条说明（见上一节的修改声明）。

| 方面 | 改了什么 | 主要文件 | 实测 / 验收 |
|---|---|---|---|
| 并行 | BEM 主链按 problem 级 OpenMP 并行，QTF 三阶段同样并行；面元的临时数组改为线程私有、每线程分配一次，不再 N² 次；取出的源面元缓存复用 | `Solver/Core/GREEN_2.f90`、`Solver/NEMOH.f90`、`QTF/Solver/MQSolver.f90`、`QTF/PreProcessor/MQpreprocessor.f90` | 16 线程 vs 1 线程末位差 ~1e-6（浮点求和次序），线程数不改变算法 |
| 求解器 | Gauss-Jordan 全逆改为 LU 分解 + 多右端回代（`solver = lu`，默认）；保留 `gauss` 与 legacy `invert`；影响矩阵可共享或私有（`matrix = auto`） | `Solver/Core/M_SOLVER.f90`、`Solver/Core/SOLVE_BEM_DIRECT.f90`、`Common/MConfig.f90` | 大网格求逆降约 25 倍；`invert` 只为复现 2026 年前的结果 |
| 配置 | 一个 `nemoh.conf` 管全链（pre / solver / post / QTF），查找顺序 `$NEMOH_CONF` → 算例目录 → exe 目录；优先级 内置 < `input_solver.txt` < 环境变量 < `nemoh.conf` | `Common/MConfig.f90` | 启动横幅打印实际生效的配置文件与线程数 |
| 日志 | 统一控制台版式：横幅、编号小节、对齐的 key = value、pip 式进度条；警告计数并落盘 | `Common/MReport.f90`、`Common/MLog.f90`、`Common/Logfile.f90` | 纯 ASCII（GBK 控制台），`progress = plain\|bar\|off` |
| 输入 | `Nemoh.cal` 支持简化布局：点/面数自动统计、DOF 掩码、静水力开关；经典布局仍兼容 | `Common/MNemohCal.f90`、`preProcessor/Main.f90`、`preProcessor/BodyConditions.f90` | 上游算例不改一行即可运行（现仓库只留 `testMPV`） |
| 二阶漂移力 | 近场 Pinkster 压力积分（可逐体）、远场 Kochin 动量法；`n_z = 0` 使水平分量严格用远场；`Near-field = 2` 另写组合文件 `Drift_Force_unified.tec` | `postProcessor/MPP_NearField.f90`、`MPP_FarField.f90`、`MPP_DriftCombine.f90`、`QTF/Solver/MQSolverPreparation.f90` | 远场 Fx/Fy 与 AQWA 相关系数 1.000、MAE 0.14 / 0.10（分母取联合峰值）；组合输出与离线重算逐点 max\|Δ\| = 0 |
| QTF | `QTFall` 单进程跑 preProc → solver → postProc；差频虚部改为 AQWA/WAMIT 约定；新增 Pinkster 解析项，`Contrib` 1/2/3/4 分别对应 DUOK / +Pinkster(仅差频) / +HASBO / 全量（才需自由面网格）；超出的一阶表上限的和频半支置零 | `QTF/All/Main.f90`、`QTF/Solver/MQSolverPinkster.f90`、`MQSolverAsymp.f90`、`QTF/PreProcessor/MInfluenceMatrix.f90` | 相对 1.75 的 689 个输出文件逐字节一致（含 5 张 QTF 表） |
| 相位参考 | `phase refer 0\|1` 选原点或 COG，`φ_cog = φ_org + k[(x_G − X_eff)cosβ + (y_G − Y_eff)sinβ]`，只在写文件那一刻平移 | `Common/MNemohCal.f90`、`postProcessor/MPP_Compute_RAOs.f90`、`postProcessor/Main.f90` | 默认 0 时输出与旧版逐字节相同 |
| 单进程 | `NemohAll` 一次跑完三阶段，`--upto=pre\|solver\|post` 可分阶段停；`--- Hydrostatic ---` 只算静水力 | `SolverAll/NemohMain.f90`、`Solver/EntrySolver.f90`、`preProcessor/EntryPre.f90`、`postProcessor/EntryPost.f90` | 与原三个独立可执行的结果一致 |
| 健壮性 | 坏输入一律显式失败而非静默出错值；结果 NaN 全矩阵自检；网格拓扑检查；`X0(0)` 在 `Y = 0` 时未初始化（上游缺陷）改为显式置 0 | `Common/Elementary_functions.f90`、`preProcessor/Mesh.f90`、`Common/Mesh.f90`、`Common/Identification.f90` | 修 `X0(0)` 后 ASYMP 与总 QTF 不再在对角 `w1 = w2` 行出现 NaN |
| 内核 | 可选 `libDelhommeau`（Apache-2.0）Green 函数实现：路线 A 取 Rankine + APD 表 + 渐近式，路线 B 另取波部；运行期开关 `NEMOH_GREEN_LIB`，默认 native | `Solver/Core/M_GREEN_LIB.f90`、`GREEN_1.f90`、`GREEN_2.f90`、`INITIALIZE_GREEN.f90` | 默认设置下与 1.75 逐字节相同；路线 A 总 QTF 最大偏差 2.05E-05 |
| 验收 | 逐字节回归线：同一算例、同一线程数，`results/`、`mesh/`、`Motion/`、`Mechanics/`、`QTFPreprocOut/` 全部比对 | `TestCases/testMPV` | MPV（43 周期 × 9 浪向 + 五张 QTF 表）689 个文件全等 |

## 本仓库不含二进制文件

源码仓库里没有 exe / dll，请自行编译；GPLv3 允许分发二进制，但分发时必须同时提供 Corresponding Source，本仓库只托管源码，因此天然满足。

本仓库的 `.gitignore` 排除 `*.exe` 与 `*.dll`，二进制不进版本历史。Windows 预编译包以 zip 形式挂在 **Releases** 页：两个 exe、六个 DLL（MinGW-w64 运行库 + OpenBLAS）与一份 `nemoh.conf`，解压即可运行，无需 Fortran 工具链。

Windows 注意：默认构建链为 MinGW-w64 + gfortran，产物依赖 `libgomp-1.dll` 等运行库。把 `exe` 单独拷到其他机器会因缺库而无法启动，需一并复制运行库，或自行加 `-static` 链接。

## Compilation

Compile all Nemoh executables using CMake (from the root of the repository):

```shell
cmake -S. -Bbuild
cmake --build build
```

The resulting executables are in the `bin` directory.

To compile only one of the executables, use the `--target` option of CMake.
The main targets are:
- `NemohAll` — the whole first-order chain (preProc → solver → postProc) in one process
- `QTFall` — the whole QTF chain (QTFpreProc → QTFsolver → QTFpostProc) in one process

The stand-alone stage executables (`preProc`, `solver`, `postProc`, `QTFpreProc`,
`QTFsolver`, `QTFpostProc`) are only built when `-DNEMOH_STAGE_EXES=ON` is given.
They are the two chains split into their stages.

Relevant CMake options:

| Option | Default | Meaning |
|---|---|---|
| `NEMOH_OPENMP` | `ON` | OpenMP parallelisation of the frequency loop |
| `NEMOH_STAGE_EXES` | `OFF` | Also build the stand-alone stage executables |
| `NEMOH_DOUBLE_PRECISION` | `OFF` | Force default `REAL`/`COMPLEX` to double precision |
| `EXECUTABLES_OUTPUT_DIR` | `bin` | Where the executables are written |

## QTF output sign convention (AQWA / WAMIT)

`QTFsolver` writes the **difference-frequency** QTF with the AQWA/WAMIT
imaginary-part convention: `Im(QTF)` in every `QTFM_*` component file and in
`OUT_QTFM_N.dat` is conjugated relative to the original Nemoh output. The
**sum-frequency** QTF (`QTFP_*`, `OUT_QTFP_N.dat`) keeps its original sign;
real parts and the wave-heading mapping are untouched.

The rule lives in one place, `QTF/Solver/MQSolverOutputFiles.f90`, as
`DIFF_QTF_IM_SIGN = -1.0` and `SUM_QTF_IM_SIGN = +1.0`. Set
`DIFF_QTF_IM_SIGN` back to `+1.0` and rebuild to restore the historical
convention. AQWA `ANALYSIS.QTF` comparison on the FPU 73x73x9 grid: the
slow-drift difference-frequency Im correlation changes from -0.518 to +0.518
and the complex correlation from 0.236 to 0.605, while sum-frequency Im is
already correct. Downstream time-domain chains must **not** conjugate the
difference-frequency QTF a second time; any `.QTF` export, phase plot or
time series produced before this change needs to be regenerated.

The choice of the compiler is left to CMake, but can be overridden by setting the `CMAKE_Fortran_COMPILER` at the configuration step, e.g.:

```shell
cmake -S. -Bbuild -DCMAKE_Fortran_COMPILER=gfortran
```

Upstream reports testing with GNU `gfortran` and Intel `ifort`. This fork is built
and validated with MinGW-w64 `gfortran` on Windows only (GCC 16.2, `-O3`, OpenMP);
the `ifort` branch of the CMake files (`-Qopenmp`) is inherited and has not been
exercised here.

## Run-time configuration: `nemoh.conf`

One `nemoh.conf` controls the whole chain (`preProc`, `solver`, `postProc`, `QTFpreProc`,
`QTFsolver`, `QTFpostProc`) — there is no per-executable option file any more. It is
looked up in this order, first hit wins:

| # | Location | Use |
|---|---|---|
| 1 | `$NEMOH_CONF` | explicit path for scripts / CI |
| 2 | `<case dir>/nemoh.conf` | per-case override (the folder holding `Nemoh.cal`) |
| 3 | `<exe dir>/nemoh.conf` | one control file for the whole installation |

A file beside the executables therefore applies to every case, and a case-local one
wins over it. The start-up banner prints the resolved file, e.g.
`[conf]  source: nemoh.conf  (build\output\nemoh.conf)`.

Value precedence, later wins: built-in defaults < `input_solver.txt` < environment
(`NEMOH_*`, `OMP_NUM_THREADS`) < `nemoh.conf`. All layers are optional, so an existing
case with only `input_solver.txt` behaves exactly as before.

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

### Options outside `nemoh.conf`

Three controls are deliberately not in that file:

| Switch | Where | Values |
|---|---|---|
| `phase refer` | `Nemoh.cal`, optional line directly below the "output frequency type" line of the post-processing block | `0` = origin (historical NEMOH), `1` = COG of each body. Omitted means `0`, so files written before this line existed still load unchanged. Use `1` to compare phases with AQWA, which references to the COG |
| `Near-field` | `Nemoh.cal`, post-processing block | `0` off, `1` near-field pressure integration only, `2` also write `results/Drift_Force_unified.tec` (horizontal Fx/Fy/Mz from the far-field Kochin method, vertical Fz/Mx/My from the near-field integration, all referred to the COG) |
| `NEMOH_GREEN_LIB` | environment variable | unset or `none` = native Nemoh kernel (default, reproduces 1.75 byte for byte); `A` = Rankine / APD table / asymptotic part from libDelhommeau; `B` = all four parts; any comma-separated subset of `rankine,apd,asym,wave` |

The kernel switch is a runtime choice, not a build option, so a single binary can A/B the
two implementations on the same case — the start-up banner prints which source each part
came from. `A` is the only combination validated for production use; `B` is diagnostic and
loses one to three orders of magnitude on the second-order QTF.

## `Nemoh.cal`: the two layouts

Two layouts are accepted, and `preProc`/`solver`/`postProc`/QTF auto-detect which
one a file uses, line by line. Existing models keep working unchanged.

### Simplified layout (recommended)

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

### Classic layout (still supported)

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

### How the layout is detected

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

## Outputs: `results/Summary.dat`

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

## Second-order QTF: what `Contrib` selects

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

### Free-surface mesh for `Contrib = 4`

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

### Offline drift-force combination

With `Near-field = 2` the solver writes `results/Drift_Force_unified.tec` itself:
horizontal components (Fx, Fy, Mz) taken from `results/Farfield_Force.tec`, vertical
ones (Fz, Mx, My) from `results/Nearfield_Force.tec`, moments referred to the COG.
Both sources are plain Tecplot tables with one block per heading, so a different
convention—horizontal from the near field, moments about the origin—can be produced by
recombining those columns afterwards, without re-running the solve.

## Running the example case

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

## License

本程序按 **GNU General Public License, version 3 or later** 分发，全文见 [`LICENSE.txt`](LICENSE.txt)。它是 NEMOH 的修改版本，修改声明与日期见本文开头与 [`CHANGELOG.md`](CHANGELOG.md)；每个被修改的源文件头部另有逐文件说明，未修改的文件标注 `Status: unmodified`。

第三方组件与其许可：[`THIRD_PARTY_NOTICES.txt`](THIRD_PARTY_NOTICES.txt) 列了全部条目、在本程序中的使用范围与对应的许可义务。其中 `libDelhommeau`（Apache-2.0）的许可副本在 [`external/libDelhommeau/LICENSE`](external/libDelhommeau/LICENSE)；预编译包另在 `licenses/` 下携带 Apache-2.0、OpenBLAS 的 BSD-3-Clause 与 GCC Runtime Library Exception 三份文本，供只下载二进制的用户一并取得。

对外分发二进制时，按 GPLv3 第 6 条须同时提供 Corresponding Source，即本仓库（含全部修改）的源码与构建脚本。

## Bugs, improvements and questions

Please use the issue tracker of this repository to report bugs, suggest improvements to the
code or documentation, and ask questions.

External contributions are welcome. For changes that touch the numerical core, please open an
issue first — the acceptance criterion for the solver and the QTF chain is a byte-identical
regression against the previous release, and that is easier to agree on up front.
