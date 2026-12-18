# Nemoh_OMP 版本变更日志

本文件记录 Nemoh_OMP 的版本演进、改动内容与验收数据。本仓库只包含最新一版
（**core1.01.2**）的完整源码；更早版本（1.0 → 1.75）的改动记录在下文按版本保留，
其源码不在本仓库中。

本文件承担三个角色：**全系列总表 + 各版提要**（下文）、**core1.01 的详细记录**
（见 `# core1.01`），以及 **1.75 的详细记录**（从 `# 1.75` 起，原样继承）。
1.73 及更早版本的详细记录按节选保留；1.74 是介于两者之间的工作版，
其内容与记录已并入 1.75（见 1.75 §1.1）。

| 版本 | 日期 | 基线 | 主题 |
|---|---|---|---|
| **1.0** | 2026-11-03 | 上游 Nemoh v3 | OpenMP 并行 + 求解核心提速（Gauss-Jordan 全逆 → LU）+ 工程化，见 `../Nemoh_OMP1.0/CHANGELOG.md` |
| **1.5** | 2026-11-05 | 1.0 | 二阶平均漂移力（近场 + 远场）、多体支持、二级性能优化，见 `../Nemoh_OMP1.5/CHANGELOG.md` |
| **1.51** | 2026-11-06 | 1.5 | 多体输出层改造：逐体拆分文件、满阵辐射系数、>2 体越界修复、20 体规模验证，见 `../Nemoh_OMP1.51/CHANGELOG.md` |
| **1.6** | 2026-11-07 | 1.51 | 大文件二进制化、Nemoh.cal 简化输入、静水力摘要、全链控制台输出重构（pip 风格进度条）、OpenMP 正式启用，见 `../Nemoh_OMP1.6/CHANGELOG.md` |
| **1.7** | 2026-11-09 | 1.6 | QTF 全链单进程（QTFall）+ BEM 全链单进程（NemohAll）、QTF 频率继承 load-case、差频虚部改 AQWA/WAMIT 约定、Contrib 重新编号并新增 Pinkster 解析项、preProc 静水力矩阵化输出、进度条改实心条，见 `../Nemoh_OMP1.7/CHANGELOG.md` |
| **1.71** | 2026-11-10 | 1.7 | 健壮性加固：坏输入一律显式失败而不是静默出错值（输入定义域、结果 NaN 全矩阵自检、几何拓扑检查、LU 主元、X0 保护、报错与日志不再错位）；pressure/freesurface 场文件写入各自子目录，见 `../Nemoh_OMP1.71/CHANGELOG.md` |
| **1.72** | 2026-11-11 | 1.71 | **修改留痕 + QTF 段三处"静默出错"收口**：70 个源文件在版权页后加"本文件改了什么"；ASYMP 溢出定位为未初始化内存并修复（`ZIGS_Rad` 从未赋值）；sumw 超表由静默置零改为显式告警；`[grid] WARNING ... clamped` 措辞纠正 |
| **1.73** | 2026-11-17 | 1.72 | **近场漂移力的 α 项按分量收口 + 多体惯量按体输入 + 启动标识块**：旋转法向带来的 `+⟨α×F1⟩` 项默认只保留垂向分量（水平分量有远场独立裁判否决）；多体质量/附加阻尼/附加刚度改为每体 `<mesh>_inertia.dat`（三块 6×6）；程序启动先打印软件/算例/工作目录；新增 `tools/nemoh_drift_unify.py` 统一口径后处理 |
| 1.74 | 2026-11-17 | 1.73 | **工作版，未出快照**：近场水线外推链的横坐标由弦投影改为**壁面弧长**（弦长低估壁面距离 9 %），`NEMOH_NF_WLPARM` 默认 0→1；MPV near/far 三分量合计 5.043 → 4.928 %（−2.3 %），远场逐字节未变。内容已并入 1.75，见其 §1.1 |
| **1.75** | 2026-11-19 | 1.74 | **"结果从哪里取、以谁为参考"**：弧长参数化转正 + `Hydrostatic = 2`（只算静水力）+ 组合输出 `Near-field = 2`（`results/Drift_Force_unified.tec`：水平取远场、垂向取近场）+ 一阶相位参考 `phase refer 0/1`（原点 / 重心），另有水线直接解一轮"已实现已回退"的归因记录 |
| **core1.01** | 2026-11-25 | 1.75 | **Green 函数内核可切换（测试版）**：把 Apache-2.0 的 `libDelhommeau` 接进 1.75 树（`Solver/Core/M_GREEN_LIB.f90` + `external/libDelhommeau/`），运行时 `NEMOH_GREEN_LIB` 选内核，默认 **native**、`A` = Rankine+APD 表+渐近支 换 lib。默认路径 **351 文件基线与 1.75 逐字节一致** |
| **core1.01.1** | 2026-11-25 | core1.01 | **合规补充**：启动横幅加 GPLv3 声明（无担保 / 可再分发 / 须附 Corresponding Source）与 `libDelhommeau` 的 Apache-2.0 归属；新增 `THIRD_PARTY_NOTICES.txt`。**数值路径零改动**，结果与 core1.01 逐字节相同（仅日志文本不同） |
| **core1.01.2** | 2026-12-18 | core1.01.1 | **网格水线预处理**：`preProc` 读入网格后按 z = 0 自动裁剪，水面以上的面板不参与计算，跨水线的面板切成 z ≤ 0 的四边形 / 三角形，只把 z ≤ 0 的表面写入 `mesh/L10.dat`、`L12.dat`；z = 0 平面面板（去除不规则频率用的 lid）原样保留、节点钉在 z = 0，交点与已有 z = 0 节点重合时复用它（湿表面与 lid 共节点）。网格本来就在水下时**输出与上一版逐字节相同**（698 个结果文件回归） |

## 各版本内容提要（1.0 → core1.01）

每版只写"解决了什么问题、动了哪一层、验收线是什么"，细节见各目录 `CHANGELOG.md`。

### 1.0 — 2026-11-03｜基线：上游 Nemoh v3

- **并行**：BEM 主链按 problem 级 OpenMP 并行（含 QTF 三个程序），结果与串行**逐位相同**。
- **提速**：解方程从 Gauss-Jordan 显式全逆改为一次 LU 分解 + 多右端回代，大网格求逆时间降 **25 倍**。
- **工程化**：`nemoh.conf` 统一配置、`logfile.txt` 统一日志、目录按阶段自动创建、`hydrosCal` 并入 `preProc`、
  新增双精度编译开关，并补上上游从未跑通的 RAO 输出。

### 1.5 — 2026-11-05｜基线：1.0

- **二阶平均漂移力**：近场（Pinkster 压力积分，可逐体）+ 远场（Kochin 动量法，仅总量），
  新增约 **1 350 行**源码（两个 postProc 模块）。
- **任意体数**：静水力 / RAO / 近场漂移力按 6N DOF 铺开，远场按设计禁用。
- **性能**：Kochin 谱（FPU 算例 73 频 × 9 向）34.69 s → **1.11 s**（31×）。

### 1.51 — 2026-11-06｜基线：1.5

- 只动**输出层**与一处 N>2 的内存越界：多体结果按体拆分、列宽与体数无关；补满阵辐射系数的两种版式；
  修掉任何 N>2 模型都会踩的 `dirdof` 越界。
- 验证：4 体、4 体（非对称）、20 体三个算例端到端。**求解与系数本身未改，单体输出逐字节不变。**

### 1.6 — 2026-11-07｜基线：1.51

- 大文件改二进制容器（`MBinary`）、`Nemoh.cal` 简化输入（自由度自动推断）、静水力摘要矩阵化输出。
- 全链控制台输出重构（pip 风格进度条）；OpenMP 由"可用"转为**正式启用**。

### 1.7 — 2026-11-09｜基线：1.6

- **两条链各收成一个进程**：QTF 全链 `QTFall`、BEM 全链 `NemohAll`，三阶段由 `--upto=pre|solver|post` 驱动。
- QTF 频率继承 load-case；差频虚部改 AQWA/WAMIT 约定；`Contrib` 重新编号并新增 Pinkster 解析项；
  进度条改实心条。

### 1.71 — 2026-11-10｜基线：1.7

- **健壮性加固**：ρ/g/h/IRF 定义域校验、结果全矩阵 NaN 自检升级为 `ERROR STOP`、
  几何拓扑检查（重合面板 / 5 列面板 / 交叉绕序）、LU 相对主元、`X0` 保护、报错与日志不再错位。
- 依据两轮共 **43 组**故障注入；原本静默通过的 **9 个**用例全部转为 `rc=1`。
- `pressure` / `freesurface` 场文件写入各自子目录。

### 1.72 — 2026-11-11｜基线：1.71

- **修改留痕**：70 个源文件在版权页后加 `Modified by : Gao Wei` + 逐文件改动摘要
  （+846 行纯注释、0 行删除；12 个未改文件标 `Status: unmodified`）。
- **数值修复**：ASYMP 的 1e26 级"溢出"查实为 `ZIGS_Rad` **未初始化**（镜像半段垃圾内存进 Kochin 累加），
  两行修掉；**此前所有 `Contrib=4` 的 ASYMP 结果作废**。
- **不再沉默**：sumw 超出一阶频率表时统计并打印条数（实测 8/10、29/45），置零逻辑一行未改；
  `[grid] WARNING ... clamped` 纠正为 `NOTE`（实际是置零，不是 clamp）。
- 物理结论写档：lid 的两种角色、各二阶分量对 lid 的敏感性、自由面网格的三条硬约束（见 §2）。

### 1.73 — 2026-11-17｜基线：1.72

- **近场漂移力的旋转法向修正按分量收口**：`+⟨α×F1⟩` 项默认只保留**垂向分量**
  （`αx·F1y − αy·F1x`）。依据是相位结构：长波下该配对 `cosΔφ = 0.9996`（同相），
  而水平配对 `cosΔφ = −0.0016`（正交）；水平分量另有远场动量通量作独立裁判并明确否决它。
  实测（MAE / 分量全浪向峰值）：MPV Fx 5.92 → **2.68 %**、Fy 15.45 → **3.64 %**，
  Fz 逐位不变；cylinder_FPSO 0° 纵荡力 7.41 → **3.17 %**（r 0.844 → 0.968）、
  90° 横荡力 8.20 → **3.26 %**（r 0.810 → 0.967）。
- **多体惯量输入按体拆分**：质量 / 附加阻尼 / 附加刚度改为每体一份
  `<mesh 文件名>_inertia.dat`（三块 6×6），按该体的辐射工况偏移拼进全局矩阵；
  缺文件的体保留自动质量，可混用；旧的全局 `Nradtot × Nradtot` 文件仍兼容。
- **启动标识块**：程序启动先打印软件版本 / 来源 / 算什么 / **工作目录与模型目录**（每进程一次），
  版本常量 `SW_TITLE` 改为 `NEMOH / Nemoh_OMP 1.73`。
- **算例摘要补全**：preProc 增打印密度、重力、各体 COG、启用自由度的名字（surge…yaw）；
  QTF 输入结构体全部成员给默认值，杜绝一阶算例回显未定义整数。
- **新增统一口径后处理** `tools/nemoh_drift_unify.py`（纯 stdlib，不进编译链）：
  Fx/Fy/Mz 取远场、Fz/Mx/My 取近场，输出 `results/Drift_Force_unified.tec`，输入文件只读。


### 1.74 — 2026-11-17｜基线：1.73（未出独立快照）

- **近场水线项的坐标参数化**：term I 把扰动势沿面板链外推到自由面时，链的横坐标由
  **弦投影**（相邻面板中心的直线距离）改为**壁面弧长**（`P→c1→mid→c2→mid→c3`）。
  对带外飘的船型，弦从壁面"切"过去，把真实壁面距离低估 **9 %（MPV 中位）/ 8~10 %（SEMI、CFPSO）**，
  相位 `k·s` 系统性偏小。
- 开关 `NEMOH_NF_WLPARM` 默认 `0 → 1`；`=0` 逐位回退 1.73。`bit 2`（放松共线门限）实测有害，禁用。
- 实测（MPV 43 频 × 9 向）：near/far 三分量合计 **5.043 → 4.928 %**；near/AQWA Fy 3.644 → 3.536、
  Mz 4.927 → 4.622；`Farfield_Force.tec` md5 **一字未变**。唯一退化 `T = 3.5 s`（+4.7 %，
  `k·δs > 1` 时二次外推本身失效）。CFPSO Fx −7.7 % / Fy −7.4 %。
- 本次只出对比报告（`compare/MPV/MPV_近场漂移力_1.73_vs_1.74_2117.html`），**没有建快照目录**，
  内容随 1.75 一起收口。

### 1.75 — 2026-11-19｜基线：1.74

- **弧长参数化转正**（§1.1）：`NEMOH_NF_WLPARM` 默认值在 1.75 的源码里就是 1；1.74 的内容
  全部包含在本版中。
- **`Hydrostatic = 2`**（§1.2）：模型文件可声明"只算静水力"，`RUN_PRE` 后整条链停止，
  优先级高于 `--upto`；`1` 与 `2` 在静水力阶段走同一条路径。
- **组合输出 `Near-field = 2`**（§1.3）：新增 `postProcessor/MPP_DriftCombine.f90`，
  额外写 `results/Drift_Force_unified.tec`（Fx/Fy/Mz 取远场，Fz/Mx/My 取近场），
  两个原始 `.tec` **逐字节不变**。
- **一阶相位参考 `phase refer 0/1`**（§1.4）：相位列可平移到各体 COG（`+k·r_c`），
  只改写出那一刻的相位列、幅值逐位不变；默认 0 与原行为逐字节相同。
- **一轮"已实现已回退"**（§1.5）：水线点势直接解证明 term I 的取值曾漏掉辐射叠加
  （长波端差 47 倍），修复后 Fy 3.115 → 2.724 %、Mz 10.948 → 10.296 %，但整条通道当日回退，
  只留归因记录（`NEARFIELD_FORCE.md` §16），并**推翻 1.73 文档 §13 的结论**。
- **版本串**：`SW_TITLE` → 1.75；70 个 `.f90` 的 `Series` 行同步；`Solver/NEMOH.f90` 行尾改回 LF。

---

# core1.01.2 — 2026-12-18

**状态：新增功能**（在 core1.01.1 上增加网格水线预处理；网格本已在水下时默认路径不变）。

## 0. 一句话概括

原先程序要求网格只含水面以下的湿表面面板。现在网格可以直接带干舷、甲板等水面以上部分：
`preProc` 读入后按 z = 0 自动裁剪，删掉水面以上的面板、把跨水线的面板切成 z ≤ 0 的四边形或三角形，
只把裁剪后的湿表面写入 `mesh/L10.dat`、`mesh/L12.dat`，静水力、面元条件、solver、QTF、postProc
全部用这一份网格。**去除不规则频率用的 z = 0 平面面板（lid）照常保留**：节点钉在 z = 0，下游按
`XM(3) < 0` 判湿表面、`≥ 0` 判 lid 的规则不变；水线交点与已有 z = 0 节点重合时复用该节点，
湿表面与 lid 共节点。输入网格文件本身不被修改。若网格所有节点都在 z ≤ 0，裁剪函数立即返回，
输出与 core1.01.1 逐字节相同。

## 1. 改动

### 1.1 文件清单

| 文件 | 变动 | 内容 |
|---|---|---|
| `preProcessor/Mesh.f90` | 新增约 460 行 | `COMPUTE_MESH_GEOMETRY`（从 `ReadTMesh` 抽出的面积 / 形心 / 法向计算）、`CLIP_WATERLINE`（Sutherland–Hodgman 裁剪 + 节点映射 + 交点共享去重 + z = 0 平面节点空间哈希 `INSERT_PLANE_NODE` / `FIND_PLANE_NODE`）、`REPORT_WATERLINE_CLIP`（摘要） |
| `preProcessor/Main.f90` | 3 行 | `RUN_PRE` 第 2 节末尾调用 `REPORT_WATERLINE_CLIP()` |
| `Common/MReport.f90` | 3 行 | 版本串 `core1.01.1` → `core1.01.2`，启动横幅加功能说明 |
| `README.md` | 中英各 4 处 | 简介、GPLv3 §5(a) 修改声明、改动表新增「网格」一行、`Nemoh.cal` 布局说明补网格裁剪说明 |
| `THIRD_PARTY_NOTICES.txt` | 2 行 | 版本串 |

### 1.2 裁剪规则

- 面板 4 个顶点全部 z ≤ 0：原样保留（节点号、`cPanel` 不变）。
- 面板 4 个顶点全部 z > 0：丢弃。
- 面板跨水线：Sutherland–Hodgman 在 z = 0 平面裁剪，得到 3 / 4 / 5 个顶点；
  3 边形写成「首节点重复」的退化四边形 `(1,2,3,1)`，4 边形写一个四边形，
  5 边形拆成四边形 + 三角形（三角形扇），符合 `Face` 只取 4 个节点的下游约定。
- 相邻面板在水线上的交点按边键（`MIN(A,B)*(NP+1)+MAX(A,B)`）哈希去重，
  共享同一个新节点号，裁切线处拓扑闭合、不留缝隙。
- **z = 0 平面面板（不规则频率去除用的 lid）**：4 个顶点都在 z = 0（含吸零后）的面板
  原样保留，节点、面板号不变，节点钉在 z = 0。下游面元条件与近场积分以 `XM(3) < 0`
  判湿表面，`coque` 以面板最小 z < 0 判湿面板，`hydre` 的 `ZMN ≤ 0` 分支处理跨 / 贴
  水线面板；lid 面板必须保持 `XM(3) = ZMN = 0`，不能漂到负值，否则会被当成湿面板
  参与积分。摘要单独打印保留的 lid 面板数。
- **已有 z = 0 节点的复用**：裁剪前把网格中 `|z| ≤ 1e-6·scale` 的原节点插入空间哈希
  （格宽 `2·ztol`，查找 3×3 邻格），跨水线交点若与其中某节点 x、y 都相差 ≤ `ztol`，
  就复用该原节点号（`ADD_VERTEX(nold, …)`）而不是新建重合节点。典型情形是带平面 lid
  的网格船体上**没有** z = 0 节点环：裁剪出的湿表面顶边与 lid 边界共节点、拓扑闭合，
  输出与显式共形 lid 网格逐字节相同。
- 吸零带由 core1.01.2 初版的 `(0, 1e-6·scale]` 扩为 `|z| ≤ 1e-6·scale`，且裁剪时把
  z ∈ [−ztol, 0] 的原节点也钉到 0：lid 节点因导出舍入略低于 0（如 −1e-9）时不会让
  lid 面板变成 `XM(3) < 0` 的湿面板，也避免浮点噪声生成零厚度条带（`scale = max(1, max|X|)`）；
  全在 z ≤ 0 的网格提前返回，不进入这一步。裁剪后面积 < 1e-7 的退化薄片丢弃。
- 若裁剪后一个面板都不剩（网格全在水面以上），打印两行明确的 ERROR 并 `ERROR STOP 1`。

裁剪后重算 `Mesh` 的 `X` / `P` / `cPanel` / `N` / `XM` / `A` 与 `LastPanel`，
再调用 `COMPUTE_MESH_GEOMETRY`；随后 `ReadTMesh` 的导出段把 z ≤ 0 的表面（含保留的 z = 0 lid）
写进 `mesh/L10.dat`、`mesh/L12.dat`。
裁剪只在 `preProc` 做一次，后续任何程序读到的都是裁剪后的网格（含静水力 `RUN_HYDROSTATIC` 的 `ReadTMesh`）。

### 1.3 控制台摘要

裁剪生效时，`RUN_PRE` 第 2 节（model check）追加：

```
   [info]  mesh extends above z = 0: clipped at the waterline
           nodes  64 -> 42
           panels 62 -> 36  (26 above removed, 10 cut at z = 0)
           only the surface at or below z = 0 goes to mesh/L10.dat, L12.dat
           the input mesh file itself is not modified
```

若网格带 z = 0 平面面板（lid），多两行保留数量：

```
   [info]  mesh extends above z = 0: clipped at the waterline
           nodes  76 -> 44
           panels 68 -> 42  (26 above removed, 10 cut at z = 0)
           waterplane panels at z = 0 kept: 6
           (z = 0 lid, e.g. for irregular-frequency removal)
           only the surface at or below z = 0 goes to mesh/L10.dat, L12.dat
           the input mesh file itself is not modified
```

网格本来就在水下时没有这段输出，日志与旧版相同。

## 2. 验收

| 算例 | 做法 | 结果 |
|---|---|---|
| 零回归 | MPV 算例（43 周 × 9 向 + 5 张 QTF 表），旧 / 新 exe 各跑 `NemohAll` + `QTFall`（threads = 1），逐文件比对 | 703 个共有文件中 **698 个逐字节相同**，只有 2 个 exe 与 3 份日志（版本串、时间戳、耗时）不同；`results/`、`mesh/`、`Motion/`、`Mechanics/`、`QTFPreprocOut/` 全部一致；日志无裁剪提示（MPV 无 z > 0 节点，未进入裁剪分支） |
| 整箱体 | 64 节点 / 62 面板，z ∈ [−1, 1] 含顶盖；与同样节点位置的显式湿表面箱体（42 节点 / 36 面板）对比 | 裁剪为 42 节点 / 36 面板（26 上面板删除，10 跨水线切开）；两者全链输出除 `Nemoh.cal`（网格名）与 `Summary.dat`（model 名）外**逐字节相同**（`mesh/L10.dat`、`L12.dat`、`Forces.dat`、`CA/CM/Fe.dat`、`RAO.dat`、`Drift_Force_unified.tec`、QTF 表、`QTFPreprocOut/*.bin` 等）；排水 4.0 m³、水线面 4.0 m²、浮心 `(0, 0, −0.500)` |
| 斜切箱体 | 箱体剪切 z → z + 0.35 x，水线斜切面板 | 64 → 46 节点、62 → 42 面板（24 删除，14 切开）；EXIT = 0，全部输出无 NaN；独立 Python 双精度重算面积 12.2379240 vs Fortran 12.2379244（相对 1.0E−07）、排水 4.0 m³；多边形分类 keep4 24 / drop 24 / clip4 6 / clip5 4 / clip3 4，三类裁剪多边形均覆盖 |
| ISYM = 1 半体 | y ∈ [0, 1] 半箱体 z ∈ [−1, 1]；与显式湿表面半体（18 面板）对比 | 40 → 26 节点、31 → 18 面板（13 删除，5 切开）；`Forces.dat`、`CA/CM/Fe.dat`、`RAO.dat`、`Farfield_Force.tec`、`Drift_Force_unified.tec` 与显式半体逐字节相同；排水 4.0 m³（含 2 倍对称） |
| 全在水上 | 网格顶点全部 z > 0 | EXIT = 1，`ERROR: the mesh has no panel at or below the waterline z = 0.` 并 `ERROR STOP 1` |
| 带 z = 0 lid（共形，有 z = 0 节点环） | 箱体 z ∈ [−1, 1] 加 z = 0 平面 lid，ISYM = 0，76 节点 / 78 面板；对照同尺寸显式湿表面 + lid 网格（44 节点 / 42 面板） | 裁剪为 44 节点 / 42 面板（36 删除、0 切开），保留 6 个 z = 0 lid 面板；全链 85 个共有文件除 `Nemoh.cal` 与 `Summary.dat`（名称 / 计数）外逐字节相同；排水 4.0 m³、水线面 4.0 m²、浮心 `(0, 0, −0.500)` |
| 带 z = 0 lid（非共形，无 z = 0 节点环） | 同上箱体但 z 层去掉 0.0（−1, −0.6, −0.2, 0.2, 0.6, 1）再加 z = 0 lid，76 节点 / 68 面板；对照共形显式 lid 网格 | 76 → 44 节点、68 → 42 面板（26 删除、10 切开），保留 6 个 lid 面板；10 个跨水线交点全部复用 lid 边界原节点，`mesh/L10.dat`、`L12.dat` 与共形参考逐字节相同（44 / 42，无重合节点），全链 85 个共有文件除名称 / 计数外逐字节相同 |
| 带 z = 0 lid（ISYM = 1 半体） | 半箱体 y ∈ [0, 1]、z ∈ [−1, 1] 加 lid，48 节点 / 39 面板；对照显式半体 + lid（28 节点 / 21 面板） | 48 → 28 节点、39 → 21 面板（18 删除、0 切开），保留 3 个 lid 面板；全链共有文件逐字节相同（`lid_sym.dat` 为两份输入本身）；排水 4.0 m³（含对称 2 倍）、水线面 4.0 m² |

## 3. 限制与说明

- 输入面板只支持四边形（Nemoh 网格文件约定）；裁剪产生的三角形以重复首节点表示。
- 跨水线的一个四边形可能变成两个子面板（5 边形情况）；节点只增不减地建新编号，
  原节点号经 `map_old` 映射，保留了原始节点顺序。
- z = 0 的平面面板（lid）原样保留在网格里，不参与裁剪也不删除——下游靠 `XM(3) < 0` /
  面板最小 z < 0 把它排除在湿表面积分之外；它们仍计入 `Mesh%Npanels` 与
  `mesh/L10.dat` / `L12.dat`，与 core1.01.1 对 lid 网格的处理一致。
- 吸零带 `|z| ≤ 1e-6·scale`：贴水线 1e-6 量级的节点视为在 z = 0，属于数值容差处理；
  仅在触发裁剪（存在 z > 0 节点）时生效。
- 版本串：`SW_TITLE` → `Nemoh_OMP_core1.01.2`；文件头 `Series` 行仍为 `core1.01 (2026-11)`，本轮未逐文件改。
- 预编译包（Release 附件）与 `WARP/bin` 部署件须用新源码重编后替换。

---

# core1.01 — 2026-11-25

**状态：测试版**（在 1.75 上增开一条可选内核路径，默认路径不动）。

## 0. 一句话概括

在 **1.75 的代码基线**上，把 Apache-2.0 的 `libDelhommeau` 作为**可选** Green 函数内核接进来：
默认仍然跑 native（**351 文件基线与 1.75 逐字节一致**），只有设了 `NEMOH_GREEN_LIB=A` 才把
Rankine 部分、APD 表、渐近支这三处换成 lib。所以这一版的风险面是"新增一条可选路径"，
而不是"改动了既有算法"。

## 1. 相对 1.75 的改动

### 1.1 新增（源码 7 个，约 1 480 行）

| 文件 | 行数 | 作用 |
|---|---|---|
| `Solver/Core/M_GREEN_LIB.f90` | 450 | 适配层：运行时选内核、四个包装子程序、lib 自己的 328×46 表 |
| `external/libDelhommeau/src/float64.f90` | 7 | lib 的精度定义（`pre = kind(1d0)`） |
| `external/libDelhommeau/src/constants.f90` | 15 | lib 的常数（模块名 `GREEN_LIB_CONSTANTS`，与 Nemoh 的 `CONSTANTS` 不冲突） |
| `external/libDelhommeau/src/Green_Rankine.f90` | 146 | 对应 `COMPUTE_S0` |
| `external/libDelhommeau/src/Delhommeau_integrals.f90` | 311 | 对应 APD1X..APD2Z 的四重积分 + 渐近式 |
| `external/libDelhommeau/src/Green_wave.f90` | 304 | 对应 `COMPUTE_S2` / `VNSFD` 的波部（只有 route B 用） |
| `external/libDelhommeau/src/matrices.f90` | 249 | 对应影响矩阵装配；本树无任何 `USE`，已于 §9.5 移出仓库 |
| `external/libDelhommeau/LICENSE` | — | Apache-2.0 原文 |

另带 `tools/qtf_table_probe/`、`tools/apd_table_probe/` 两个探针目录和四份 `LIBDELHOMMEAU_*.md`
分析／实测报告——它们**不参与构建**，只是内核精度结论的复现材料。

### 1.2 修改（源码 4 个 + 构建 4 个）

| 文件 | 变动行 | 内容 |
|---|---|---|
| `Solver/Core/GREEN_1.f90` | 22 | `USE M_GREEN_LIB` + `COMPUTE_S0` 开头一个 `IF (LIB_RANKINE)` 分支 |
| `Solver/Core/GREEN_2.f90` | 365 | `USE` / `LISC_WN_LAST_LIB`（route B 独立缓存）/ `VNSINFD`·`VNSFD` 两个 early return / `COMPUTE_S2`·`COMPUTE_S2_FD` 的"查表越界"尾支各一个可选分支 / 末尾 303 行的 `VNSINFD_LIB`+`VNSFD_LIB` |
| `Solver/Core/INITIALIZE_GREEN.f90` | 99 | 入口 `CALL GREEN_LIB_INIT()`；APD 填充拆成 `FILL_APD_NATIVE`（原三重循环逐行保留）与 `FILL_APD_LIB` |
| `Common/MReport.f90` | 3 | `SW_TITLE` → `Nemoh_OMP_core1.01`；启动块加一行说明 |
| `SolverAll/CMakeLists.txt` | 10 | 加 lib 六源 + `M_GREEN_LIB.f90` |
| `QTF/All/CMakeLists.txt` | 9 | 同上 |
| `Solver/CMakeLists.txt` | 8 | 同上（阶段版 `solver.exe`） |
| `QTF/PreProcessor/CMakeLists.txt` | 11 | 同上（阶段版 `QTFpreProc.exe`） |

> 顶层 `CMakeLists.txt`（37 行）与 `QTF/CMakeLists.txt` 的差异**不是本版引入**：那是 2026-11-22
> 在 master 上做的两处构建约定变更（`NEMOH_OPENMP` 默认 ON、`NEMOH_STAGE_EXES` 默认 OFF），
> 1.75 快照早于这两处。本版沿用 master 的现状。

### 1.3 明确未改动（这是"默认零影响"的结构原因）

- `Common/Elementary_functions.f90` —— **必须保留 1.75 的 `X0` 修复**（`IF (Y<=0) X0=0`）。
  换核树是 11-06 快照，该文件仍是未修版；若被旧树整文件覆盖，任何 `Contrib=3` 的 QTF 算例
  都会在 `w1=w2` 对角行出 NaN（见 `LIBDELHOMMEAU_QTF_RUN_COMPARISON.md`）。
- `preProcessor/*`、`postProcessor/*`、`Common/Results.f90`、`Common/MNemohCal.f90`、`Solver/NEMOH.f90`：
  一行未动。近场漂移力、远场 Kochin、组合输出 `Drift_Force_unified.tec`、`phase refer` 全部照旧。
- `GREEN_2` 里 native 的装配循环、镜像处理（`XI(2) = -X0I(2)`）、`±2π·N` 自由项、
  `7*tDis` 远场判据：一行未改。

## 2. 内核选择（运行时，不需要重编译）

| `NEMOH_GREEN_LIB` | 行为 |
|---|---|
| **（不设）** | **native，与 1.75 完全一致**。启动打印 `[green-lib] kernel = native Nemoh` |
| `none` / `0` | 同上（显式写法） |
| `A` | Rankine + APD 表 + 渐近支 换 lib，波部仍 native。启动打印 `LIB / LIB / LIB / native` |
| `B` / `all` | 四处全换（**诊断用**：表精度差 1~3 个数量级，不要投产） |
| `rankine,apd,asym,wave` | 自由组合 |

`NEMOH_GREEN_TABLE_POINTS`（默认 251）只影响 route B 自建表的 Simpson 点数。

## 3. 数值影响（全部实测）

### 3.1 默认路径：351 文件逐字节基线 —— PASS

对照 `build/_baseline_md5/base_md5_174.txt`（1.74 起沿用的 351 条 md5），
`OMP_NUM_THREADS=1` + `OPENBLAS_NUM_THREADS=1`，MPV 算例（380 面板，43 频 × 5 浪向）：

```
current files: 351 / 351      only in reference: 0      only in current: 0
DIFFERENT: 1  ->  logfile.txt   （时间戳 + 版本串，历来如此）
VERDICT: PASS
```

`[green-lib]` 那行只写 stdout，不进任何结果文件；`logfile.txt` 的差异在 1.75 时同样存在。

### 3.2 route A：`TestCases/5_QuickTests` 1–4 号（无限/有限水深 × 对称/非对称）

下表是 `max|Δ|` 相对各自文件峰值的**相对差**：

| 算例 | 激励力 | 绕射力 | A/B 系数 | Forces.dat |
|---|---|---|---|---|
| 无限水深 · 非对称（36 面板） | 0 | 0 | 1.1E-07 | 6.6E-08 |
| 无限水深 · 对称（18+镜像） | 0 | 0 | 0 | 1.3E-07 |
| 有限水深 · 非对称（36 面板） | 0 | 0 | 0 | 7.4E-08 |
| 有限水深 · 对称（18+镜像） | 0 | 0 | 5.7E-08 | 2.1E-07 |

对称与非对称**同量级**（≤2.1E-07）⇒ 镜像折叠对换核误差没有贡献，与 11-22 的结论一致。

### 3.3 route A：MPV 实船算例（366 个产物文件）

| 相对差区间 | 文件数 |
|---|---|
| 逐字节相同 | 27（`mesh/*`、`Mechanics/*`、`results/FKForce.*`、`Summary.dat` 等 preProc/FK 产物，本就不碰 Green 函数） |
| 1E-7 ~ 1E-6 | **334** |
| 1E-6 ~ 1E-5 | 3（`Fe.dat` 1.5E-6、`CA.dat` 1.1E-6、`CM.dat` 4.9E-6） |
| 1E-5 ~ 1E-4 | 1（`Motion/RAO.dat` 2.2E-5，**只出现在相位列**；同一行幅值差 1E-7） |
| > 1E-4 | 0 |

关键工程量：`Forces.dat` 2.5E-7。`A/B 系数`、`CM` 这类由表插值直接决定的量在 1E-6 量级，
`Fe`/`RAO` 经过积分与求解后误差没有放大。

### 3.4 route A：二阶 QTF（MPV，30 个径向频率，13 950 行 × 55 800 个数值）

| 量 | max\|Δ\| | 相对峰值 | NaN |
|---|---|---|---|
| 总 QTF · 模 | 2.4E-02 | **1.2E-06** | 0 |
| 总 QTF · 相 | 3.1E-02 | 1.2E-06 | 0 |
| DUOK · 模 | 2.4E+02 | 1.2E-06 | 0 |
| HASBO · 模 | 2.0E+01 | 2.0E-06 | 0 |
| HASBO · 相 | 8.0E+01 | 1.1E-06 | 0 |

**0 个 NaN**：`X0` 修复在 1.75 树里，本版没有回退它，对角项 `delk` 精确为 0。
`QTFpreProc` 与一阶共用 `VAV/VNSINFD/VNSFD`，内核选择自动继承——本版在 `QTF/PreProcessor`
与 `QTF/All` 各加源清单，**数值代码 0 行**。

### 3.5 耗时（单线程，MPV）

| 阶段 | native | route A |
|---|---|---|
| 一阶全链（NemohAll） | 12 s | 12 s |
| 二阶全链（QTFall，30 频） | 21 s | 21 s |

route A 在本机基本免费（lib 的 APD 表启动时建一次，逐点查表与 native 同阶）。
route B 在早前 SOFTWIND 算例上是 **4.2 倍**（805 s vs 195 s），这也是它只作诊断的原因之一。

### 3.6 全链复核：`TestCases/testMPV`（1132 面板 / 43 频 / 9 浪向 / 近+远+QTF）

单线程、`OMP_NUM_THREADS=1` + `OPENBLAS_NUM_THREADS=1`；算例周期 3.5–30 s，QTF 取 `Contrib = 2`。

| 检查 | 结果 |
|---|---|
| 默认内核 vs 1.75 定版 | **689 个文件 0 差异**（仅 `logfile.txt` 版本串不同） |
| route A：一阶力（激励 / 绕射，复数量） | **8.3E-07 / 7.5E-07** |
| route A：附加质量阻尼 / FK 力 | 3.7E-07 / 3.8E-07 |
| route A：漂移力（远场 / 近场 / 合成） | 1.2E-05 / 3.8E-06 / 3.8E-06 |
| route A：RAO（6 DOF × 9 浪向） | 2.3E-06 |
| route A：QTF（差频 DUOK / Pinkster / 和频） | 8.9E-06 / 3.7E-05 / 5.3E-06，**0 NaN**（51 084 行 × 4 表） |
| 耗时 | 一阶 67 s = 67 s；二阶 102 s = 101 s（无差异） |

报告：`TEST_testMPV_core1.01.md`（文字版）、`REPORT_testMPV_core1.01.html`（含 RAO / 附加质量 / 激励力 /
漂移力 / QTF 热图，自包含 4.7 MB）。注意该算例网格**左右不对称**（`Symm = 0 1`），±90°/±45° 不互为镜像，
不能拿它做对称性校验。

## 4. 构建

```bash
export PATH="~/.conda/envs/nemoh-build/Library/bin:/path/to/conda/Library/bin:$PATH"
cmake <树根> -G "MinGW Makefiles" -DCMAKE_BUILD_TYPE=Release \
      -DCMAKE_POLICY_VERSION_MINIMUM=3.5 \
      -DCMAKE_AR=".../x86_64-w64-mingw32/bin/ar.exe" \
      -DCMAKE_RANLIB=".../x86_64-w64-mingw32/bin/ranlib.exe"
cmake --build . --parallel 1
```

- 默认只出 **`bin/NemohAll.exe` + `bin/QTFall.exe`**（`NEMOH_STAGE_EXES=OFF`），全量 **1 min 02 s**。
- `-DNEMOH_STAGE_EXES=ON` 时 9 个目标（`mesh/preProc/solver/postProc/QTFpreProc/QTFsolver/QTFpostProc` 等）
  全部通过，**2 min 58 s**。
- **源码路径不能含中文**：`mingw32-make` 会报 `No rule to make target`，必须复制到
  `build/src_core101` 之类的 ASCII 路径再配置。
- conda 的 cmake 不指定 `CMAKE_AR`/`CMAKE_RANLIB` 会得到 `CMAKE_AR-NOTFOUND`。

本版随附二进制（`bin/`）：

| 文件 | 大小 | md5（2026-11-25 15:06 重建） |
|---|---|---|
| `NemohAll.exe` | 2 964 951 | `975beafa07db81b3817173ea89f21567` |
| `QTFall.exe` | 2 876 268 | `d56327e1bd8675048aae566cfc4cd394` |

2026-11-25 09:27 首次构建的二进制 md5 为 `a7597adf…` / `e969347e…`，已备份到
`_backup_20261125_1505_core1.01_before_rebuild/`。两次构建源完全相同
（928 个文件 md5 逐一对齐，0 差异），产物大小一致，但 **PE 头时间戳不同 ⇒ md5 不同**；
在 `MPV` 上重跑，689 个结果文件与旧版、与 1.75 定版**均逐字节相同**。

注意：`exe` 的 md5 **不能当作"零影响"判据**——多链了 lib 的六个目标文件，而且同一份源码在
不同构建目录下链接出的二进制也不相同（实测两个构建目录给出两组 md5，数值结果完全一致）。
判据是 §3.1 的 351 文件。

## 5. 已知限制 / 待办

| 项 | 状态 |
|---|---|
| route B（波部也换 lib） | 保留但**不要投产**：lib 的 328×46 表比 native 的 676×124 粗，一阶差 1.3E-02、二阶差 1.2~1.8E-02，最低频对角项会爆 1E+20 |
| APD 表精度上限 | route A 的 1E-6~1E-5 差主要来自 **native 用 `REAL(4)` 累加 251 项**（lib 用 `REAL(8)`）。想再提精度，改 `FILL_APD_NATIVE` 的累加器即可，不必换核；但那会动 APD 表值 ⇒ 必须重跑基线 |
| 含 HASFS 的 QTF 验收 | 本版只跑了 MPV 30 频（`Contrib=3`，但自由面网格参数为 0，实际只有 DUOK+HASBO）。含 HASFS 的 SOFTWIND 算例在 11-25 的专项测试过线（总 QTF 1.6E-05~1.9E-05），本版未重跑 |
| `VNSFD_LIB` 相关死代码 | `WAVE_FINITE_LIB` / `APD_TABLE_LIB_N` 只被原来的交叉校验驱动使用，本版没带 `test/` 目录，这两个入口不再被调用（保留以便复查） |
| 二进制分发 | 本仓库不提供预编译二进制。GPLv3 允许分发二进制，但必须同时提供 Corresponding Source |

## 6. 回滚

- 结果层面：不设 `NEMOH_GREEN_LIB`（或任何环境变量都不写）即回到 1.75 行为，**不需要回退源码**。
- 版本层面：`Nemoh_OMP1.75` 原样保留；本版相对它只多了 7 个源文件，
  改回 4 个源文件 + 4 个 CMakeLists 即可。

## 7. 许可证与第三方组件（core1.01.1 补充）

### 7.1 换核不改变整体许可 —— 先把结论说清

本程序是 NEMOH 的衍生作品，**整体按 GNU GPL v3（或更高版本）分发**。把 Green 核换成
Apache-2.0 的 libDelhommeau **不会**使程序整体变为 Apache-2.0，也不可能因此闭源：

| 代码 | 数量 | 行数 | 占比 | 许可 |
|---|---|---|---|---|
| 带 GPLv3 许可头的 `.f90` | 65 个 | 27 233 | 89.4% | GPLv3 or later |
| `libDelhommeau/src/*.f90`（未修改；4 个带 Apache 头，`float64.f90` 7 行无头） | 5 个 | 783 | 2.6% | Apache-2.0 |
| 无许可头的其余文件（`MBESSEL`、`MROMBERG`、`linear_interpolation_module`） | 3 个 | 2 442 | 8.0% | 随整体 GPLv3；其中 `linear_interpolation_module` 原作者声明 BSD |
| 合计 | 73 个 | 30 458 | 100% | **GPLv3** |

表内数字是发布版的实测（删掉 `external/` 死代码、并给 9 个新增文件补上许可头
之后重算）。此前一版写「61 个 / 27 168 行 / 82.6%、合计 87 个 / 32 900 行」，
那包含了已删除的 GMRES 三个 `.f`、`matrices.f90` 与未补头的文件；核对过程见 §9.9。

兼容性是单向的：Apache-2.0 组件**可以**进入 GPLv3 工程整体分发，反向不成立。
**换核改变的是"这 3% 由谁授权"，不改变"整个程序适用哪个协议"。** 想改整体许可，
只有版权人（LHEEA / École Centrale de Nantes）另行授权这一条路。

### 7.2 对外分发 exe 的义务（GPLv3 §6）

只要把 `NemohAll.exe` / `QTFall.exe` 交到第三方手上，就构成 GPLv3 的 convey，
**必须同时提供 Corresponding Source** —— 本版（含全部修改）的完整源码与构建脚本，
不是上游原版。§6 的五个子项可归纳为三种做法：

- 随安装包附带源码（`6a`）；或
- 在同一处提供等价下载，exe 与源码包并列即可，不强制客户下载源码（`6d`）；或
- 提供三年有效的书面报价（`6b`）。

**不得只发二进制。** 违反则 §8 自动终止授权，此后连分发该程序的资格都没有。

### 7.3 本版已补的合规项

| 项 | 位置 | 依据 |
|---|---|---|
| 第三方组件声明 | 树根 `THIRD_PARTY_NOTICES.txt`，预编译包内也带一份（`bin/` 已在 §9.2 删除） | Apache-2.0 §4(a)、BSD-3、GCC RLE |
| 许可证副本 | 仓库 `licenses/`：Apache-2.0、OpenBLAS 的 BSD-3、GCC RLE；随 Release zip 一同分发 | 各许可条款要求分发目标码时提供副本（§9.9 第 5 条） |
| 启动横幅许可声明 | `Common/MReport.f90`：GPLv3 / 无担保 / 可再分发 / 须附 Corresponding Source，并列出 libDelhommeau 的 Apache-2.0 归属 | GPLv3 §5(d)，许可证附录建议终端程序启动时打印 |
| 版本串 | `Nemoh_OMP_core1.01` → `core1.01.1` | 使带声明的二进制与 core1.01 不同名，避免混淆 |

**数值零改动**：本节只改启动横幅文本与新增声明文件，`NEMOH_GREEN_LIB` 任意取值下的
数值路径均未触碰；`DB\MPV` 全链复跑与 core1.01 逐字节相同（`logfile.txt` 除外，
版本串与新增声明行必然不同）。

---

# 1.75 — 2026-11-19

**状态：定版**（2026-11-19 生成快照，918 个源文件 md5 逐字节复核通过）。
1.75 为定版基线，其后的开发（1.71 → core1.01）均在其之上累积。

`Solver/NEMOH.f90` 的**内容与 1.73 逐字节相同**（11-18 那轮水线直接解改动已完全回退），
本版只把它的行尾从 CRLF 改回 LF，因此它不再出现在差异表里。

**求解内核（Green 函数、LU/BLAS、BEM 主循环、KOCHIN、QTF 全部）本版未改一行。**
改变的只有两处：近场漂移力水线项的坐标参数化（§1.1，默认值变化）与一阶结果的相位列
（§1.4，只在显式开启时）。组合输出（§1.3）是**新增文件**，两个原始 `.tec` 逐字节不变。

## 0. 一句话概括

1.73 解决了"近场 α 项该留哪个分量"；1.75 解决的是**"结果从哪里取、以谁为参考"**三件事：

1. 近场水线外推链的横坐标从**弦投影**换成**壁面弧长**（弦长把壁面距离低估 9 %，是白白丢掉的精度）；
2. 让模型文件自己声明"**只算静水力**"（`Hydrostatic = 2`），不必依赖调用方记得加 `--upto=pre`；
3. 把「**远场水平三分量 + 近场垂向三分量**」做成程序内置的一次性输出（`Near-field = 2`），
   并把一阶结果的相位参考可选地平移到**重心**（`phase refer 1`），使 NEMOH 与 AQWA 的相位可以直接对表。

另有一轮**已实现、已实测、已回退**的"水线点势直接求解"，只把归因记录留在文档里（§1.5）。

## 1. 相对 1.73 的改动

### 1.1 近场水线：弦投影 → 壁面弧长（`postProcessor/MPP_NearField.f90`）

term I 在每条水线边上把扰动势外推到自由面，用的是沿面板链的二/三次 Lagrange 公式，
链的横坐标原本是**相邻面板中心的直线距离（弦长）**。对带外飘的船型，弦从壁面"切"过去，
把真实壁面距离低估 **9 %（MPV 中位）／8~10 %（SEMI、CFPSO）** —— 相位 `k·s` 因此系统性偏小。

现改为沿壁面的折线长：

```text
P -> c1 -> mid(共享边) -> c2 -> mid(共享边) -> c3
```

入射波仍在积分点上精确取值，不受影响（它不经过这条链）。

开关（环境变量，默认值本版变了）：

| `NEMOH_NF_WLPARM` | 含义 |
|---|---|
| `0` | 弦投影 —— **1.73 行为**，逐位回退用 |
| `1` | **默认**，壁面弧长 |
| `2` | 弦投影 + 把共线门限 `al ≥ 0.7` 放宽到 `al ≥ 0` |
| `3` | 弧长 + 放宽门限 |

**bit 2 禁止使用**：放松门限后 MPV 的二次外推覆盖率从 68 % 升到 100 %、权重最大值只从 2.51 升到 3.43，
看起来无害，实测却把 near/AQWA Fx 从 2.684 % 拉到 **5.367 %**、near/far Fx 从 3.285 % 拉到 6.382 %。
权重小不等于外推方向对，`al` 门限带物理含义。bit 2 只为诊断保留。

**实测（MPV，43 频 × 9 向；同一算例、同一网格、只换水线参数化）**：

| 口径 | Fx | Fy | Mz | 三分量合计 |
|---|---|---|---|---|
| 近场 vs 远场（内部一致性，MAE/近场峰值 %） | 3.285 → 3.281 | 3.874 → **3.766** | 7.968 → **7.738** | 5.043 → **4.928（−2.3 %）** |
| 近场 vs AQWA 近场 | 2.684 → 2.685 | 3.644 → **3.536** | 4.927 → **4.622** | — |
| 远场 vs AQWA 远场 | 0.204 → 0.204 | 0.110 → 0.110 | 5.515 → 5.515 | 三项 **±0.000** |

- `Farfield_Force.tec` 的 md5 **一字未变**（`db8393654ac2`）—— 证明改动只落在近场的水线项，没有越界。
- 改善按频段分布：**短波（T < 8 s）14.581 → 14.110（−3.2 %）**，中波 −0.004，长波 +0.010（数值噪声）。
  最佳点在 T = 4.0 s（−7.8 %）。
- 近场 vs AQWA 的 Fz/Mx/My 回升 2~9 %（0.776→0.844 / 1.766→1.790 / 2.104→2.140）：
  这三项**没有远场裁判**，AQWA 自身的垂向近场更粗，不能据此判为变差。
- **唯一退化是 T = 3.5 s（合计 +4.7 %，其中 Fy +47.6 %）**：那里 `k·δs > 1`，三面板二次外推本身已失效，
  把 `s` 放大 10 % 只会让权重更失衡。属外推模板在极短波失效的暴露，不是弧长算错。
- 与"全域网格加密"**不叠加**：弧长修的是横坐标，加密修的是面板离散，两者收敛到同一处剩余误差
  ⇒ 弧长是加密的廉价替代（加密要 16 倍算力）。
- 另一算例 CFPSO：Fx −7.7 %、Fy −7.4 %。

报告：`MPV_近场漂移力_1.73_vs_1.74_2117.html`（含对上一版报告
"分周期合计虚高 5~6 倍"的显式更正：错因是把 `[Fx,Fy,Fz]` 的峰值数组按 `(Fx,Fy,Mz)` 配对）。

### 1.2 `Hydrostatic = 2`：模型文件自己说"只算静水力"

静水力开关原来是 0/1（跳过 / 计算）。本版加 `2 = 计算并在 preProc 结束后停止整条链`：

```text
--- Hydrostatic ---
2        ! 0,1,2=[ skip, compute, compute only ]
```

实现上没有把"停止"塞进静水力阶段，而是拆成两件事：

| 层 | 做什么 |
|---|---|
| `Common/MNemohCal.f90` | 读 0/1/2（`CHECK_SWITCH` 加可选上界，其余 0/1 开关行为不变），把结论写进模块变量 `STOP_AFTER_PRE`；非法值报 `ERROR: hydrostatic = 3 ; expected 0 (off), 1 (on) or 2 (on, then stop).` |
| `Mesh/hydrostatic_cal.f90` | 只按 `== 0` 判定跳过，`1` 与 `2` 走同一条路径（单跑静水力阶段时两者行为完全一致） |
| `preProcessor/Main.f90` | 报告 `hydrostatic on (flag 2: hydrostatics only)` + 一句"后续阶段不启动" |
| `SolverAll/NemohMain.f90` | `RUN_PRE()` 返回后读 `STOP_AFTER_PRE`，打印原因并 `STOP`（裸 `STOP` 而不是 `STOP 0`：gfortran 会把停止码回显成"失败"的样子，裸 `STOP` 仍返回 0） |

**`2` 压过命令行**：`.cal` 里写 2 时，即使传了 `--upto=solver` / `--upto=post` 也不继续。
两者要的是同一件事，取更严格的那个，语义上不会互相矛盾。数值零影响，只是不启动 solver / postProc。

### 1.3 组合输出：`Near-field = 2` → `results/Drift_Force_unified.tec`

近场开关从 0/1 扩成 0/1/2：

```text
0   ! 不算近场
1   ! 只算近场（1.0 ~ 1.74 行为，两个原始 .tec）
2   ! 算近场 + 组合输出            <- 新增
```

`2` 的语义 = **照常**写 `Nearfield_Force.tec` 与 `Farfield_Force.tec`（逐字节不变），
再额外写一个 `results/Drift_Force_unified.tec`：

```text
Fx, Fy, Mz  <- 远场（Kochin / 动量通量）
Fz, Mx, My  <- 近场（Pinkster 压力积分）
```

**为什么这样切**（四源对比的定量依据，MAE 分母 = 四源联合峰值，`MPV_漂移力_四源对比_远近场QTF_AQWA_1119.html`）：

| 分量 | 近↔远 | 近↔AQWA近 | 远↔AQWA远 | 判决 |
|---|---|---|---|---|
| Fx | 3.32 | 2.74 | **0.14**（r = 1.000） | 远场有独立裁判，近场唯一离群 |
| Fy | 3.78 | 3.55 | **0.10**（r = 1.000） | 同上；AQWA 站队远场（0.33）而非近场 |
| Mz | 8.12 | 4.90 | 4.46（r = 0.168） | 远场没有裁判，但近场有斜浪假峰（见下），取远场 |
| Fz | — | 3.56 | — | **只有近场**，且 `n_z=0` 已被 AQWA 独立证实（QTF↔AQWA 0.655~0.857） |
| Mx | — | **1.16**（r = 0.869） | — | 只有近场，且与 AQWA 高度一致 |
| My | — | **2.27**（r = 0.984） | — | 同上 |

两条硬事实支撑这个切法：

1. 远场 Fx/Fy 与 AQWA 远场的交叉验证是 **0.14 % / 0.10 %、相关 1.000** ⇒ 远场实现无误；
2. 近场 Mz 在 `β = ±45°`、`T = 10.0~10.5 s` 给出 `1 206 689 / 1 117 927 N·m`，而另外三个源都在
   `0.8~1.5×10⁵`，**差 8~75 倍**（QTF↔AQWA 的 Mz 只有 0.98 %、相关 0.982）⇒ 近场 Mz 不能用。

**实现要点**：

| 位置 | 改动 |
|---|---|
| `Common/MNemohCal.f90` | `CHECK_NEARFIELD_SWITCH`（0/1/2）+ `CHECK_NEARFIELD_COMBINE`（整块读完后检查：`2` 必须配 far=1 与 RAO=1，否则读文件阶段就报错，不是跑完才静默不写） |
| `preProcessor/Main.f90` | `mesh/Nearfield.dat` 由 `== 1` 改为 `/= 0`，否则求解器不落 `PanelVelocity.dat`，组合没有输入 |
| `postProcessor/Main.f90` | 远场/近场子程序多一个可选 `DRIFT_OUT` 内存出口；近场条件 `== 1` → `/= 0`；末尾调用组合写出；删除策略改为「**能重算才删**」 |
| `postProcessor/MPP_FarField.f90` | 可选 `DRIFT_OUT`（不传时逐字节不变） |
| `postProcessor/MPP_NearField.f90` | 可选 `DRIFT_OUT`；`SETUP_DOF_GEOMETRY` 改 PUBLIC，组合模块靠它取得与 `Nearfield_Force.tec` **同一个**力矩参考点 |
| `postProcessor/MPP_DriftCombine.f90`（新，248 行） | 只用内存里的两套结果，不重读 `.tec`（避免 8 位有效数字的二次舍入）；远场 Mz 按 `M_C = M_O − r×F` 平移到 COG；多体退化为一个总量块（远场无法按体分解） |

**实测（MPV，43 频 × 9 向，单体，COG (0,0,2)）**：

| 检查 | 结果 |
|---|---|
| `near=1` vs `near=2` 的 `Farfield_Force.tec` / `Nearfield_Force.tec` | md5 各自相同（`b3637984` / `83f7cc13`）⇒ **新开关只多写一个文件** |
| 与 `tools/nemoh_drift_unify.py` 逐点比（9 区 × 43 行 × 6 分量） | **全部 max\|Δ\| = 0**（仅 w 列 6 vs 7 位小数） |
| 分量来源 | 水平三列 ≡ Farfield 对应列；垂直三列 ≡ Nearfield 对应列（逐点 0 差） |
| Mz 平移 | MPV 的 COG 在 z 轴上 ⇒ 平移 0；把 COG 改 `(12.5, −7.0, 2.0)` 复跑，恒等式 `Mz_u = Mz_f − (x_c Fy − y_c Fx)` 残差 **2.0e-7 相对**（8 位有效数字的舍入极限），最大平移量 4.63e6 N·m |
| 非法组合 | `2` + `far=0`、`2` + `RAO=0` 均在 preProc 第一秒报错退出 |
| postProc 重跑（hand-over 文件已消费） | 提示 `an existing Drift_Force_unified.tec is kept unchanged` 并保留旧文件；把开关改回 0/1 时才删除 |
| 351 文件基线 | 只有 `logfile.txt` 不同 |

### 1.4 一阶相位参考：`phase refer 0/1`

后处理块 `output freq type` 之下新增一行（**可省略，省略即 0**）：

```text
1     ! output freq type, 1,2,3=[rad/s,Hz,s]
0     ! 0,phase refer to origin; 1,phase refer cog     <- 新增
----- QTF--------------------
```

`0` = 原点（NEMOH 历史行为）；`1` = 各体重心（`COG, X, Y, Z` 的前两个数）。AQWA 的相位以重心为零点，
所以 `1` 是让两者的相位能直接对表的那一档。公式（Nemoh 入射波为 `sin(k·wbar − ωt)`，符号已用实测确认）：

```text
phase_cog = phase_origin + k·[(xG − Xeff)·cosβ + (yG − Yeff)·sinβ]
```

`k` 由与求解器同一条色散关系解出（`Fun_inverseDispersion`）。

| 跟随相位参考 | 不跟随（以及原因） |
|---|---|
| `Motion/RAO.dat`、多体 `RAO_b<k>.dat`（deg） | `Farfield_Force.tec`、`CA/CM.dat`、`Kh/Km.dat` —— 漂移力/附加质量是实数 |
| `ExcitationForce.tec`、`DiffractionForce.tec`（rad） | `FKForce.tec`、`Kochin.dat`、`PanelVelocity.dat` —— 内部交接，旋转会被二次平移 |
| `Fe.dat`（deg）、`Excitation_b<k>.tec` | 压力/自由面场文件、`IRF*.tec`、QTF 输出 |

**关键设计：只在写文件那一刻平移相位列，内存里的 `Results`/`RAOs` 不动。**
因为远场总 Kochin 函数 `Htot = i·H_D + Σ ω·ξ_j·H_Rj`，若只旋转 `ξ_j` 而不转 `H_D`，`Htot` 不再是整体乘相位，
漂移力会变。实测远场文件逐字节相同，这条保住了。也只改相位列、不乘复数因子，幅值才不会有末位抖动。

实现位置：`Common/MNemohCal.f90`（`TOptOutput%PhaseRef` + `READ_PHASE_REF`，按"值个数"区分新行与 `----- QTF` 表头）、
`Common/Environment.f90`（`Phase_Ref_Shift` / `Shifted_Phase`，位移为 0 时逐位返回原 `ATAN2`）、
`Common/Results.f90`（`DPH(Nw,Nbeta,Nbody)`，四个写出点 + `WRITE_MULTIBODY_SPLIT`）、
`postProcessor/MPP_Compute_RAOs.f90`（`SAVE_RAO` 改收二维 `IndxForce`，因为要按体取 COG；
`DPH` 按 `MAXVAL(IndxForce(:,2))` 分配，不能用 `Nintegration/6`——某体 DOF 少于 6 时那个商偏小会越界）。

**实测（43 频 × 9 向，只切开关）**：

| 检查 | 结果 |
|---|---|
| 整行不存在 / 写 `0` / 写 `1`（COG 在 z 轴 ⇒ 平移应为 0） | **660 个产物逐字节相同** ⇒ 老 `Nemoh.cal` 完全兼容、默认不变 |
| COG `(12.5, −7, 2)` 写 1 vs 0，`Motion/RAO.dat` 相位差 vs `k·r_c` | 2322 个相位残差 **≤1.28e-3 rad**，全部来自频率列 `F10.3` 的量化，超差 0 |
| 同上 `Excitation/DiffractionForce.tec` | 残差 **≤2.62e-6 rad**（`E14.7` 的舍入极限） |
| 同上 `Fe.dat` | 残差 **≤2.63e-4 rad**（相位列只有 `F7.2`，即 0.01°） |
| 上述四个文件的**幅值列** | 差 **0.0**（逐位不变） |
| `Farfield_Force.tec` / `CA` / `CM` / `Kh` / `Km` | **逐字节相同** |
| 351 文件基线 | 只有 `logfile.txt` 不同 |

文档：`PHASE_REFERENCE.md`（推导、跟随即不跟随清单、验收数据、已知缺陷）。

### 1.5 已实现并回退：水线点势直接求解（只留归因记录）

11-18 曾把 term I 的水线点势从"沿壁面外推"改成"直接解"（复用 QTF 的自由面积分通道）。
自检证明求值器本身无误（8 个面板中心 `VAV(0,·)+VNSFD(0,·)` 与缓存 `FSP1(I,J)+VNSFD(I,·)` 残差**严格 0.0**），
真正缺陷是取值只取了绕射列：`WLPHI` 按 BEM 问题逐列存，而 `PANEL_PHI = φ_diff + Σ_j(−iω·RAOs)·φ_rad`。
长波端辐射/绕射近乎相消（残差 2 %），取一列就丢掉整个相消结构 ⇒ T = 30 s 的 |φ_d| 中位
只绕射 2.325 vs 叠加 0.0482，**差 47 倍**。

补上叠加后实测（对远场，MAE/峰值 %）：Fy 3.115 → **2.724**、Mz 10.948 → **10.296**、Fx 5.849 → 6.043
（改善集中在 T = 4.5~7 s，T = 5 s 的 Fy 18852 → 3557 N/m；代价是短波 Fx 差约 10 %）。

**该通道已于 2026-11-18 23:10 整体回退**（`build/backup_wlf_20261118/` + `revert_nearfield2.py`），
本版源码里**不存在** `WLFIELD` / `WLN3ZERO` / `WL_SELFCHK` / `WLPF` 任何痕迹；
`Nearfield_Force.tec` md5 回到 `d386d2d9`、`Farfield_Force.tec` `682eb0a0`，与回退前产线逐字节一致。
保留它的理由只有一个：**它推翻了 1.73 文档 §13 的结论** —— 原文把"水线直接解显著变差"当成物理结论，
实际是漏辐射叠加的取值缺陷。归因记录见 `NEARFIELD_FORCE.md` §16，要重做按 §16.4 的代码片段即可。

### 1.6 下游调用方的接口约定（不在本仓库内）

| 参数 | 界面 | cal 写出 | 读回 |
|---|---|---|---|
| `near_combine`（默认 False） | 勾选框「组合远场+近场」，远场/近场没有同时开时置灰 | 近场行写 `2`，否则 `1` | `value == 2` |
| `phase_ref_cog`（默认 False） | 勾选框「相位参考重心 COG」 | 写 `1` / `0  ! 0,phase refer to origin; 1,phase refer cog` | `'phase refer' in 注释`（行首是数值，不能用 `startswith`） |

两个键都加进了 `_INPUT_KEYS`，否则 GUI 存盘时会被连同其他输入一起丢掉、悄悄改回默认。
cal 往返实测：写 2 → 读回 `near_field=True, near_combine=True`；关掉 → 写 1。

### 1.7 文档、版本字符串与小修

- **新增** `PHASE_REFERENCE.md`；`NEARFIELD_FORCE.md` 新增 §14（水线法向竖直分量清零，复刻 QTF 的 `N(3)=0`）、
  §15（DUOK 为什么对远场更准，定量归因）、§16（水线直接解的缺陷与回退）、§17（组合输出），
  §13.6 追加"结论作废"标注。
- `PREPROC_HYDROSTATIC_ANALYSIS.md`、`MERGE_BEM_STAGES_IMPLEMENTATION.md` 补 `Hydrostatic = 2` 的语义与实现分层。
- **70 个 `.f90` 的 `Series` 行**：`1.0 ... 1.72, development of 1.73` →
  `1.0 ... 1.74, development of 1.75`（纯注释，字节数相同，行尾不动）。
- `SW_TITLE` → `NEMOH / Nemoh_OMP 1.75`，启动块 `Extended and maintained as Nemoh_OMP 1.0 ... 1.75.`。
- `tools/nemoh_drift_unify.py`：修一个真 bug —— 它把 mesh 名后第一行当 COG，而 简化布局的 cal
  中间多一行 `点数 面板数`（2 个数），直接崩 `expected 3, got 2`；改为"向后找第一条恰好 3 个数的行"。
- `Solver/NEMOH.f90`：内容与 1.73 相同，行尾由 CRLF 改回 LF（与库内其余文件一致）。

## 2. `Nemoh.cal` 新增语法一览

```text
--- Post processing -------
0  0   0            ! IRF calculation ...
0                   ! Show pressure
1                   ! Far-field (Kochin spectra), 0 no calculation, 1 calculated
2                   ! Near-field (pressure integration), 0 no calculation, 1 calculated, 2 combine far and near result
0 0 0 0             ! Free surface elevation ...
1                   ! Response Amplitude Operator (RAO), 0 no calculation, 1 calculated
1                   ! output freq type, 1,2,3=[rad/s,Hz,s]
1                   ! 0,phase refer to origin; 1,phase refer cog
----- QTF--------------------
```

| 改动 | 取值 | 是否可省略 | 省略时 |
|---|---|---|---|
| 近场开关 | `0` / `1` / `2` | 是（1.0 起就是可选行） | `0` = 不算 |
| 相位参考 | `0` / `1` | 是（**新增行**） | `0` = 原点 |
| `--- Hydrostatic ---` | `0` / `1` / `2` | 是 | `1` = 算且继续 |

近场开关写 `2` 时若 far ≠ 1 或 RAO ≠ 1，**读文件阶段**就报错（不是跑完才不写）：

```text
ERROR: near-field = 2 (combine) needs "Far-field" = 1 and "RAO" = 1 in Nemoh.cal
       Far-field is 0 ; set it to 1, or set the near-field switch back to 1.
```

## 3. 数值影响一览

| 模块 | 1.75 是否改变结果 | 说明 |
|---|---|---|
| BEM 求解（A/B 矩阵、激励力、RAO） | **否** | 相位列仅在 `phase refer = 1` 时平移，幅值逐位不变 |
| 静水力 | **否** | `2` 只是"算完就停"，不改进计算 |
| 远场漂移力 | **否** | 逐字节相同（md5 `db8393654ac2` 哨兵） |
| 近场漂移力 | **是（默认值变化）** | 水线横坐标弦长 → 弧长；`NEMOH_NF_WLPARM=0` 回退 1.73 |
| `Drift_Force_unified.tec` | **新增文件** | 只在近场开关 = 2 时出现 |
| QTF | **否** | QTF 代码本版未改（只有 `Series` 注释行） |
| 控制台 / `logfile.txt` | **是** | 版本串 1.75、`hydrostatic (flag 2)` 提示、组合输出报告行 |

## 4. 验证记录

| 项目 | 方法 | 结果 |
|---|---|---|
| 351 文件基线 | `mpv_chk` 同算例、新 exe、`OMP_NUM_THREADS=1` + `OPENBLAS_NUM_THREADS=1`，对照 `mpv_base174/base_md5_174.txt` | **351 个数值文件逐字节一致**，唯一不同 `logfile.txt`；`base_regress2.py` 报 `DIFFERENT: 1 (logfile.txt)` |
| 版本串 | exe 内嵌字符串扫描 | `NemohAll` / `QTFall` 均含 `Nemoh_OMP 1.75`，**不含** `1.73` |
| 组合输出 | near=1 vs near=2 单侧 A/B | 两个原始 `.tec` md5 相同；新增文件与 `nemoh_drift_unify.py` 逐点 max\|Δ\| = 0 |
| 组合输出·参考点 | COG 改 `(12.5, −7, 2)` 复跑 | 平移恒等式残差 2.0e-7，最大平移 4.63e6 N·m |
| 相位参考 | 5 个算例（无行 / 0 / 1 / COG 偏移） | 660 文件逐字节相同（平移为 0 时）；偏移时残差见 §1.4，幅值差 0.0 |
| 弧长参数化 | MPV 1.73 vs 1.74 两套 results | 见 §1.1；远场 md5 未变 |
| 快照完整性 | 918 个文件 md5 对照工作目录 | 918/918 一致，0 缺失 0 多余 |
| 编译 | `cmake --build . --parallel 1`（Release + gfortran，全量重编） | 全部 `Built target`，无 error（仅有 QTF 段既有的 `Unary operator following arithmetic operator` 警告） |

> **口径提醒**：要求"逐字节一致"必须固定 `OMP_NUM_THREADS=1` + `OPENBLAS_NUM_THREADS=1`。
> `build_master` 的 `NEMOH_OPENMP=ON`，多线程归约顺序不定，同一个 exe 连跑两次也会有 1e-6 级差异。

## 5. 构建与部署（2026-11-19）

```bash
export PATH="~/.conda/envs/nemoh-build/Library/bin:/path/to/conda/Library/bin:$PATH"
cd build/build_master && cmake --build . --parallel 1     # 全量重编，3 min 19 s
# 产物 -> build\output_master\*.exe
```

构建产物为两个主程序，md5 如下（指纹随构建环境变化，仅供比对）：

| 文件 | 1.73 定版（2026-11-17） | 1.75 前一部署件 | **1.75** |
|---|---|---|---|
| `NemohAll.exe` | `0f0059f4` | `41DC04EB` | **`27B8122A`** |
| `QTFall.exe` | `151cfab0` | `A4BCA6A5` | **`8B2C43D8`** |
| `postProc.exe` / `preProc.exe` / `solver.exe` | `588aa644` / `acad4383` / `557c995c` | — | 已编出（`393c55d0` / `2e07e1cb` / `ca34b19d`），未部署：调用方不调用 |
| `QTFpreProc` / `QTFsolver` / `QTFpostProc` | `3af998ed` / `21f10ee1` / `a8e5bc3d` | — | 已编出（`b2bd96d9` / `d8b5396a` / `b8fb797a`），未部署 |

## 6. 已知风险 / 待办

1. **`1.74` 没有独立快照目录**。弧长参数化（§1.1）在 11-17 晚完成、11-18 验证，当时只出了对比报告，
   没有生成 `Nemoh_OMP1.74`。本版把它与之后三项一起收口，所以版本号从 1.73 直接到 1.75。
   若需要"只有弧长"的历史态，把 `NEMOH_NF_WLPARM` 设为 `0` 即可得到 1.73 的近场数值。
2. **近场 Mz 的斜浪假峰未拆项**。`β = ±45°`、`T = 10.0~10.5 s` 近场 Mz 达 `1.2e6`（其余三源 `0.8~1.5e5`）。
   要归因需重跑 MPV 后处理并落 `nf_split.dat`，把值拆到 term I / II / III / α。注意现版 `nf_split.dat`
   是 **10 列**（term I 三分量在 10/11/12），1.73 文档里"列 10/11/12 = FIx/FIy/FIz"的旧口径已作废。
3. **`Fz / Mx / My` 仍只有近场**，没有独立裁判。AQWA 近场是唯一第三方，一致性 3.56 / 1.16 / 2.27 %。
4. **长波 `T > 15 s` 的 Fz**：AQWA 给的是 NEMOH/QTF 的约 2.0 倍（`T = 13 s` 已收敛到 0.98），机制未定
   ⇒ 该结论只对 `T ≲ 15 s` 成立。
5. **远场 Fx 在 `T < 5.5 s` 的锯齿**（66.6 → 77.2 → 82.0 → 80.7 → 84.3 → 90.4 kN 不单调）未判死，
   可把 Kochin 的 θ 采样从 145 加到 361 点验证。
6. **`beta = ******* deg`**：`ExcitationForce.tec` / `DiffractionForce.tec` / `Fe.dat` 的 Zone 标题用 `F7.3`，
   装不下 `-180.000` ⇒ 打印成星号。既有缺陷，改它会动 351 文件基线，本版未动。
   读这些文件时浪向要按 `results/index.dat` 的顺序对齐，不能从标题解析。
   组合输出文件 `Drift_Force_unified.tec` 的标题已用 `F9.3`，不受此影响。
7. **多体的组合输出只有一个总量块**（力矩绕网格原点）：远场是所有体 Kochin 函数的总和，无法拆体。
   与 `tools/nemoh_drift_unify.py` 的多体行为一致。
8. 本版只在 **MPV**（单体，1132 面板）上做了端到端实测；2body / cylinder_FPSO 未复测
   （弧长与相位两项改动都不触碰多体装配逻辑，但 `SAVE_RAO` 的签名变了，多体路径是走 `RAO_b<k>.dat` 分支，
   该分支只做了编译与单体验证）。

## 7. 回滚

1. **exe**：从对应版本的源码重新构建（本仓库不托管二进制）。
   `41DC04EB` / `A4BCA6A5` 是 1.75 前一部署件的 md5，供比对。
2. **源码**：各版差异见本文件记录。本仓库只含 core1.01.1 的源码，更早版本须另行获取。
3. **只要 1.73 的近场数值**：设 `NEMOH_NF_WLPARM=0`（弦投影）。
4. **只要两个原始漂移力文件**：`Nemoh.cal` 近场开关写 `1`（原 `2`）。
5. **相位回原点**：`phase refer` 写 `0`，或整行删掉（等价）。

## 8. 文件级变更清单（相对 1.73）

实质改动的 11 个源文件 + 1 个新模块：

| 文件 | 行数 1.73 → 1.75 | 改动摘要 |
|---|---|---|
| `postProcessor/MPP_NearField.f90` | 1237 → 1305 | 水线横坐标弧长参数化（`NEMOH_NF_WLPARM`，默认 1）；可选 `DRIFT_OUT` 出口；`SETUP_DOF_GEOMETRY` 改 PUBLIC |
| `Common/MNemohCal.f90` | 2086 → 2263 | 近场开关 0/1/2 + `CHECK_NEARFIELD_COMBINE`；`TOptOutput%PhaseRef` + `READ_PHASE_REF`；`Hydrostatic` 接受 2 + `STOP_AFTER_PRE`；`CHECK_SWITCH` 可选上界 |
| `postProcessor/Main.f90` | 250 → 301 | 远场/近场结果内存出口；组合写出与「能重算才删」；Options 段打印 `phase ref` |
| `Common/Results.f90` | 758 → 804 | `DPH` 相位偏移，四个写出点（`DiffractionForce` / `ExcitationForce` / `Fe` / `Excitation_b*`）与 `WRITE_MULTIBODY_SPLIT` |
| `Common/Environment.f90` | 326 → 372 | `Phase_Ref_Shift`（`k·r_c`）、`Shifted_Phase`（位移 0 时逐位等于 `ATAN2`） |
| `postProcessor/MPP_Compute_RAOs.f90` | 212 → 241 | `SAVE_RAO` 收二维 `IndxForce`（按体取 COG），相位列过 `Shifted_Phase` |
| `SolverAll/NemohMain.f90` | 142 → 168 | `Hydrostatic = 2` 时 `RUN_PRE` 后停止；用量说明同步 |
| `preProcessor/Main.f90` | 666 → 682 | `mesh/Nearfield.dat` 判定 `== 1` → `/= 0`；`hydrostatic` 三态回显；`2` 时提示后续阶段不启动 |
| `postProcessor/MPP_FarField.f90` | 432 → 445 | 可选 `DRIFT_OUT`（不传时逐字节不变） |
| `Common/MReport.f90` | 636 → 636 | `SW_TITLE` → 1.75、启动块版本句（同字节替换） |
| `Mesh/hydrostatic_cal.f90` | 1284 → 1288 | 仅注释：说明 `1`/`2` 走同一条路径，停止由驱动负责 |
| `postProcessor/MPP_DriftCombine.f90` | 新增 248 | `WRITE_COMBINED_DRIFT`：六分量组合 + 远场 Mz 平移 + 多体总量块 |
| 59 个 `.f90` | — | 只改 `Series` 行（同字节数替换） |

文档 3 改 1 增，工具 1 改：

| 文件 | 状态 |
|---|---|
| `PHASE_REFERENCE.md` | 新增（相位参考：推导 / 跟随即不跟随 / 验收 / 已知缺陷） |
| `NEARFIELD_FORCE.md` | 改（新增 §14 N(3)=0、§15 DUOK 归因、§16 水线直接解缺陷与回退、§17 组合输出；§13.6 标注作废） |
| `PREPROC_HYDROSTATIC_ANALYSIS.md` | 改（`Hydrostatic = 2` 的语义与实现分层） |
| `MERGE_BEM_STAGES_IMPLEMENTATION.md` | 改（`2` 压过 `--upto` 的理由） |
| `tools/nemoh_drift_unify.py` | 改（`read_nemoh_cal` 的 mesh/COG 解析 bug） |

构建脚本 2 改：

| 文件 | 改动 |
|---|---|
| `SolverAll/CMakeLists.txt` | 加入 `MPP_DriftCombine.f90` |
| `postProcessor/CMakeLists.txt` | 加入 `MPP_DriftCombine.f90` |

## 9. 公开发布（2026-11-25）

本版以独立 Git 仓库的形式公开发布。**参与编译与计算的代码与 `core1.01.1` 相同**，
整理只涉及文档、注释与仓库内容。

### 9.1 仓库只留 4 份文档

| 文件 | 作用 |
|---|---|
| `README.md` | 编译、`nemoh.conf`、两种 `Nemoh.cal` 布局、输出说明；开头是 GPLv3 §5(a) 要求的修改声明 |
| `CHANGELOG.md` | 本文件：版本提要 + 相对上游的改动 + 验收记录 |
| `LICENSE.txt` | GPLv3 全文（上游原样保留） |
| `THIRD_PARTY_NOTICES.txt` | libDelhommeau 的 Apache-2.0 归属声明 |

开发期另有 32 份分析、测试与审计文档，全部移出仓库（清单见 9.2）。它们记录的是
"当年怎么查出来的"，不是"拿到程序怎么用"；其中用户可见的结论已并入 `README.md`
与本文的版本提要，剩下的是单次诊断的定量细节。留在仓库里只会让第一次进来的人
分不清哪份该读。

### 9.2 删除清单

**大件与生成物**

| 删除项 | 体积 | 理由 |
|---|---|---|
| `Documentation/` | 8.2 MB | 上游 v3 的 LaTeX 手册源码。其输入格式章节仍以 `Mesh.cal` 与 `hydrosCal` 为准：前者在主链（`preProc` / `solver` / `postProc`）中已不再被读取——`Common/MNemohCal.f90:141` 明写 "Mesh.cal is no longer needed"，只剩可选的 `mesh` 生成器还认它；后者在 1.0 就并入了 `preProc`。留着等于给读者一份过时说明书 |
| `bin/` | 5.6 MB | 两个构建产物。本仓库不分发二进制 |
| `REPORT_testMPV_core1.01.html` | 4.8 MB | 内联 plotly.js 的生成报告，非源码 |
| `libDelhommeau-main/` | 121 KB | 上游仓库整包（含 benchmarks / examples）。编译实际使用的是 `external/libDelhommeau/`，两者重复 |
| `tools/apd_table_probe/`、`tools/qtf_table_probe/` | 小 | 开发期数值探针的源码与运行输出 |

**开发过程记录（11 份，151 KB）**：三轮健壮性审计（`ROBUSTNESS_AUDIT` / `_DEEP_DIVE` /
`_FIXES`）、三阶段合并（`MERGE_BEM_STAGES_FEASIBILITY` / `_IMPLEMENTATION`）、
`SOLVER_PERFORMANCE`、`OPENMP_TEST_REPORT`、`DOUBLE_PRECISION_TEST_REPORT`、
`MESH_REFINEMENT_STUDY`、`IMPROVEMENT_ROADMAP`、`FILE_ORGANIZATION`。
带日期与内部构建路径的工作日志；结论已散落在版本提要 1.0 / 1.6 / 1.7 / 1.71 各条。

**专题分析（21 份，293 KB）**：`NEARFIELD_FORCE` / `_ALPHA_DERIVATION` / `_DRIFT_ANALYSIS`、
`FARFIELD_FORCE`、`QTF_ASYMP_OVERFLOW` / `_CONTRIB_MODES` / `_FREESURFACE_MESH` /
`_LID_EXCLUSION` / `_LID_FS_TEST` / `_SUMW_TRUNCATION`、`LIBDELHOMMEAU_REPLACEMENT_ANALYSIS` /
`_QTF_FEASIBILITY` / `_QTF_RUN_COMPARISON` / `_SYMMETRY_AND_DIFF` / `_CHANGELOG`、
`PHASE_REFERENCE`、`PREPROC_HYDROSTATIC_ANALYSIS`、`ARCHITECTURE_ANALYSIS`、
`NEMOH_CAL_WAVE_INPUT`、`TEST_MPV_core1.01`、`TEST_testMPV_core1.01`。
用户可见的部分（相位参考、近/远场结果文件的含义、QTF 符号约定）已写进 `README.md`；
其余是推导过程与逐项归因。

**测试算例：只留 `testMPV`**

上游 12 个算例（`1_Cylinder` … `11_QTF_OC3_Hywind`，13.3 MB，含 Aquaplus / Hydrostar
参考结果）、`Test cases description.doc`、`TestCases/CMakeLists.txt`、`TestCases/Makefile`
全部移出。理由：这些算例只在 `-DNEMOH_STAGE_EXES=ON` 时注册成 ctest 测试，而默认构建
根本用不到；`testMPV` 本身没有存参考结果，也就做不了 pass/fail。保留一个能同时跑到
远场、近场、组合输出、RAO（相位参考 COG）和二阶 QTF（`Contrib = 2`）的完整算例，
示范作用已经够。

连带改动：顶层 `CMakeLists.txt` 去掉 `include(CTest)` 与 `add_subdirectory(TestCases)`；
根 `Makefile` 的 `test` 目标（`ctest -V -j 10`）删除，`all` 只做构建；`README.md` 的原
"Testing" 章节改写为 **Running the example case**，给出 `NemohAll.exe` + `QTFall.exe`
的实际跑法；`.gitignore` 清掉指向已删算例的例外规则。

**上游遗留配置**：`Doxyfile`（76 KB，本仓库不再生成 API 文档）、`.gitlab-ci.yml`
（GitLab CI，本仓库用 GitHub）、`.devcontainer/`（镜像基于上游 registry，无法在本仓库验证）。

### 9.3 引用同步

- `README.md`：删掉对 `PREPROC_HYDROSTATIC_ANALYSIS.md` 的引用，改为直接说明 `ICase`
  行同时决定静水力的参考点；issue 指引由上游 GitLab 改为本仓库；新增 **Options outside
  `nemoh.conf`** 一节，把 `phase refer`、`Near-field = 2`、`NEMOH_GREEN_LIB` 三个开关
  写进去——此前它们只在已移出的分析文档里有说明。
- **源码 6 处**注释去掉文档名，保留证据本身：`postProcessor/MPP_DriftCombine.f90`、
  `MPP_FarField.f90`、`MPP_NearField.f90`、`Solver/Core/GREEN_2.f90`、
  `Solver/Core/M_GREEN_LIB.f90`（2 处）。
- 文档中的内部绝对路径与内部工具名在发布前已全部改为通用表述
  （构建目录、算例目录、调用方等）；`THIRD_PARTY_NOTICES.txt` 删去 Qt 一行
  ——Qt 只属下游界面工具，本程序不链接。

### 9.4 源码与数值

5 个文件共 13 处注释里的内部工具名改为中性表述（`Common/MConfig.f90`、`Common/MLog.f90`、
`Common/MNemohCal.f90`、`Common/MReport.f90`、`QTF/Solver/MQSolverOutputFiles.f90`），
`tools/nemoh_drift_unify.py` 1 处同类修改，加上 9.3 的 6 处文档引用。
**全部位于注释，不参与编译**：用相同编译器重编，产物尺寸逐字节相同
（`NemohAll.exe` 2 965 975 B，`QTFall.exe` 2 876 780 B），md5 差异仅来自 PE 头时间戳。
这些文件的字节与内部开发树不同，属预期，比对时请忽略注释差异。

数值验收沿用 core1.01.1 的结论：既有输入下 689 个结果文件与 1.75 定版逐字节一致；
可选的 A 路线最大相对偏差 2.05E-05，0 个 NaN。
本仓库不分发预编译二进制；如需二进制，请从源码构建，并按 GPLv3 §6 随附对应源码。

### 9.5 `external/` 清理：删掉 4 个从未执行的源文件

| 文件 | 行数 | 判定依据 |
|---|---|---|
| `external/GMRES_CERFACS/cPackgmres.f` | 1 623 | `GMRES_SOLVER` 一进入就打印错误并 `STOP`，所有 `drive_zgmres` / `drive_cgmres` 调用在 `Solver/Core/M_SOLVER.f90` 中是注释状态 |
| `external/GMRES_CERFACS/zPackgmres.f` | 1 623 | 同上 |
| `external/GMRES_CERFACS/blas_rot.f` | 380 | 其 `zrot` / `zrotg` 只被 `zPackgmres.f` 调用，别处无引用 |
| `external/libDelhommeau/src/matrices.f90` | 249 | `MODULE MATRICES` 全树无任何 `USE`；它提供的 `BUILD_MATRICES` 是一次性装配整套影响矩阵，而本程序按频率分块装配并跨线程复用，用不到该接口 |

判据都是**符号级**的，不是"看起来没用"：`GMRES_SOLVER` 在 `M_SOLVER.f90` 里
只有一句 `WRITE` + `STOP_FLUSHED()`，之后的 GMRES 主体全部注释；`solver = gmres`
在本版是显式失败路径（见 `Solver/Core/SOLVE_BEM_DIRECT.f90` 的 NOTE 与
`Common/MConfig.f90` 的 `0 = Gauss, 1 = LU, 2 = GMRES (disabled)`）。

删掉还有一个许可上的好处：CERFACS 那三个文件的原许可限定"个人与非商业用途"，
与以 GPLv3 公开分发并不兼容。它们既从未执行，移出后本仓库不再包含该许可的代码。

**连带改动**：`SolverAll`、`Solver`、`postProcessor`、`QTF/All`、`QTF/PreProcessor`
五个 `CMakeLists.txt` 去掉对应条目；`THIRD_PARTY_NOTICES.txt` 的 libDelhommeau
条目由「6 个源文件／1 032 行」改为「5 个／783 行」，并说明 `matrices.f90` 未收录的原因。

**验证**：重新配置后首次只发生链接、无重编译（源码未动）；随后 `--target clean`
全量重编，1 分 07 秒、0 error，分阶段目标（`solver` / `postProc` / `QTFpreProc` 等）
一并构建通过——5 个改过的 `CMakeLists.txt` 都被走到。产物
`NemohAll.exe` 2 877 716 B（原 2 965 975 B，−86 KB）、`QTFall.exe` 2 854 195 B
（原 2 876 780 B，−22 KB），减少量与被删目标代码规模一致。

数值比对用 `TestCases/testMPV`（43 周期 × 9 浪向 + QTF），单线程（`threads = 1`），
删除前的 `8478319d` 与删除后的 `e20e4935` 各跑一遍：`results/` 下
**665 个文件逐字节全等**（含 5 张 4.4–5.9 MB 的 QTF 表），两个 exe 均 rc=0，
结果中无 NaN。

**副作用**：`solver = gmres` 这个选项仍保留在 `Common/MConfig.f90` 里（解析后
在求解阶段报错退出）。若日后要重新验证并行下的 GMRES，需从 git 历史
（本次提交之前）取回这三个 `.f` 文件并重新加入源清单。

### 9.6 `tools/` 两份脚本已删除

`gen_fs_mesh.py`（600 行，依赖 NumPy）与 `nemoh_drift_unify.py`（757 行，纯标准库）
都是开发期的辅助件，不在编译链上（`CMakeLists.txt`、`Makefile` 均未引用它们），
删除后源码、二进制与计算结果零影响。发布包只留程序本体、构建脚本和测试算例。

| 脚本 | 删除理由 |
|---|---|
| `gen_fs_mesh.py` | 自由面网格属用户侧前处理。几何契约（原点居中、外边界 `Rext` 圆弧、内外环闭合、无面元跨水线）已在 `README.md` 写明，格式与物体网格同为静态 Nemoh 格式，用户按契约自行生成即可；本仓库不承担网格生成工具链 |
| `nemoh_drift_unify.py` | `Near-field = 2` 已在程序内写出 `results/Drift_Force_unified.tec`（`postProcessor/MPP_DriftCombine.f90`）；脚本只是「不重跑求解器就换口径」的便利件，属可选后处理 |

`gen_fs_mesh.py` 删除前的实测（`TestCases/testMPV/MPV.dat`，`--rext 150`）：4797
节点 / 4720 面板 / 160 边界段，输出首行 `0 4797 4720 160` 与
`READ_PREPARE_FREESURFACE_MESH` 读的 `ISym / Npoints / Npanels / NbdyLines` 逐项
对应；几何自检 `area 70685.3 m2`（解析 70671.1，差 0.02 %）、外边界 128 段
（期望 128）、`[check] PASS`。需要时从 git 历史（本次提交之前）取回即可直接运行。

**验证**：`tools/` 不在编译链上，删除本身不改二进制。两处注释改动使 `NemohAll`
重链（`e20e4935` → `2e15d995`），但 37 字节差异与计算无关，是**诊断信息里的源码
行号**：4 字节在 PE 头（时间戳、校验和），33 字节在 `.text` 的「行号立即数」与
`.rdata` 的 `In file '…MPP_DriftCombine.f90', around line 109` → `110` 这类字符串
——`MPP_DriftCombine.f90` 头部注释由 1 行改为 2 行，其后行号整体 +1，于是所有
带行号的错误报告跟着变。计算路径的代码段与数据表逐字节相同。`QTFall` 未重链，
仍 `804fa6fc`。

同源旧 / 新 exe 各跑一遍 `testMPV`（单线程 `threads = 1`，两目录完全隔离）：
`results/`、`mesh/`、`Motion/`、`Mechanics/`、`QTFPreprocOut/` 共 **690 个文件逐
字节全等**（含 5 张 QTF 表），两个 exe 均 rc=0；唯一不同的是 `logfile.txt`——
时间戳与墙钟耗时，属预期。

**连带改动**：

- `README.md` 的 **Free-surface mesh for `Contrib = 4`** 与 **Offline drift-force
  combination** 两小节改为只描述格式契约与程序自身行为，不再给脚本用法。
- `postProcessor/Main.f90:277`、`postProcessor/MPP_DriftCombine.f90:42` 各有一处
  指向 `tools/nemoh_drift_unify.py` 的注释，改为中性表述。
- **保留** `Contrib` 四个取值的说明 —— 那是程序输入的语义，与脚本无关。

本文档 §1–§8 中提及 `tools/*.py`、`tools/qtf_table_probe/`、`tools/apd_table_probe/`
的段落属历史记录，对应版本当时确实包含这些文件。

### 9.7 `Mesh/` 目录只留编译链需要的 3 个文件

`Mesh/` 原有两个来源不同的东西，删的是与主链无关的那一半。

**保留的 3 个**（2 128 行）——`preProc` 与 `NemohAll` 的源清单里都有它们，删了编不过：

| 文件 | 角色 |
|---|---|
| `hydrostatic_cal.f90`（1 288 行） | `MODULE M_HYDROSTATIC`，`preProcessor/Main.f90:50` 直接 `USE`；`SolverAll` 也编译它 |
| `coque.f90`（192 行） | 被 `hydrostatic_cal.f90:382` 的 `CALL coque` 调用（湿表面与坐标变换） |
| `hydre.f90`（648 行） | 被 `hydrostatic_cal.f90:350` 的 `CALL HYDRO` 调用（静水力、水线、`KH`） |

**删除的 4 个**（898 行）：`mesh.f90`（`PROGRAM Mesh`，305 行）、`Mailleur.f90`（313）、
`ExMaillage.f90`（148）、`calCol.f90`（132），连同 `Mesh/CMakeLists.txt`。
调用关系是封闭的：`MAILLAGE` / `ExMaillage` / `calCol` 三个子程序除 `mesh.f90`
外全树无调用点，`plan` / `nprodvect` 在 `Mailleur.f90` 内部互调，`prodvect` 在
`ExMaillage.f90` 内部——删掉 `mesh.f90` 后其余三个即成孤岛。

删它的理由：`mesh` 是 NEMOH v1.0 的网格生成器，输入是 `Mesh.cal`，而主链早已不读
该格式（`Common/MNemohCal.f90:141`：「Mesh.cal is no longer needed」）。它只在
`-DNEMOH_STAGE_EXES=ON` 时构建，本仓库的默认交付路径用不到；而它承担的
「几何描述 → `.dat` 面板网格」转换，在上游已由 `preProc` 直接读 `.dat` 的方式取代。
若确实需要老格式转换，可从本仓库 git 历史（本提交之前）取回这 5 个文件。

**连带改动**：顶层 `CMakeLists.txt` 去掉 `add_subdirectory(Mesh)`，`NEMOH_STAGE_EXES`
的选项说明与注释里删掉 `mesh`；`README.md` 的编译章节同步（不再列 `mesh` 目标，
也不再解释它的用途）。`Mesh/` 目录名保留——`hydrostatic_cal.f90` 等仍按
`${PROJECT_SOURCE_DIR}/Mesh/...` 被引用，改路径会波及两个 `CMakeLists.txt`
且无收益。

### 9.8 二进制不进仓库，改由 Release 附件分发

`.gitignore` 一直排除 `*.exe` / `*.dll`，这次明确写进 README 并固定下来，理由三条：

| 理由 | 说明 |
|---|---|
| 二进制不是源码 | MinGW-w64 的运行库换到 MSVC / ifort / Linux 上毫无用处，能做别的事的人本来就要自己编译；仓库的核心价值是可读、可改、可重编的 Fortran 源码 |
| git 不可撤销 | 51 MB 的 DLL 进历史后每次重编再叠一份，克隆成本永久上涨；打进 zip 挂在 Release 上则零成本 |
| GPLv3 §6 更干净 | 只发源码天然不触发「交付二进制须附 Corresponding Source」；发二进制时才需要遵守，此时源码就在同一仓库，指向一个 URL 即可满足 |

**Release 附件**（Windows x86-64，`Nemoh_OMP_core1.01.1_win64.zip`，14.34 MB / 解压 51 MB，zip 本身 md5 `d50ca8cf`，§9.12 换入真实仓库地址后重打）：

| 内容 | 说明 |
|---|---|
| `NemohAll.exe`（2 877 716 B）、`QTFall.exe`（2 854 195 B） | 与本版源码同源构建，md5 `bb333520` / `64ca2799`（§9.9 改头后重编，见该节） |
| `libgcc_s_seh-1` `libgfortran-5` `libgomp-1` `libquadmath-0` `libwinpthread-1` `openblas` | 六个 DLL 即全部直接与间接依赖，`objdump -p` 已核对；缺一个都起不来 |
| `nemoh.conf` | 发布版把 `threads` 设为 `0`（跟随 `OMP_NUM_THREADS`，否则用满所有核）：仓库里那份钉 `16` 是开发机配置，装到 4 核机器上会超订 |
| `LICENSE.txt`、`licenses/` | GPLv3 全文；libDelhommeau 的 Apache-2.0、OpenBLAS 的 BSD-3、GCC RLE 三份副本（Apache 与 BSD 条款要求随二进制提供，§9.9 第 5 条） |
| `THIRD_PARTY_NOTICES.txt` | 第三方许可与使用范围 |
| `RELEASE_NOTES.txt` | 内容清单、运行方法、md5、GPLv3 §6 的源码指向（中英双版） |
| `example/testMPV/` | 完整算例（`MPV.dat` + `Nemoh.cal`，128 KB）：只下 zip 的人也能立刻跑通，不必先去翻仓库 |

**冒烟验证**：把 zip 解压到空目录，按 `RELEASE_NOTES.txt` 的步骤把 exe / dll / `nemoh.conf` 拷进 `example/testMPV/`，`NemohAll.exe --upto=pre` rc=0，`mesh/` 与 `results/Summary.dat` 等产物齐备——证明运行库齐全、不依赖开发机环境，且文档给的步骤照抄可行。

**仓库地址**：`https://github.com/dgoffshore2000/Nemoh_OMP`（§9.12 已落定，`RELEASE_NOTES.txt` 与 README 里的占位符都已换成它）；若打 tag，tag 名与 zip 里的版本串 `Nemoh_OMP_core1.01.1` 保持一致。

### 9.9 声明审计：逐文件核对版权/许可头，补齐缺口

发布前把「声明」这条线从头核了一遍：73 个 Fortran 源文件逐个看头，再把声称
unmodified 的文件与上游 master 抓下来逐行 diff，最后对 README / RELEASE_NOTES /
THIRD_PARTY_NOTICES 的措辞逐句核事实。发现并修掉 6 类问题。

**1. 9 个本项目新增的文件完全没有许可声明** —— `Common/MConfig.f90`、
`SolverAll/NemohMain.f90`、`QTF/All/Main.f90`、`QTF/{Pre,Solver,Post}Processor/Standalone.f90`、
`Solver/EntrySolver.f90`、`preProcessor/EntryPre.f90`、`postProcessor/EntryPost.f90`。
它们只有功能说明，读者据此无法判断该文件的许可。已补 GPLv3 头部（含
`Copyright (C) 2026 - Gao Wei` 与「NEMOH 版权仍归 LHEEA」的说明），格式与上游
既有头部一致，共 20 行。

**2. 8 个文件自相矛盾**：头部写 `Modified by : Gao Wei`，下一行又写
`Status: unmodified - identical to upstream NEMOH V1.0`。与上游 master 逐行 diff
确认它们确实只差这一块插入的注释（其余逐字节相同），故把戳记改为
`Reviewed by : Gao Wei`，不再声称修改。

**3. 三处版本表述不一致**：`Baseline` 行写 `NEMOH V1.0`（那是 2014 年文件自带
的旧横幅，不是分支点），README 写「上游基线为 NEMOH v3 系列」。核对上游
master 的 `preProcessor/Main.f90` 与本树一致，故统一改为
`Baseline : NEMOH v3.x upstream master (LHEEA Lab., Ecole Centrale de Nantes, 2022)`；
`Series` 行由 `1.0 ... 1.74, development of 1.75` 统一为 `1.0 ... 1.75, core1.01`；
`Status` 行里的 `upstream NEMOH V1.0` 一并改为 `v3.x`。共 67 个文件。

**4. `THIRD_PARTY_NOTICES.txt` 有一处实质性错误**：
`external/linear_interpolation_module.f90` 原写作「适用整体 GPLv3」，但它文件头
自述 `author: Jacob Williams / license: BSD`，是**独立 BSD 代码**，不因被并入
GPLv3 工程而改变许可。已重写第 3 节：分开写 BSD 组件、无声明的 `MBESSEL`/
`MROMBERG`（Numath Library, Tuan Dang Trong，上游本身无版权头）、以及运行库。
BSD 声明要求保留版权与许可声明，但该文件上游只写了「BSD」、未附全文，是本目录
**唯一无法就地提供许可证副本的组件**，已在声明里点明，需要时向作者上游仓库取。

**5. 预编译包缺三份必须随二进制提供的许可文本**：libDelhommeau 是 Apache-2.0
（第 4(a) 条要求给副本）、`openblas.dll` 是 BSD-3-Clause（要求复现版权与免责
声明）、五个 MinGW 运行库走 GCC RLE。此前 zip 里只有一份说明性质的
`THIRD_PARTY_NOTICES.txt`，不满足「提供许可证副本」。新增仓库目录
`licenses/`（4 个文件 + 索引）：Apache-2.0 副本、OpenBLAS 的 BSD-3 全文
（取自其仓库）、GCC RLE 全文（取自编译器安装）、以及对应关系说明。

**6. README 两处与事实不符**：
- 标题「本仓库不提供预编译二进制」与下一段「Releases 有 zip」自相矛盾 ——
  改为「本仓库不含二进制文件」。
- 「Compilation was tested with GNU's gfortran and Intel's ifort」是从上游 README
  原样继承的，本分支只用 MinGW-w64 gfortran 构建验证过 —— 改为分别陈述上游与
  本分支的事实。
- 另新增 **License** 一节：项目许可、许可证位置、逐文件修改声明入口、
  `licenses/` 清单、GPLv3 §6 的对外分发要求。

**数字更新**：GPLv3 头文件 56 → **65 个（27 233 行 / 30 458 行 = 89.4%）**；
libDelhommeau 5 个 783 行（2.6%）；其余 3 个 2 442 行（8.0%）。原声明的
「61 个 / 27 168 行 / 82.6%」「32 900 行」是删 `external/` 死代码之前的旧数。

**验证**：头部改动只增删注释，但行号整体平移，故重编后 md5 必变
（`NemohAll` `2e15d995` → `bb333520`、`QTFall` `804fa6fc` → `64ca2799`）。用
`testMPV` 单线程与改前的 `e20e4935`/`804fa6fc` 对跑：`results/`、`mesh/`、
`Motion/`、`Mechanics/`、`QTFPreprocOut/` 共 **690 个文件逐字节全等**（含 5 张
QTF 表），两个 exe 均 rc=0，仅 `logfile.txt` 的时间戳不同。

### 9.10 修改归属落到每个文件：戳记、版权、清单

§9.9 的审计偏在「补缺口」，有一处收得过头，另有几处版权年份没跟着走。本轮把
「谁改了什么」逐文件落实，原则是：**改动必须看得见，没改动也要说清是没改**。

**1. 8 个文件从 `Reviewed by` 改回 `Modified by`**

§9.9 第 2 条把「头部插入声明块」排除在「修改」之外，标成 `Reviewed by : Gao Wei`
加 `Status: unmodified`。这与事实不符——对该文件而言，插入声明块就是一次改动，
GPLv3 §5(a) 要求的正是「声明你改了这些文件以及改动日期」。现改为
`Modified by : Gao Wei`，并在清单里把话说明白：

    - No change to the code.  This notice block is the only difference:
      everything below it reproduces the upstream file byte for byte
      (checked against gitlab.com/lheea/Nemoh master on 2026-11-25).

涉及 `Common/Constants.f90`、`Common/Face.f90`、`Common/MCallInterp.f90`、
`QTF/PreProcessor/MInfluenceMatrix.f90`、`Solver/Core/COM_VAR.f90`、
`Solver/Core/OUTPUT.f90`、`external/MBESSEL.f90`、`external/MROMBERG.f90`。
每一条都做了整文件逐行比对（不是只看头部）：除声明块外与上游完全相同。

**2. `Solver/Core/M_GREEN_LIB.f90` 版权写错**

core1.01 新增的适配层，头部却沿用 `Copyright (C) 2022 - LHEEA Lab.`。改为
`Copyright (C) 2026 - Gao Wei` 加 NEMOH 版权归属说明，并补标准
`Changes in this file`：四个运行期开关（`LIB_RANKINE` / `LIB_APD` / `LIB_ASYM` /
`LIB_WAVE`）、归一到 `1/(4π)` × 面元面积 × 高斯权的推导与逐元核对、默认 native。

**3. 10 个「新模块」的版权仍是 LHEEA 2022**

清单里写着 "New module"/"New file"，版权行却是 2022：`Common/MBinary.f90`、
`Common/MDirectory.f90`、`Common/MLog.f90`、`Common/MReport.f90`、
`Common/Logfile.f90`、`QTF/Solver/MQSolverPinkster.f90`、
`Solver/Core/PANEL_VELOCITY.f90`、`postProcessor/MPP_{DriftCombine,FarField,NearField}.f90`。
统一改为：

    Copyright (C) 2026 - Gao Wei
    Part of Nemoh_OMP, a fork of NEMOH.  This file does not exist upstream;
    the routines it holds are either new or taken from NEMOH sources, and the
    parts taken from NEMOH stay under
    Copyright (C) 2022 - LHEEA Lab., Ecole Centrale de Nantes, UMR CNRS 6598

**4. `MROMBERG.f90` 的许可登记错了**

§9.9 写「`MBESSEL`/`MROMBERG` 上游本身无版权头」。逐行看正文，`MROMBERG` 的
`Licensing:` 段自述 "This code is distributed under the GNU LGPL license."
（John Burkardt，2013-02-28）。`THIRD_PARTY_NOTICES.txt` 3.2 已拆成两条：
MBESSEL = Numath Library、确实无声明；MROMBERG = LGPL，并写明 LGPL 与 GPLv3
的相容依据（LGPL 2.1 §3 / 3.0 §3 的转换条款）与「再分发须保留声明」的义务。
小节编号顺延为 3.4 / 3.5，`RELEASE_NOTES.txt` 的指向同步改为 3.1–3.3。

**5. `Solver/Core/GREEN_1.f90` 补标准清单**

原来只有一段散文式 `Status:`。改成 `Changes in this file` 三条：core1.01 唯一
新增的分支（`COMPUTE_S0` 头部把 Rankine 部分交给 libDelhommeau）与它的那一行
`USE`、两种实现逐元比对逐位一致、默认 `LIB_RANKINE = .FALSE.` 时与 1.75 逐字节
相同。与上游 diff 核对：除该分支与 `USE` 外无其他差异。

**6. README 的改动对照表重写**

9 行两列改为 12 行四列（方面 / 改了什么 / 主要文件 / 实测与验收），每行给出
可查的文件名与可复现的数字：16 vs 1 线程末位差 ~1e-6、大网格求逆降约 25 倍、
远场 Fx/Fy 与 AQWA 相关 1.000（MAE 0.14 / 0.10）、组合输出与离线重算
max|Δ| = 0、689 个文件逐字节、路线 A 总 QTF 偏差 2.05E-05。表格前加一句指路：
每一行对应的文件头部都有 `Changes in this file`。

**验证**：本轮只动注释与文档，两个可执行文件因行号平移都重链：`NemohAll`
`bb333520` → `93bf7582`、`QTFall` `64ca2799` → `a6384293`。`testMPV` 单线程与
上一版对跑，`results/`、`mesh/`、`Motion/`、`Mechanics/`、`QTFPreprocOut/` 共
**690 个文件逐字节全等**（含 5 张 QTF 表），两个 exe 均 rc=0，仅 `logfile.txt`
时间戳不同。

**说明**：把全部 73 个源文件与上游 master 逐一比对时，gitlab.com 触发了限流
（HTTP 429），只取到 9 + 5 个文件。这 14 个都做了整文件比对；其余文件的清单
来自开发时的实际改动记录，未再逐个回溯核对。

### 9.11 README 改为中英双语

原 README 是中英混排：前半（简介、修改声明、改动表、二进制说明）用中文，后半
（编译、配置、输入格式、Contrib、许可）用英文。国际读者与国内读者各自只能读到
一半，且同一件事在一处详细、另一处没有。

现改为**单文件前后两半**：顶部一行 `[中文](#chinese) · [English](#english)`
跳转，前半 21 节全中文，后半 21 节全英文，两半逐节一一对应、内容等量。章节层级
因多了一层语言容器，整体下移一级（`##` → `###`，`###` → `####`）。

两半都把事实写全，包括原本只在另一语言里出现的内容：中文侧新增了编译选项表、
QTF 虚部符号约定、`nemoh.conf` 查找顺序与示例、`Nemoh.cal` 两种布局的逐条差异
与判定表、`results/Summary.dat` 结构、`Contrib` 取值表、`Contrib = 4` 的网格契约
与漂移力事后合并；英文侧新增了非官方分支声明、GPLv3 §5(a) 修改声明、上游署名与
推荐引用、以及 12 行四列的改动对照表。

**顺带更正一处过时表述**：License 一节原写「未修改的文件标注 `Status: unmodified`」，
这与 §9.10 确定的口径矛盾——现在每个被修改的文件头部是 `Modified by` +
`Changes in this file`，没有 `Status: unmodified` 这种标记。中英两半都已改为准确
表述。

本次只改文档，源码未动，两个可执行文件与数值结果不受影响。

### 9.12 仓库地址落定

源码仓库托管在 `https://github.com/dgoffshore2000/Nemoh_OMP`（账号 `dgoffshore2000`，
同账号下另有本程序配套的前处理工具 `WARP`）。

**改动**：

- `README.md` 顶部加 `**仓库 / Repository:**` 一行，中英两半共用。
- README 里原本只说「Releases 页」「本仓库 issue 区」的地方改成可点的链接：
  `<…/releases>` 与 `<…/issues>`（中英各一处）。
- `RELEASE_NOTES.txt` 顶部的 `<your-account>` 占位符换成实际地址，并删去
  "replace before release" 的提示；发布 zip 随之重打（md5 `d50ca8cf`），§9.8 的
  校验和同步。
- 本文件 §9.8 末尾原写「发布前必须替换 `<your-account>`」，改为记录已落定的地址。

仓库名用 `Nemoh_OMP`，与程序名、构建产物的可执行文件名一致，也与 zip 内的版本串
`Nemoh_OMP_core1.01.1` 同族。
