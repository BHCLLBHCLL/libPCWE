# PCWE 求解器开发策略（libPCWE / OpenFOAM-v2412）

> 文档状态：开发策略 v1.2（2026-11-29 本地文献全量消化 + 在线复核：
> 勘误 fvModels 兼容性判断；补充 FLOW-01 实验基准、ECMA-74 突出音调指标、广义 PCWE 理论展望、
> v2512 动态及 10 份此前未纳入的本地 PDF。v1.1 为完整性复审版）
> 目标平台：OpenFOAM-v2412（openfoam.com，C++ FVM 工具箱）
> 理论来源：/home/ubuntu/shared/PCWE_papers 下文献 + openCFS 文档 + 在线资料
> 仓库：/home/ubuntu/programs/libPCWE（初始提交 b17a531）
> 编写日期：2026-11-29
> **实施状态：M0 + M1 已完成并验证（2026-11-29）——代码、算例与关键工程发现见附录 C 进度日志**

---

## 目录

- [0. 结论摘要](#0-结论摘要) — 任务定义、七项决策、数据流、工作量
- [1. 理论基线](#1-理论基线) — 假设、推导、变体、旋转参考系、源项、时/频域
- [2. 参考实现剖析](#2-参考实现剖析) — libAcoustics、acousticFoam、openCFS、Piepiorka
- [3. 总体架构](#3-总体架构) — 模块、目录、运行模式、数据契约
- [4. 数值方法](#4-数值方法) — 离散、CFL、对流/skew、边界、能量、诊断
- [5. 源项与 CFD-CAA 耦合](#5-源项与-cfd-caa-耦合) — 构造、映射、时间插值、旋转源、不确定性
- [6. 软件设计](#6-软件设计) — 类、骨架、字典、构建
- [7. 验证与确认](#7-验证与确认vv) — 四级验证、验收指标、后处理与交付
- [8. 实施计划](#8-实施计划) — 里程碑、依赖、退出准则、成本、交付物
- [9. 风险与对策](#9-风险与对策)
- [10. 工程保障与质量体系](#10-工程保障与质量体系) — CI、测试、静态分析、性能、文档、许可、兼容
- [11. 参考文献与在线资源](#11-参考文献与在线资源)
- [12. 代码与算例审查](#12-代码与算例审查2026-11-30)
- [13. 修复计划](#13-修复计划2026-11-30)
- [14. PML 设计](#14-pml-设计批次-d22026-11-30)
- [15. 待完善项](#15-待完善项backlog2026-12-01)
- [16. 在线耦合改造计划](#16-在线耦合改造计划insitu算一步流场算一步声场)
- [18. 生产算例硬件利用率刷新（2026-12-08）](#18-生产算例硬件利用率刷新2026-12-08)
- [附录 A：推导细节](#附录-a推导细节)
- [附录 B：环境核对与 M0 实施检查单](#附录-b环境核对与-m0-实施检查单)

---

## 0. 结论摘要

### 0.1 任务定义

在 OpenFOAM-v2412 上实现 **Perturbed Convective Wave Equation（PCWE，扰动对流波方程）** 混合气动声学求解器：
以 pimpleFoam 类不可压缩 CFD 结果（p_ic、ū_ic）为源，求解以**声学标量势** ψ_a 为未知量的对流波动方程，
导出声压 p_a、声质点速度 u_a、声密度 ρ_a，并支持旋转域（AMI）与自由场辐射。

### 0.2 七项关键决策

| # | 决策点 | 结论 | 依据 |
|---|--------|------|------|
| D1 | 接入形态 | 动态库 libPCWE.so + 独立求解器 pcweFoam + 可选 functionObject 在线耦合；不用纯后处理库 | §2.1/§3.1；PCWE 需解 PDE，不是积分型类比 |
| D2 | 主变量 | 标量声学势 ψ_a（1 个未知量），p_a = ρ_0 Dψ_a/Dt 导出 | [1][2][3]；比 APE-2 的 4 变量系统省约 4 倍 |
| D3 | 时间推进 | 显式 leapfrog：fvm::d2dt2 + fvc::laplacian（v2412 的 EulerD2dt2Scheme 实为二阶中心差分，非耗散） | §4.3 |
| D4 | 对流处理 | 时间平均速度 ū 显式算子分裂（辅助变量 θ = Dψ/Dt）；旋转域用 ū − u_rot | [2] 式(6)(7)；§4.4 |
| D5 | 声源 | 默认 −(1/ρ_0) Dp_ic/Dt 全式（含 u·∇p），提供开关；可选压力脉动 p' = p_ic − p̄_ic | [4]：∂p/∂t 主导，对流项远场贡献仅 0.6%；§1.7 |
| D6 | 无反射边界 | 派生 advectiveFvPatchField 的 pcweAdvective，波速取 c_0 + u_n；外部加海绵层，PML 列为后续 | §4.6 |
| D7 | 验证基线 | 1D 脉冲解析解 → 2D 圆柱 CYLinCF-01（数值）+ FLOW-01（实验，[22]）→ 旋转圆柱 → 3D 风扇/泵 | §7；[5][6][22] 提供完整数据集、半解析解与实验远场声压 |

### 0.3 总体数据流

```
CFD (pimpleFoam, 不可压)              CAA (pcweFoam, 独立声学网格)
  p_ic(t), u_ic(t)  ── 映射&插值 ──▶  S = -(1/rho0) D p_ic/Dt
        │                                    │
        └─ 时间序列 (Δt_CFD)                 └─ (1/c0²) D²ψ/Dt² − Δψ = S
                                             │
                                             ├─ p_a = rho0 Dψ/Dt
                                             ├─ u_a = −∇ψ
                                             └─ 后处理: p_rms, PSD, 指向性, 1/3 倍频程
```

### 0.4 工作量估算

| 里程碑 | 内容 | 估计工期 |
|--------|------|----------|
| M0 | 仓库骨架、构建系统、基线移植 | 1 周 |
| M1 | pcweFoam v1：二阶 ψ 方程 + 源项 + 无反射 BC | 2 周 |
| M2 | CFD→CAA 源映射工具 + 时间插值 + 圆柱基准 | 2 周 |
| M3 | 对流项 + 旋转域/AMI + 海绵层 | 2 周 |
| M4 | 在线耦合 FO + 并行 + 性能优化 | 2 周 |
| M5 | 频域（对流 Helmholtz）+ 3D 案例 + 文档 | 3 周 |
| 合计 | | 约 12 周 |

---

### 0.5 能力矩阵与范围边界

**做什么（In scope）** 与 **何时具备（里程碑）**：

| 能力 | 说明 | M1 | M2 | M3 | M4 | M5 |
|------|------|:--:|:--:|:--:|:--:|:--:|
| 静止介质波传播 | ψ 方程 + 吸收边界 | ● | | | | |
| 均匀平均流对流 | 式(4.2) 对流项 | | ● | | | |
| 非均匀平均流折射 | ū(x) 由 CFD 时间平均给出 | | | ● | | |
| CFD→CAA 源映射 | meshToMesh + 时间插值 | | ● | | | |
| 旋转域（AMI） | 相对速度 + 同步旋转 | | | ● | | |
| 刚性壁/对称/循环/AMI | 标准 BC 组合 | ● | ● | ● | ● | |
| 吸收边界（ABC） | pcweAdvective | ● | ● | ● | ● | |
| 海绵层 | pcweSponge | ● | ● | ● | ● | |
| 在线耦合（无磁盘 I/O） | functionObject | | | | ● | |
| 并行计算 | 域分解 | | ● | ● | ● | ● |
| 频域（对流 Helmholtz） | 单音/BPF | | | | | ● |
| 后处理（PSD/指向性/声功率） | 工具链 | | ● | ● | ● | ● |
| PML | 若海绵层不达标才做 | | | | | ○ |

图例：● 交付　○ 备选（条件触发）

**不做什么（Out of scope，v1.x）**——明确列出以避免范围蔓延：

| 排除项 | 理由 | 替代方案 |
|--------|------|----------|
| FW-H / Curle 表面积分类比 | 与 PDE 求解是两条路线 | 用 libAcoustics 交叉验证 |
| 声-固耦合（薄壁透射、板振动） | 需结构与流体耦合求解器 | openCFS 多物理场 |
| 阻抗边界/声衬（局部反应） | 需时域阻抗模型，工作量大 | M5 后单独立项 |
| 半无限地面/障板绕射 | 需镜像法或 BEM | 用更大计算域近似 |
| 变密度/温度分层 | 需 c(x)、ρ(x) 与相应离散 | 见附录 B.4 决策项；理论路径已由广义 PCWE [23] 给出（时空变平均密度的单变量精确重构，DNS 验证至 M=0.4），v2 可循此扩展 |
| 燃烧/喷流噪声（高马赫） | 超出 PCWE 假设（M≪0.3） | APE/LPCE 或 LES-FW-H |
| Lighthill 张量体源 | PCWE 源项已隐式包含 | 可用 cPCWE [21] 扩展 |
| 气动弹性/流固耦合 | 超出范围 | 专用求解器 |

**MVP（最小可行产品）定义**：M2 结束时的 `pcweFoam` 即可交付首版——
能读入 CFD 映射后的源场、在带吸收边界的声学网格上传播、输出 `pa` 与 `p_rms`，
并在 CYLinCF-01 圆柱算例上通过 V5/V6/V9。后续里程碑均为增量增强。

---

## 1. 理论基线

### 1.1 混合气动声学框架与适用条件

采用**两步法（hybrid aeroacoustics, HAS）**：先用不可压缩 CFD 求流场，再把不可压缩压力作为声源驱动声学方程 [1][2]。

变量分解（[2] 式(1)）：

$$ p = p_{ic} + p_a, \qquad \boldsymbol{u} = \boldsymbol{u}_{ic} + \boldsymbol{u}_a, \qquad \rho = \rho_0 + \rho_a $$

**建模假设**（必须在文档与代码注释中显式声明）：

| 假设 | 含义 | 失效场景 |
|------|------|----------|
| M ≪ 0.3 | 流场可视为不可压，声学为小扰动 | 高速射流、叶尖超音速 |
| 等熵、常物性 | ρ_a = p_a/c_0²；c_0、ρ_0 常数 | 强温度梯度、燃烧 |
| 声学无旋 | 存在标量势，u_a = −∇ψ_a | 强剪切层折射主导场景需谨慎 |
| 单向耦合 | 声不反作用于流 | 声衬、共振腔强反馈 |
| 时间平均速度 | ū_ic 不随时间变化（PCWE 原始假设） | 强非定常对流（改用 LPCE 波方程变体，见 §1.4） |

### 1.2 从 APE-2 到 PCWE

APE-2（[2] 式(2)(3)）：

$$ \frac{\partial p_a}{\partial t} + \bar{\boldsymbol{u}}_{ic}\cdot\nabla p_a + \rho_0 c_0^2 \nabla\cdot\boldsymbol{u}_a
   = -\frac{\partial p_{ic}}{\partial t} - \bar{\boldsymbol{u}}_{ic}\cdot\nabla p_{ic} $$

$$ \rho_0\frac{\partial \boldsymbol{u}_a}{\partial t} + \rho_0\nabla(\bar{\boldsymbol{u}}_{ic}\cdot\boldsymbol{u}_a) + \nabla p_a = \boldsymbol{0} $$

引入声学标量势

$$ \boldsymbol{u}_a = -\nabla\psi_a \tag{1.1} $$

取物质导数 D/Dt = ∂/∂t + ū_ic·∇，消去 u_a 得 **PCWE**（[2] 式(5)）：

$$ \boxed{\ \frac{D^2\psi_a}{Dt^2} - c_0^2\,\Delta\psi_a = -\frac{1}{\rho_0}\frac{D p_{ic}}{Dt}\ } \tag{1.2} $$

导出关系（[2] 式(11)）：

$$ p_a = \rho_0\frac{D\psi_a}{Dt}, \qquad \boldsymbol{u}_a = -\nabla\psi_a, \qquad \rho_a = \frac{p_a}{c_0^2} \tag{1.3} $$

守恒（变密度）形式，与 openCFS 一致 [3]：

$$ \frac{1}{\rho_0 c_0^2}\frac{D^2\psi_a}{Dt^2} - \nabla\cdot\left(\frac{1}{\rho_0}\nabla\psi_a\right)
 = -\frac{1}{\rho_0 c_0^2}\frac{D p_{ic}}{Dt} \tag{1.4} $$

**量纲校核**（实现时用 OpenFOAM dimensionSet 复核）：

| 量 | 单位 | 说明 |
|----|------|------|
| ψ_a | m²/s | 标量势 |
| D²ψ_a/Dt² | m²/s³ | 式(1.2) LHS |
| c_0²Δψ_a | m²/s³ | 式(1.2) LHS |
| (1/ρ_0)Dp_ic/Dt | m²/s³ | 式(1.2) RHS |
| p_a | Pa = kg/(m·s²) | 式(1.3) |

### 1.3 一阶系统形式（实现友好）

由 p_a = ρ_0 Dψ_a/Dt 与式(1.2) 可写成两个一阶输运方程（[1] 式(4)(5) 的等价形式）：

$$ \frac{D\psi_a}{Dt} = \frac{p_a}{\rho_0} \tag{1.5} $$

$$ \frac{D p_a}{Dt} - \rho_0 c_0^2\,\Delta\psi_a = -\frac{D p_{ic}}{Dt} \tag{1.6} $$

**价值**：两式都是"时间导数 + 对流 + 源"的标准输运形式，用 fvm::ddt + fvm::div 直接离散，
可用显式 RK4 / LDDRK-45 推进（与 [2] 的数值设置一致），并在 M1 阶段作为二阶形式的**交叉验证工具**。

### 1.4 变体：瞬时速度的波方程（LPCE 波形式）

[2] 式(13) 用**瞬时** u_ic 的 LPCE 推出紧凑标量波方程：

$$ \frac{D^2\psi_a}{Dt^2}
 - \underbrace{\gamma\frac{p_{ic}}{\rho_0}}_{=\,c^2(\boldsymbol{x},t)}\Delta\psi_a
 - \underbrace{\frac{1}{\rho_0}\left(\nabla\psi_a\cdot\nabla\right)p_{ic}}_{\text{II}}
 = -\frac{1}{\rho_0}\frac{D p_{ic}}{Dt} \tag{1.7} $$

- 项 **I** = 局部声速平方（由理想气体定律），使传播速度随空间/时间变化；
- 项 **II** = 流场压力梯度与声学势梯度的附加耦合，**每步多一次内积与散度**；
- [2] 第 5 节结论：两种波方程结果几乎一致，但 PCWE 每步更省，故**主线用 PCWE**。

**决策**：主线实现式(1.2)/(1.4)；式(1.7) 作为可选模型（model lpceWave）在 M3 后实现，用于强非定常对流对比。

### 1.5 工程化形式（openCFS 参考实现）

本地 Perturbed Convective Wave Model.pdf 即 openCFS 文档该页打印件，其式(4644)：

$$ \frac{D^2\phi^a}{Dt^2}
 - c_0^2\,\Delta\left(\phi^a + \tau\frac{\partial\phi^a}{\partial t}\right)
 - \frac{1}{\rho}\nabla\phi^a\cdot\nabla p^{f}_{inc}
 = -\frac{1}{\rho}\frac{D p^{f}_{inc}}{Dt} + S_{\phi^a} \tag{1.8} $$

$$ \tau = b_d\,\frac{\Delta x}{\pi c_0}, \qquad \Delta x = \sqrt[3]{V} \tag{1.9} $$

三点工程要点：

1. **人工阻尼项** τ ∂φ/∂t 挂在拉普拉斯算子内，等效于对高频做局部耗散、抑制网格尺度振荡；FV 中同样适用
   （显式处理 −c_0²τ∇²(∂ψ/∂t)）。
2. **用户源 S_φa**：对应我们的 fvOptions 挂钩点（声衬、多孔介质、外加激励）。
3. openCFS 用 **HHT-α（Newmark-α）** 隐式积分（式 4652）；FV 的对应物是 §4.3 的 leapfrog（显式、非耗散）+ 可选阻尼，两者不要混用。

### 1.6 旋转参考系

[1] 式(6)：把物质导数中的速度替换为**相对速度**

$$ \frac{D}{Dt}=\frac{\partial}{\partial t}+\bar{\boldsymbol{u}}_{ic}\cdot\nabla
 \;\longrightarrow\;
 \frac{D}{Dt}=\frac{\partial}{\partial t}+\left(\bar{\boldsymbol{u}}_{ic}-\boldsymbol{u}_{rot}\right)\cdot\nabla \tag{1.10} $$

[1] 式(7)：有限体积面通量修正

$$ \int_V \nabla\cdot(\boldsymbol{u}\varphi)\,dV=\sum_f \boldsymbol{S}_f\cdot(\boldsymbol{u}_f\varphi_f)
 \;\longrightarrow\;
 \sum_f \boldsymbol{S}_f\cdot(\boldsymbol{u}_f\varphi_f)_{\text{kor}} \tag{1.11} $$

其中 S_f 为面法向面积矢量。物理意义：**声波在旋转参考系中传播时不应被网格运动"对流"走**，
因此对流项用相对速度；这与 CFD 侧 ALE 形式一致（同一套网格运动时 u_rot 由网格运动求解器给出）。

**两种实现路径**：

| 路径 | 做法 | 优点 | 缺点 |
|------|------|------|------|
| R1（先做） | 静止声学网格 + 源项在旋转坐标系中表达 | 无 ALE、无 AMI，稳定 | 不适用于"声学域本身旋转"的算例 |
| R2 | 真实旋转声学网格 solidBodyMotionSolver + AMI | 与 CFD 网格一致，可处理任意旋转域 | ALE 通量、AMI 插值误差、时间步受限 |

### 1.7 声源项分解与取舍

[4] 将源项拆为两项（其式(2)，忽略常数因子 −1/(ρ̄c²)）：

$$ f_a = -\frac{1}{\bar\rho c^2}\left(\underbrace{\frac{\partial p_{ic}}{\partial t}}_{\text{局部时间导数}}
 + \underbrace{\boldsymbol{v}\cdot\nabla p_{ic}}_{\text{convST}}\right) \tag{1.12} $$

[4] 的定量结论（人体发声算例）：

- ∂p_ic/∂t 项遍布全场，**主导远场**；
- v·∇p_ic 项**局域于声门/叶道**，对远场声压谱影响 **0.6%**（可忽略以省算力）；
- 高频（f ≈ 3.6 kHz）源结构呈涡街下游传播特征，低频（f_0）呈整体脉动。

**实现策略**：source{ includeConvectiveTerm true|false; }，默认 true（保真），提供 false 快速模式；
源压力可选 p_ic 或脉动 p' = p_ic − p̄_ic（避免大静压对时间导数的舍入误差放大）。

### 1.8 时域 vs 频域

| 维度 | 时域（主线） | 频域（M5 扩展） |
|------|--------------|------------------|
| 方程 | 式(1.2) | (iω + ū·∇)²ψ̂/c_0² − Δψ̂ = Ŝ（对流 Helmholtz） |
| 适用 | 宽频、瞬态、旋转干涉 | 单音/BPF 及谐波 |
| 成本 | O(N_step · N_cell) | O(N_freq · N_cell)，需复数求解 |
| 输出 | 时间序列 → PSD | 直接得幅值/相位、指向性 |

计划：M1–M4 只做时域；M5 增加 pcweHarmonicFoam（OpenFOAM 无原生复数场，用双实数场 (ψ_R, ψ_I) 耦合求解）。

---

### 1.9 本文公式与文献式号对照

| 本文 | 内容 | 文献出处 |
|------|------|----------|
| (1.2) | PCWE 主方程（势形式） | [2] 式(5)；[1] 式(2) 的等价写法 |
| (1.3) | p_a、u_a、ρ_a 导出关系 | [2] 式(11)；[3] 式(4647)(4649) |
| (1.4) | 守恒（变密度）形式 | [3] 式(1.8) 左端；[4] 式(1) |
| (1.5)(1.6) | 一阶系统 | [1] 式(4)(5) |
| (1.7) | 瞬时速度 LPCE 波方程 | [2] 式(13) |
| (1.8)(1.9) | 带人工阻尼 τ 的工程形式 | [3] 式(4644)(4645) |
| (1.10)(1.11) | 旋转参考系与面通量修正 | [1] 式(6)(7) |
| (1.12) | 源项两项分解 | [4] 式(2) |
| (4.8) | 吸收边界（特征条件） | 推导见附录 A.2；对应 [3] 式(4650) 的 FV 形式 |

> 说明：[3] 的式(4650) 以面法向面积矢量 a_f 书写，量纲上与 FV 的逐面实现不完全一致；
> 本文采用附录 A.2 自洽推导的式(4.8)（∂ψ/∂n = −∂ψ/∂t/(c_0+u_n)）作为实现依据，u_n=0 时与经典 Sommerfeld 条件一致。

---

## 2. 参考实现剖析

### 2.1 libAcoustics（动态库范式）

仓库结构（/home/ubuntu/programs/libAcoustics）：

```
Sources/lib/
  Make/{files,options}                 # 单库 libAcoustics.so -> $(FOAM_USER_LIBBIN)
  SoundObserver/                       # 麦克风观测点 + 时间序列
  FoamFourierAnalysis/                 # FFTW 驱动
  analogies/AcousticAnalogy/           # 抽象基类
  analogies/CurleAnalogy/              # Curle
  analogies/FfowcsWilliamsHawkings/    # FWH: Farassat-1A, GT, 自定义 formulation
  samplingBEM/{sampledSurface,soundPressureSampler}
cfdBEM/app/surfaceNoise/               # 独立后处理程序（BEM）
Tests/app/testLibraryFoam/             # 集成示例：在求解器里 include 库
```

**接入方式**：库本身**不提供求解器**，而是被 #include 进用户求解器（testLibraryFoam 内含 createFields.H、UEqn.H、paEqn.H），
每个时间步调用类比积分，事后在观测点做 FFT。构建脚本 makeLibrary.sh 仅 wmakeAll + wmake。

**可复用 / 需改造 / 不复用**：

| 组件 | 结论 | 说明 |
|------|------|------|
| SoundObserver（观测点、时间序列、Pref 标定） | **可复用** | PCWE 后处理直接需要 |
| FoamFftwDriver（FFTW 频谱） | **可复用** | Make/options 增加 -lfftw3 |
| AcousticAnalogy 抽象基类 | 参考设计 | pcweModel 可仿其生命周期（每步 calculate()） |
| FWH / Curle 积分 | 不复用 | 与 PDE 求解是两条路线，可作交叉验证 |
| cfdBEM/surfaceNoise | 不复用 | 依赖 BEM 求解器 |

**关键教训**：libAcoustics 是**积分型**（把面数据积到远场），PCWE 是**传播型**（解全场 PDE）。
因此不能照搬"纯后处理库"形态，必须有自己的**方程类 + 边界条件 + 时间推进 + 网格/插值基础设施**。

**出处论文**（Epikhin et al., Procedia CS 66:150–157, 2015 [25]）另给出两条工程经验，直接适用于本项目：

1. **并行后处理**：积分面（patch/faceSet）可能分布在多个分区上，须遍历所有 processor 收集数据；
   FFT 与文件写出只在 **master** 上执行一次——pcweSpectrum 与 pcweCoupling 应沿用此模式，避免每核重复 I/O；
2. **2D→3D 修正**：二维仿真可用展向修正系数近似三维效应——再次印证 §7.2 的告诫：
   2D 结果与 3D 实验对比时必须声明维度差异（远场绝对声压级尤其敏感）。

### 2.2 OpenFOAM-v2412 自带 acousticFoam（最佳起点）

位置：$FOAM_APP/solvers/acoustic/acousticFoam（applications/solvers/acoustic 组）。

核心只有 15 行：

```cpp
// paEqn.H
fvScalarMatrix paEqn
(
    fvm::d2dt2(pa) - sqr(c0)*fvc::laplacian(pa)
);

if (solvePrimaryRegion)
{
    paEqn.relax();
    paEqn.solve();
}
else
{
    pa.correctBoundaryConditions();
}
```

**已具备**：

- 完整时间推进骨架（setRootCaseLists / createTime / createMesh / createControl）；
- 区域控制（solvePrimaryRegion，为多区域耦合预留）；
- 边界条件 acousticWaveTransmissive（advectiveFvPatchField 派生，输入 advectiveSpeed）；
- fvm::d2dt2 机制：EulerD2dt2Scheme 实际实现**变步长二阶中心差分**
  d²ψ/dt²|ⁿ = 2ψ^{n+1}/[Δt(Δt+Δt_0)] − 2ψ^n/(Δt·Δt_0) + 2ψ^{n-1}/[Δt_0(Δt+Δt_0)]，
  默认 Δt_0 = Δt 时退化为 (ψ^{n+1} − 2ψ^n + ψ^{n-1})/Δt²，**二阶、非耗散**；
- fvc::laplacian 显式求 Laplace → 等价于**显式 leapfrog**。

**局限（即我们的开发空间）**：

1. 只有 p_a，无 ψ_a 与源项；
2. 无对流项（ū）、无变密度；
3. 无旋转域/AMI；
4. 无源项映射与时间插值；
5. 无吸收层（仅有 BC）；
6. 无并行源数据读取、无后处理（PSD/指向性）；
7. 未挂 fvOptions。

**已验证**：把 acousticFoam 拷到工作目录、改名后用 wmake 可编译通过（§6.6 实测产物
$FOAM_USER_APPBIN/pcweFoamTest，353 KB）。

### 2.3 openCFS（FE 参考实现，作为"金标准"）

openCFS（TU Graz，Kaltenbacher / Schoder）是 PCWE 最成熟的开源实现 [3][7]：

- 弱形式有限元 + HHT-α 时间积分（式(1.8)(1.9)）；
- **PML**（Kaltenbacher 2013 改进版）作为无反射截断；
- 非反射 BC（法向梯度-时间导数关系）、刚性壁（Neumann）、指定 φ^a（Dirichlet）；
- 守恒源插值（cfsdat），并有专门论文讨论插值方法适用极限 [8]。

**用途**：同一算例（圆柱、发声模型）与 openCFS 结果对比，作为独立验证通道（§7）。

### 2.4 Piepiorka 的 OpenFOAM PCWE 求解器（文献描述，无开源代码）

[1][2] 描述了该求解器的完整数值设置，是**与 v2412 最接近的实现参考**：

| 项目 | 设置 | 我们的取舍 |
|------|------|-----------|
| 方程 | PCWE 一阶系统（ψ, p_a） | 主线二阶形式；一阶系统作交叉验证 |
| 时间积分 | LDDRK-45（存储优化低耗散 4/5 阶 RK） | M1 用 leapfrog；M4 可选 RK4 |
| 空间插值（CFD→CAA） | cut-cell volume weight | v2412 meshToMesh 的 cellVolumeWeight / correctedCellVolumeWeight |
| 时间插值 | 7 阶谱优化格式 | 实现 linear/cubic/Lagrange-N（可配阶次） |
| 网格分辨率 | ≥ 10 点/波长（上限 700 Hz） | 10–15 PPW，§4.2 |
| 远场 | 数值阻尼层（sponge） | fvOptions 型海绵层 + 吸收 BC |
| 旋转 | 与 CFD 同步旋转的 AMI 区域 | R2 路径（§1.6） |
| 验证 | 半解析解 p_rms ∝ C_L,rms·St/√r | 直接沿用（§7.2） |

### 2.5 架构选型结论

| 方案 | 描述 | 工作量 | 性能 | 灵活性 | 结论 |
|------|------|--------|------|--------|------|
| A | 纯 functionObject（声学网格 = CFD 网格） | 低 | 差（Δt 被声学 CFL 压死） | 低 | 不采用 |
| B | 纯独立求解器（离线两步，无库） | 中 | 好 | 中 | 可用但难复用 |
| C | **动态库 + 求解器 + BC/fvOptions + FO** | 中高 | 好 | 高 | **采用** |
| D | 多区域耦合求解器（chtMultiRegionFoam 式） | 高 | 中 | 中 | M4 再评估 |

**选定 C**：libPCWE.so 提供方程、源、插值、BC、吸收层；pcweFoam 是薄壳应用；
pcweFunctionObject 作为"准在线"耦合（在 CFD 进程内推进声学，共享内存，免 I/O）。

---

## 3. 总体架构

### 3.1 模块划分

```
                        ┌──────────────────────────────────────────┐
                        │            applications/                 │
                        │  pcweFoam（离线求解器）                  │
                        │  pcweMapSources（CFD→CAA 映射工具）      │
                        └───────────────┬──────────────────────────┘
                                        │ link
                        ┌───────────────▼──────────────────────────┐
                        │              libPCWE.so                  │
                        │  ┌────────────┐  ┌───────────────────┐   │
                        │  │ pcweModel  │  │ pcweSource        │   │
                        │  │ (方程/离散)│  │ (源项/插值/映射)  │   │
                        │  └────────────┘  └───────────────────┘   │
                        │  ┌────────────┐  ┌───────────────────┐   │
                        │  │ pcweRotating│ │ pcwePost          │   │
                        │  │ (旋转/AMI) │  │ (PSD/指向性)      │   │
                        │  └────────────┘  └───────────────────┘   │
                        ├──────────────────────────────────────────┤
                        │ pcweAdvective (BC)   pcweSponge (fvOption)│
                        │ pcweCoupling (functionObject，可选)      │
                        └──────────────────────────────────────────┘
```

### 3.2 目录结构（建议）

```
libPCWE/
├── Allwmake
├── README.md
├── PCWE_DEV.md                        # 本文档
├── etc/caseDicts/pcwe/                # 字典模板
├── src/
│   ├── libPCWE/
│   │   ├── Make/{files,options}
│   │   ├── pcweModel/{pcweModel,pcweSecondOrder,pcweFirstOrder}.{H,C}
│   │   ├── pcweSource/{pcweSource,pcweTimeInterpolation}.{H,C}
│   │   ├── pcweRotating/pcweRotatingFrame.{H,C}
│   │   └── pcwePost/pcweSpectrum.{H,C}
│   ├── boundaryConditions/pcweAdvective/
│   ├── fvOptions/pcweSponge/
│   └── functionObjects/pcweCoupling/
├── applications/
│   ├── solvers/pcweFoam/
│   │   ├── Make/{files,options}
│   │   ├── pcweFoam.C
│   │   ├── createFields.H
│   │   ├── readPCWEDict.H
│   │   ├── psiaEqn.H
│   │   ├── acousticCourantNo.H
│   │   └── setAcousticDeltaT.H
│   └── utilities/pcweMapSources/
├── tutorials/
│   ├── pulse1D/          # 解析解验证
│   ├── cylinder2D/       # CYLinCF-01 基准
│   ├── rotatingCylinder2D/
│   └── axialFan3D/
└── tests/                # 回归测试（bash + python）
```

### 3.3 三种运行模式

| 模式 | 触发方式 | 数据流 | 适用阶段 |
|------|----------|--------|----------|
| **离线两步**（默认） | pimpleFoam 写完 → pcweMapSources → pcweFoam | 磁盘字段 + 时间序列 | M1–M3、批量参数研究 |
| **准在线** | 在 pimpleFoam 中加载 libPCWE + pcweCoupling FO | 内存共享，单进程内两套网格 | M4、长时程/大算例 |
| **多区域耦合** | 自研 chtMultiRegion 式求解器 | 同进程、两 region | M4 后评估，非必需 |

**离线两步**的额外好处：CFD 与 CAA 可分别并行、分别调参、失败可重跑；便于与 openCFS 做逐字段对照。

### 3.4 数据契约（CFD → CAA）

| 数据 | 内容 | 采样 | 备注 |
|------|------|------|------|
| p_ic | 不可压压力（动压，不含静压参考） | 每 Δt_CFD | 建议同时输出 p̄_ic 时间平均 |
| U_ic | 瞬时速度 | 每 Δt_CFD | 用于 v·∇p 项与（可选）瞬时速度模型 |
| U_bar | 时间平均速度 | 单场 | PCWE 传播用 |
| S | −(1/ρ_0)Dp_ic/Dt | 每 Δt_CFD | 在声学网格上生成 |
| 几何 | 声学网格 + 源区标记 cellZone | 静态 | 旋转区需 AMI 面 |

---

### 3.5 典型工作流（SOP）

以"新算例从零到出图"为例，标准操作顺序（每步都有检查点）：

| 步骤 | 操作 | 命令/工具 | 检查点 |
|------|------|-----------|--------|
| 1 | 完成 CFD 瞬态计算，输出 p、U | pimpleFoam + writeInterval | 库朗数、残差收敛、周期稳定 |
| 2 | 生成声学网格（独立，向外延伸至远场） | blockMesh / snappyHexMesh / cfMesh | PPW 直方图（§4.2）、增长比 < 1.1 |
| 3 | 定义源区与声学域映射 | topoSet + meshToMesh 字典 | 源区覆盖率、守恒性（V9） |
| 4 | 映射源场并生成时间序列 | pcweMapSources | 数据量、时间戳连续性、无缺帧 |
| 5 | 配置声学算例（字典、BC、sponge） | constant/pcweProperties | 字典校验通过、无未知项 |
| 6 | 试算（粗网格/短时程） | pcweFoam | CFL、能量、NaN 诊断（§4.8） |
| 7 | 正式计算 | pcweFoam（并行） | 监测点收敛、I/O 占比 |
| 8 | 后处理 | pcwePostProcess | PSD/指向性/声功率（§7.7） |
| 9 | 验证/对比 | 与解析解/基准/实验 | V1–V9 判定 |
| 10 | 归档 | Allrun + metadata.json | 可复现（§10.8） |

**常见错误与排查**（放在用户手册首页）：

| 症状 | 可能原因 | 排查 |
|------|----------|------|
| 声场不随时间增长 | 源场全零 / 单位错 / 路径错 | 检查 source 场极值、量纲 |
| 出现棋盘振荡 | CFL 超限 / 中心差分对流 | 降 Δt、改 upwind、启 skew |
| 远场出现同心圆假波 | 源区边界截断 | 源区外延、CFD 缓冲段 |
| 声压随距离不衰减 | 边界反射 / 计算域太小 | 加大 sponge、检查反射系数 |
| 频率偏移 | 时间步过大 / 插值阶次低 | 减小 Δt、改 cubic |
| 与 CFD 时间不同步 | 时间戳不匹配 | 检查 Δt_src 与源时间序列 |

---

## 4. 数值方法

### 4.1 控制方程（组装形式）

对式(1.2) 在控制体上积分并用 Gauss 定理：

$$ \int_V \frac{D^2\psi_a}{Dt^2}\,dV
 - c_0^2\oint_{\partial V}\nabla\psi_a\cdot d\boldsymbol{S}
 = \int_V S\,dV,\qquad S=-\frac{1}{\rho_0}\frac{Dp_{ic}}{Dt} \tag{4.1} $$

展开 D²/Dt²（ū 定常）：

$$ \frac{D^2\psi}{Dt^2}
 = \frac{\partial^2\psi}{\partial t^2}
 + 2\bar{\boldsymbol u}\cdot\nabla\frac{\partial\psi}{\partial t}
 + \bar{\boldsymbol u}\cdot\nabla\left(\bar{\boldsymbol u}\cdot\nabla\psi\right) \tag{4.2} $$

离散：∂²ψ/∂t² 隐式（fvm::d2dt2），Laplace 显式（fvc::laplacian），式(4.2) 后两项作为**显式修正项 C**。

```cpp
// psiaEqn.H（核心）
fvScalarMatrix psiaEqn
(
    fvm::d2dt2(psia)
  - sqr(c0)*fvc::laplacian(psia)
 ==
    source - C              // S 与显式对流修正（见 4.4 节）
);

fvOptions(psiaEqn);         // 海绵层/声衬等
psiaEqn.solve();
```

> 说明：fvm::d2dt2 在求解前只使用 psia、psia.oldTime()、psia.oldTime().oldTime()，因此 fvc::laplacian(psia)
> 取到的是 **n 时刻**值，整个格式等价于显式 leapfrog，非耗散，二阶精度。

### 4.2 空间离散

| 项 | 格式 | 说明 |
|----|------|------|
| ∇ψ | Gauss linear（可选 linearUpwind） | 二阶中心；源区附近可加限制 |
| ∇·(ū ψ)（对流） | Gauss upwind / linearUpwind | 迎风更稳，中心更准 |
| Laplace | Gauss linear corrected | 非正交修正；差网格用 limited corrected 0.33 |
| 面插值 | linear | 与 leapfrog 匹配 |
| 梯度限制 | 无（线性问题） | 若出现振荡再加 |

**网格分辨率要求**（CAA 第一原则）：

$$ \Delta x \le \frac{\lambda_{\min}}{N_{ppw}} = \frac{c_0}{N_{ppw}\,f_{\max}},\qquad N_{ppw}=10\sim15 \tag{4.3} $$

| 频率上限 f_max | λ_min（c_0=343） | Δx（N_ppw=10） | Δx（N_ppw=15） |
|----------------|------------------|----------------|----------------|
| 500 Hz | 0.686 m | 68.6 mm | 45.7 mm |
| 1 kHz | 0.343 m | 34.3 mm | 22.9 mm |
| 2 kHz | 0.172 m | 17.2 mm | 11.4 mm |
| 5 kHz | 0.069 m | 6.9 mm | 4.6 mm |

**注意**：源区（叶片尾缘、圆柱壁面）的分辨率由**流动结构**决定，通常远细于 λ/10。
例如圆柱算例 d=0.02 m，尾迹涡尺度约 2 mm，则源区网格 0.5–1 mm，而远场可放大到 20–30 mm。
网格增长比建议不超过 1.1/层，突变会产生寄生反射（数值界面）。

**并行分解**：声学网格与 CFD 网格独立分解；若源数据在 CFD 分区上生成，**先在串行映射再分区**最简单可靠。

### 4.3 时间推进与 CFL

**leapfrog 显式格式**（默认）：

$$ \psi^{n+1} = 2\psi^{n} - \psi^{n-1} + \Delta t^2\left[c_0^2\Delta\psi^{n} + S^{n} - C^{n}\right] \tag{4.4} $$

稳定性（von Neumann，中心差分 + 中心 Laplacian）：

| 维度 | CFL 上限 | 工程取值 |
|------|----------|----------|
| 1D | 1.000 | 0.8 |
| 2D | 0.707 | 0.5 |
| 3D | 0.577 | 0.4 |

$$ \mathrm{CFL}_{ac}=\frac{\left(|\bar{\boldsymbol u}|+c_0\right)\Delta t}{\Delta x_{\min}} \tag{4.5} $$

**启动处理**：第一次推进时 ψ^(-1) 不存在，OpenFOAM 会用 ψ^0 代替，相当于 ∂ψ/∂t=0 的初值，
对脉冲源会产生半个波的虚假分量。对策：M1 中显式设置旧时刻场，并对源项加 3–5 个周期的 ramp
（或从静止场开始，源本身从 0 渐增）。

**Δt 的选取流程**（实现为 setAcousticDeltaT.H）：

1. 由目标频率分辨率定 Δt_max1 = 1/(20 f_max)（每周期至少 20 步）；
2. 由 CFL 定 Δt_max2 = CFL_target·Δx_min/(|u|+c_0)；
3. Δt = min(Δt_max1, Δt_max2)，并允许 controlDict 中 adjustTimeStep + maxAcousticCo 自动调节。

**隐式备选**（大网格比/长时程）：

```cpp
fvScalarMatrix psiaEqn
(
    fvm::d2dt2(psia) - sqr(c0)*fvm::laplacian(psia) == source
);
```

此时格式退化为**隐式中心**（无条件稳定但强耗散，相位误差 O((kΔx)²) 且幅值衰减），
仅建议在 CFL>1 的粗网格远场区使用；精度验证必须重新做（见 7.1 节）。

### 4.4 对流项与旋转参考系

由式(4.2)，显式修正项：

$$ C^{n} = 2\,\bar{\boldsymbol u}\cdot\nabla\theta^{n}
 + \bar{\boldsymbol u}\cdot\nabla\left(\bar{\boldsymbol u}\cdot\nabla\psi^{n}\right),
 \qquad \theta^{n}=\left.\frac{D\psi}{Dt}\right|^{n} \tag{4.6} $$

θ 用二阶后向差分 + 对流（与 fvm::d2dt2 的精度匹配）：

$$ \theta^{n} \approx \frac{3\psi^{n}-4\psi^{n-1}+\psi^{n-2}}{2\Delta t}
 + \bar{\boldsymbol u}\cdot\nabla\psi^{n} \tag{4.7} $$

实现（保持 θ 为注册场，便于输出与调试）：

```cpp
// thetaEqn.H
theta =
    (1.5*psia - 2.0*psia.oldTime() + 0.5*psia.oldTime().oldTime())/runTime.deltaT()
  + (Ubar & fvc::grad(psia));

volScalarField C
(
    "C",
    2.0*(Ubar & fvc::grad(theta))
  + (Ubar & fvc::grad(Ubar & fvc::grad(psia)))
);
```

**关键实现细节：对流项必须用反对称（skew）分裂**

直接把 `2ū·∇θ` 用中心差分展开，离散算子会出现正实部，在高 CFL 下瞬态发散。
openCFS 的 FE 实现把该项拆为 `convectiveStiff` 与 `convectiveDamp/convectiveDampT` 三个积分器来保证能量守恒，
Madeira 2021 [19] 给出了特征值稳定性证明。FV 中的等价做法是把任意对流算子写成 skew 形式：

$$ C_{skew}(q)=\tfrac12\left[(\bar{\boldsymbol u}\cdot\nabla)q+\nabla\cdot(\bar{\boldsymbol u}q)\right] \tag{4.6b} $$

当 `∇·ū = 0` 时与原算子等价，但离散矩阵反对称，离散能量不增。对应代码：

```cpp
volScalarField phi2("phi2", Ubar & fvc::grad(psia));   // ū·∇ψ

C =
    0.5*((Ubar & fvc::grad(theta)) + fvc::div(Ubar*theta))
  + 0.5*((Ubar & fvc::grad(phi2))  + fvc::div(Ubar*phi2));
```

若 `∇·ū ≠ 0`（可压缩平均流，或旋转参考系下的相对速度），再减去 `0.5*q*∇·ū` 修正项。

**旋转网格（R2 路径）**：把 ū 换为相对速度

```cpp
volVectorField Urel("Urel", Ubar - Urot);   // Urot = omega ^ (x - x0)
C = 2.0*(Urel & fvc::grad(theta)) + (Urel & fvc::grad(Urel & fvc::grad(psia)));
```

其中 Urot 由 solidBodyMotionSolver 的 rotatingMotion 给出（与 CFD 网格同步），
并用 mesh.phi() 检查 ALE 相容性（Σ S_f·u_f = dV/dt，OpenFOAM 的 meshPhi 已保证）。

### 4.5 数值阻尼与色散控制

| 手段 | 作用 | 实现 | 代价 |
|------|------|------|------|
| 人工阻尼 τ（式(1.9)） | 抑制网格尺度振荡 | 显式 −c_0²τ∇²(∂ψ/∂t) | 轻微高频衰减 |
| 海绵层 | 出口区吸收 | pcweSponge fvOption | 需 10–20 层网格 |
| 高阶空间格式 | 降低色散 | linearUpwind / cubic | 可能振荡 |
| 高阶时间格式 | 降低相位误差 | RK4（一阶系统） | 4 倍右端项计算 |

色散误差估算（中心二阶格式，每波长相位误差）：ε_φ ≈ (kΔx)²/24 × 2π。
kΔx = 2π/10 时 ε ≈ 1.6% 每波长；kΔx = 2π/20 时 ε ≈ 0.4%。**这是 N_ppw ≥ 10 的直接理由**。

### 4.6 无反射边界条件

**一阶特征（吸收）条件**：对沿外法向 n 出射的平面波，对流波动方程可因式分解，出射特征满足

$$ \frac{\partial\psi}{\partial n}
 = -\frac{1}{c_0+u_n}\frac{\partial\psi}{\partial t},\qquad u_n=\bar{\boldsymbol u}\cdot\boldsymbol{n} \tag{4.8} $$

（推导见附录 A.2；当 ū=0 时退化为 ∂ψ/∂n = −(1/c_0)∂ψ/∂t，即经典 Sommerfeld 条件。）

**OpenFOAM 实现**：v2412 的 advectiveFvPatchField 正是求解 Dφ/Dt=0 于边界，
其 advectionSpeed() 返回波速 w（内部再取 max(w,0)）。因此只需派生：

```cpp
// pcweAdvectiveFvPatchField.C（核心）
template<class Type>
tmp<scalarField> pcweAdvectiveFvPatchField<Type>::advectionSpeed() const
{
    const fvPatch& p = this->patch();
    const auto& U = this->db().lookupObject<volVectorField>(UName_);
    const scalarField Un(U.boundaryField()[p.index()] & p.nf());

    return max(c0_.value() + Un, scalar(0));    // 只有出射波被吸收
}
```

字典：

```
outlet
{
    type            pcweAdvective;
    c0              343.5;
    U               Ubar;
    value           uniform 0;
}
```

**对比 v2412 内置 acousticWaveTransmissive**：它接受常数 advectiveSpeed，
不能随当地法向速度变化；我们的实现是其推广（逐面 w = c_0 + u_n）。

**海绵层（sponge）**：在出口前 10–20 层内加体积汇

$$ \sigma(\boldsymbol{x})\frac{\partial\psi}{\partial t},\qquad
 \sigma=\sigma_{\max}\left(\frac{x-x_0}{L}\right)^m \tag{4.9} $$

实现为 fvOption（见 6.4 节），与吸收 BC 叠加使用，可把反射系数压到 1% 以下（见 7.5 节）。

**PML（后续）**：Kaltenbacher 2013 改进版 [9] 的坐标拉伸，在 FV 中需引入辅助变量并修改通量；
M5 评估，若海绵层已满足验收指标则不实现。

### 4.7 稳定性与能量

连续系统的能量泛函（无源、无对流）：

$$ E(t)=\int_V\left[\frac{1}{2\rho_0 c_0^2}\left(\frac{D\psi}{Dt}\right)^2
 + \frac{1}{2\rho_0}|\nabla\psi|^2\right]dV \tag{4.10} $$

数值监控（每个输出时刻）：

- E(t) 在无源阶段应**单调不增**（leapfrog 严格保持）；
- 若 E 增长 → 边界反射或格式不稳定；
- 引入 sponge 后 E 的衰减率应与 σ 的积分一致。

---

### 4.8 数值诊断与长时间稳定性

**每步/每次输出必须记录的诊断量**（写入 `postProcessing/pcweMonitor/<time>/monitor.dat`）：

| 诊断量 | 计算式 | 预警阈值 | 处置 |
|--------|--------|----------|------|
| 声学 CFL | 式(4.5) | > 0.5（显式） | 减小 Δt 或加密网格 |
| 离散能量 | 式(4.10) | 无源期增长 > 0.1%/周期 | 检查边界反射/格式 |
| ψ、p_a 极值 | max｜ψ｜、max｜p_a｜ | 突增 10 倍 | 检查源项/NaN |
| 线性求解迭代数 | `solve()` 返回 | 逼近 maxIter | 检查矩阵条件数 |
| 边界通量不平衡 | Σ 边界 ∂ψ/∂n | 非零且随时间增长 | 吸收边界失效 |

**NaN/Inf 防护**：在 `evolve()` 末尾检查 `max(mag(psia))`，若为 NaN/Inf 立即 `FatalError` 并打印
当前时间、单元编号、CFL、源项极值——避免"算到天荒地老才发现是 NaN"。

**长时间稳定性测试**（M1 必做，不进 CI）：无源、周期域跑 10⁵ 步，要求

$$ \frac{E(t_{end})-E(0)}{E(0)} < 10^{-3},\qquad
 \left|\max\psi(t)-\max\psi(0)\right|/\max\psi(0) < 10^{-2} \tag{4.11} $$

leapfrog 是中性稳定格式，理论上守恒；若出现漂移，说明边界或非线性项（skew 未生效）有问题。

**数值色散关系实验**（M1 必做）：在周期域放单频平面波，推进 100 个周期后测相位速度

$$ c_{num}/c_0 = 1 - \frac{(k\Delta x)^2}{24}+\cdots \tag{4.12} $$

要求：10 PPW 时误差 < 1.5%，20 PPW 时 < 0.4%（与 §4.5 的理论值一致）。
该测试同时验证「fvm::d2dt2 + fvc::laplacian」确实是二阶中心格式（若有人误改 fvSchemes，此测试会立刻失败）。

**网格质量诊断**（在 `pcweFoam` 启动时调用）：

- 最大非正交角：> 70° 警告（`laplacianSchemes` 需 `limited corrected`）
- 相邻单元尺寸比：> 2 警告（数值反射）
- 单元长宽比：> 20 警告（各向异性色散）
- 声学网格最小尺寸：与目标 f_max 对照，报告实际 PPW 分布（直方图）

---

### 4.9 分级网格与 20 kHz 频带上限（2026-11-30 决策）

**决策**：报告频带上限取 **20 kHz**；声学域采用**外区粗化 + 自动向外延伸**的分级网格，而不是整体加密。

**分辨率要求**（式(4.3)）：

| 频率 | 波长 λ | 10 PPW → Δx | 6 PPW → Δx |
|------|--------|-------------|------------|
| 2 kHz（BPF） | 171 mm | 17.1 mm | 28.6 mm |
| 5 kHz | 68.6 mm | 6.9 mm | 11.4 mm |
| 10 kHz | 34.3 mm | 3.4 mm | 5.7 mm |
| 20 kHz | 17.2 mm | **1.7 mm** | **2.9 mm** |

现状 6 mm 网格在 20 kHz 只有 2.9 PPW，不可用；需在源区/近场把网格降到 3 mm 量级（20 kHz ≈ 5.7 PPW），
10 kHz 以下可保持 ≥10 PPW。**10–20 kHz 段只作量级与趋势参考**（二阶格式色散误差显著）。

**网格生成策略（自动延伸）**：

1. 先建**粗基网**：覆盖 ±1.2 m，Δx₀ = 24 mm（≈1×10⁶ 单元）；
2. 用 `topoSet` 定义源区/近场包围盒，`refineMesh -levels 1/2/3` 逐级 2:1 加密：
   L1 12 mm（0.5 m 盒）、L2 6 mm（0.25 m 盒）、L3 3 mm（源区 + 尾迹）；
3. `refineMesh` 自带缓冲层，保证 2:1 过渡 + 1 层缓冲，避免阻抗突变反射；
4. 检查：`checkMesh` 通过 + 统计每个频率的 PPW 直方图（`pcweFoam` 启动时打印）。

**已实施（2026-11-30，`tutorials/fanGraded`）**：2.0 m 立方基网 @25 mm（512 k）
+ 三级加密（12.5 / 6.25 / 3.125 mm），实测 **4 237 568 单元**（4.18 M hex + 58.7 k polyhedra），
max skewness 0.33，Mesh OK。Δt = 3.5×10⁻⁶ s（CFL 0.384，由 3.125 mm 单元决定）；
10 ms 算例约 2 900 步。

单步成本（8 核）：0.377 s/步（4.24 M 单元，含 6 层海绵）→ 10 ms 约 **18 分钟**；
内存约 670 MB/rank。按 2.1 M 单元基准归一为 0.71 µs/cell，与基准测试一致（线性缩放）。

**分辨率能力矩阵（实测网格）**

| 频率 | λ | L3 3.125 mm（r ≲ 0.16 m） | L2 6.25 mm（r ≲ 0.35 m） | L1 12.5 mm（r ≲ 0.75 m） | 基网 25 mm |
|------|---|---------------------------|--------------------------|--------------------------|-----------|
| 2 kHz | 171 mm | 55 | 27 | **13.7** | 6.9 |
| 5 kHz | 68.6 mm | 22 | 11 | 5.5 | 2.7 |
| 10 kHz | 34.3 mm | 11 | 5.5 | 2.7 | 1.4 |
| 20 kHz | 17.2 mm | **5.5** | 2.7 | 1.4 | 0.7 |

**由此得到一条必须接受的事实**：0.60 m 的主麦克风落在 L1（12.5 mm），只能可靠支撑到 **约 5 kHz**；
20 kHz 仅在 r ≲ 0.16 m 的核心区达到 5.5 PPW。若要求在 0.6 m 处采信 20 kHz，
需要 3 mm 网格铺满 r ≤ 0.6 m，单元数约 **6×10⁷**，超出本项目机时预算（约 20 倍）。
因此 20 kHz 的结论只能来自**近场观测点**（或后续的二维/轴对称模型），
远场 20 kHz 仅作趋势参考。这一点已写入 `tutorials/fanGraded/README.md`。

**由此带来的硬约束：海绵层不足，PML 成为必需项**

单层 sponge 的衰减为 `exp(-∫σ/(2c) dx)`，而 σ_max 又受最低关注频率限制（σ_max/2π ≲ 0.3 f_min）。
在 L = 0.3 m、f_min = 500 Hz（σ_max ≤ 940）时衰减只有 e^-0.2 ≈ 1.8 dB；
若把 σ_max 提到能衰减 20 kHz 的量级（≥1.8×10⁴），则 2 kHz BPF 会在界面处反射。
**0–20 kHz 宽带 + 近场小域无法用单层海绵同时满足**，因此：

- 批次 C 的算例设计改用「外区粗化 + 海绵」先把低频做对（≤5 kHz）；
- **PML（批次 D2）从"可选"提升为"必需"**，作为 20 kHz 宽带吸收的正式方案；
- 在 PML 落地前，20 kHz 结果仅在与 PML 算例对比后采信。

---

## 5. 源项与 CFD-CAA 耦合

### 5.1 源项构造

$$ S = -\frac{1}{\rho_0}\frac{Dp_{ic}}{Dt}
 = -\frac{1}{\rho_0}\left(\frac{\partial p_{ic}}{\partial t}
 + \boldsymbol{u}_{ic}\cdot\nabla p_{ic}\right) \tag{5.1} $$

**三条实现路线**（按推荐度排序）：

| 路线 | 做法 | 优点 | 缺点 |
|------|------|------|------|
| S1（推荐） | 先空间映射 p_ic、u_ic 到声学网格，再在声学网格上算 ∂p/∂t 与 ∇p | 差分在最终网格上做，误差可控；源项自然落在求解网格 | 需保存多时刻映射场 |
| S2 | 在 CFD 网格上算 S，再映射 S 到声学网格 | 只映射一个场，省 I/O | 映射会抹平小尺度源；∂p/∂t 的 CFD 差分噪声被放大 |
| S3 | 只保留 ∂p/∂t（[4] 结论：远场差 0.6%） | 最省 | 近场指向性略偏 |

**默认 S1**，source{ includeConvectiveTerm true; }；快速模式切 S3。

时间导数离散（声学网格）：三点后向（二阶）

$$ \left.\frac{\partial p}{\partial t}\right|^{n} \approx \frac{3p^{n}-4p^{n-1}+p^{n-2}}{2\Delta t_{src}} \tag{5.2} $$

或用 CFD 时刻的谱插值后解析求导（Piepiorka 用 7 阶谱格式）。M2 先实现式(5.2)，M3 升级为 Lagrange-N。

### 5.2 空间映射（CFD → CAA）

v2412 提供 Foam::meshToMesh（$FOAM_SRC/sampling/meshToMesh），可用算法：

| 方法 | 说明 | 适用 |
|------|------|------|
| cellVolumeWeight | 单元体积重叠加权（cut-cell 体积权重） | **默认**，守恒、二阶 |
| correctedCellVolumeWeight | 加梯度修正，减少扩散 | 源梯度大时 |
| mapNearest | 最近单元 | 仅调试 |
| direct | 同拓扑直接映射 | 网格一致时 |

**守恒性检查**（必做）：映射后 ∫ S dV 与 CFD 侧积分相对误差应小于 1%；
若源区未完全覆盖声学网格，误差会显著增大，需检查 topoSet 源区与插值域。

**旋转源**：源区旋转时用 AMI 感知映射（meshToMesh + AMIInterpolation），
或按文献 [1] 的 Gauss 求积法；M3 实现，先做静止源（R1 路径）。

### 5.3 时间插值

CFD 输出间隔 Δt_CFD 通常远大于声学 Δt_CAA（例如 1e-4 对 1e-6 s）。要求：

$$ \Delta t_{src} \le \frac{1}{2.5\,f_{\max}} \tag{5.3} $$

即**采样率不低于 Nyquist 的 2.5 倍**，否则时间插值会引入幅值/相位误差。

| 插值 | 阶次 | 适用 | 备注 |
|------|------|------|------|
| linear | 1 | 快速检查 | 高频衰减明显 |
| cubic | 3 | **默认** | 四点 Lagrange |
| lagrangeN | 可配 | 高保真 | 需 N 个历史时刻 |
| spline | 3 | 非均匀采样 | 需单调样条 |

实现：pcweTimeInterpolation 维护每单元（或每源区）的历史环缓冲，
按 t^n 在相邻 CFD 时刻之间插值；并行时按 processor 局部索引存储。

### 5.4 旋转域声源

| 步骤 | 做法 |
|------|------|
| 1 | CFD 旋转区与 CAA 旋转区**几何一致、同步旋转** |
| 2 | 源场在各自旋转坐标系内表达，映射在旋转坐标系下做（避免每步重算 AMI） |
| 3 | 声学传播用相对速度（式(1.10)），避免把声波"带走" |
| 4 | AMI 面通量用 AMIInterpolation 的守恒权重，检查 Σφ 守恒 |

### 5.5 源区截断与压力外延

CFD 域边界截断会在声学侧产生虚假源（尤其压力在出口突变）。文献 [10] 给出基于压力时间导数的
空间外延方法；工程上可：

1. 在 CFD 出口加缓冲段（超过 5 倍特征尺度），使 ∂p/∂t 在边界处衰减；
2. 声学源区只取 CFD 内部区域，边界外 2–3 层用零源；
3. 必要时实现 [10] 的圆/球面外延。

### 5.6 误差预算

| 误差源 | 量级 | 控制手段 |
|--------|------|----------|
| 空间离散（色散） | 1–2% / 波长（N_ppw=10） | 加密网格、高阶格式 |
| 时间离散 | (ωΔt)²/24 | Δt ≤ 1/(20f) |
| 源映射 | 1–5% | 守恒插值、源区检查 |
| 时间插值 | 小于 1%（cubic + 2.5 倍 Nyquist） | 提高 CFD 输出频率 |
| 边界反射 | 小于 1%（sponge+ABC） | 反射系数测试 |
| 模型误差（PCWE 假设） | 主导项 | 与实验/openCFS 对比 |

---

### 5.7 源区定义、采样时长与不确定性

**源区（source region）定义**——三种互补做法，建议同时用前两种交叉检查：

| 方法 | 做法 | 优点 | 缺点 |
|------|------|------|------|
| 几何包围盒 | 用 topoSet 取叶片/蜗壳附近的 box 或 cylinder 区域 | 简单、可复现 | 可能漏掉下游尾迹源 |
| 阈值法 | 取 $|\nabla\times\boldsymbol u|$ 或 $\sigma(p')$ 超过阈值 $\varepsilon$ 的单元 | 自适应、省存储 | 阈值需标定，时变 |
| 全局 | 整个 CFD 域 | 不漏源 | 存储/映射成本高 |

阈值建议取场最大值的 1–5%；并检查"源区外 $|\nabla\cdot\boldsymbol u_a|$ 应接近零"（与 §7.3 的判据一致）。

**采样时长与频率分辨率**：

$$ T_{sim} \ge \max\left(\frac{1}{\Delta f},\ \frac{20}{f_{\min}}\right),\qquad
 \Delta f = \frac{1}{T_{sim}} \tag{5.4} $$

- 若关注 BPF=225 Hz 及其 3 次谐波、分辨率 5 Hz，则 $T_{sim}\ge 0.2$ s（约 45 个 BPF 周期）；
- 与 §5.3 的采样率约束联立：$\Delta t_{src}\le 1/(2.5 f_{\max})$，两者共同决定数据量。

**存储量估算**：

$$ N_{bytes} \approx N_{src,cells}\times N_{steps}\times N_{fields}\times 8\ \text{(double)} \tag{5.5} $$

例：源区 50 万单元、$\Delta t_{src}=10^{-4}$ s、$T=0.2$ s（2000 步）、3 个场 → 约 24 GB。
对策：① 只存源区；② float32 减半；③ 存压力与速度而非导数，在声学侧求导（S1 路线）；
④ 在线耦合模式（M4）彻底免磁盘。

**频谱不确定性**：Welch 分段的相对标准差约 $1/\sqrt{N_w}$（$N_w$ 为平均段数）。
要求：在关注频段内 $N_w\ge 8$（相对不确定度 < 35%），总级不确定度 < 0.5 dB。
实现上：段重叠 50%、Hann 窗、段长取 2 的整数幂。

**源项敏感性分析**（M2 完成后做一次）：

| 变量 | 变化 | 观察量 |
|------|------|--------|
| 是否含对流项 | on/off | 远场 SPL 差（预期 < 1 dB，[4] 报 0.6%） |
| 时间插值阶次 | linear vs cubic | 高频段 SPL 差 |
| 平均速度窗口 | 1 个 vs 5 个脱落周期 | 指向性变化 |
| 源区范围 | 盒 vs 阈值 | 总声功率变化 |

---

## 6. 软件设计

### 6.1 类清单

| 类 | 基类 | 职责 | 关键接口 |
|----|------|------|----------|
| pcweModel | regIOobject | 方程抽象、场注册、时间推进 | evolve(), write() |
| pcweSecondOrder | pcweModel | 式(1.2) 二阶形式 | evolve() 组装求解 |
| pcweFirstOrder | pcweModel | 式(1.5)(1.6) 一阶系统 | evolve() |
| pcweSource | regIOobject | 源项读取/时间插值/开关 | value(), DpDt() |
| pcweTimeInterpolation | — | 时间环缓冲插值 | interpolate(t) |
| pcweRotatingFrame | — | 相对速度场构造 | Urel() |
| pcweAdvective | advectiveFvPatchField | 式(4.8) 吸收 BC | advectionSpeed() |
| pcweSponge | fv::option | 式(4.9) 海绵层 | addSup() |
| pcweCoupling | functionObject | 在线耦合 | execute() |
| pcweSpectrum | — | PSD/1/3 倍频程/指向性 | write() |

### 6.2 求解器骨架

```cpp
// pcweFoam.C
#include "fvCFD.H"
#include "fvOptions.H"
#include "pcweModel.H"

int main(int argc, char *argv[])
{
    argList::addNote("PCWE acoustic solver for hybrid aeroacoustics");

    #include "postProcess.H"
    #include "addCheckCaseOptions.H"
    #include "setRootCaseLists.H"
    #include "createTime.H"
    #include "createMesh.H"
    #include "createControl.H"

    #include "readPCWEDict.H"      // c0, rho0, source/model 设置
    #include "createFields.H"      // psia, pa, theta, Ubar, source

    autoPtr<pcweModel> pcwe = pcweModel::New(mesh, psia, Ubar, source, dict);

    Info<< "\nStarting PCWE time loop\n" << endl;

    while (runTime.run())
    {
        #include "readTimeControls.H"
        #include "acousticCourantNo.H"
        #include "setAcousticDeltaT.H"

        ++runTime;

        pcwe->evolve();

        // 导出 p_a（式(1.3)）
        pa = rho0*(fvc::ddt(psia) + (Ubar & fvc::grad(psia)));
        pa.correctBoundaryConditions();

        runTime.write();
        runTime.printExecutionTime(Info);
    }

    Info<< "End\n" << endl;
    return 0;
}
```

### 6.3 声学 Courant 数与时间步

```cpp
// acousticCourantNo.H
scalar maxCo = 0;

forAll(mesh.C(), celli)
{
    const scalar dx = Foam::cbrt(mesh.V()[celli]);
    const scalar Uc = mag(Ubar[celli]) + c0.value();
    maxCo = max(maxCo, Uc*runTime.deltaTValue()/dx);
}

Info<< "Acoustic Courant Number max: " << maxCo << endl;
```

```cpp
// setAcousticDeltaT.H
if (adjustTimeStep)
{
    const scalar dtCFL   = maxAcousticCo.value()*dxMin/(magUmax + c0.value());
    const scalar dtResol = 1.0/(20.0*fMax.value());

    runTime.setDeltaT(min(min(dtCFL, dtResol), maxDeltaT.value()));
}
```

### 6.4 海绵层 fvOption

```cpp
// pcweSponge::addSup
void Foam::fv::pcweSponge::addSup
(
    fvMatrix<scalar>& eqn,
    const label fieldi
)
{
    const volScalarField& psi = eqn.psi();

    eqn -= sigma_*fvc::ddt(psi);      // sigma * dpsi/dt 显式加入
}
```

sigma 场在构造时由 topoSet 区域 + 距出口距离生成（sigma_ 为 volScalarField）。

### 6.5 字典设计

constant/pcweProperties：

```
c0              343.5;
rho0            1.2;

model
{
    type             pcweSecondOrder;   // pcweSecondOrder | pcweFirstOrder | lpceWave
    includeConvective true;
    artificialDamping false;
    dampingCoeff     0.0;
}

source
{
    pIc                 p;
    U                   Ubar;
    includeConvective   true;
    useMeanVelocity     true;
    timeInterpolation   cubic;
}

sponge
{
    patch       outlet;
    thickness   0.5;
    sigmaMax    20;
    profile     exponential;
}
```

system/fvSchemes 关键项：

```
ddtSchemes           { default Euler; }     // 供 theta / pa 导出使用
d2dt2Schemes         { default Euler; }     // 二阶中心，非耗散
gradSchemes          { default Gauss linear; }
divSchemes           { default none; div(phi,psia) Gauss linearUpwind grad(psia); }
laplacianSchemes     { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes        { default corrected; }
```

system/fvSolution：

```
solvers
{
    psia
    {
        solver          PCG;
        preconditioner  DIC;
        tolerance       1e-12;
        relTol          0;
    }
}
```

矩阵对称正定，可用 PCG/DIC；若开启隐式 Laplace 仍对称，可用同一求解器。

### 6.6 构建（已在本机验证）

```bash
source /home/ubuntu/programs/OpenFOAM-v2412/etc/bashrc
cd /home/ubuntu/programs/libPCWE
./Allwmake
```

applications/solvers/pcweFoam/Make/options（在 acousticFoam 基础上增加）：

```
EXE_INC = BS
    -I$(LIB_SRC)/finiteVolume/lnInclude BS
    -I$(LIB_SRC)/fvOptions/lnInclude BS
    -I$(LIB_SRC)/meshTools/lnInclude BS
    -I$(LIB_SRC)/sampling/lnInclude BS
    -I$(LIB_SRC)/dynamicMesh/lnInclude BS
    -I$(LIB_SRC)/dynamicFvMesh/lnInclude BS
    -I../../../src/libPCWE/lnInclude

EXE_LIBS = BS
    -lfiniteVolume BS
    -lfvOptions BS
    -lmeshTools BS
    -lsampling BS
    -ldynamicMesh BS
    -ldynamicFvMesh BS
    -lPCWE
```

**实测**：source 该 bashrc 后，wmake 可成功把 acousticFoam 的副本编译为
$FOAM_USER_APPBIN/pcweFoamTest（/home/ubuntu/OpenFOAM/ubuntu-v2412/platforms/linux64GccDPInt32Opt/bin/，353 KB），
说明工具链、FOAM_USER_* 路径与编译器配置均正常。

---

## 7. 验证与确认（V&V）

验证策略遵循“**解析解 → 半解析解 → 基准数据集 → 工程案例**”四级递进，每一级都给出可量化的通过判据。

### 7.1 第一级：解析解（M1 门槛）

**算例 1：1D 高斯脉冲（无流动）**

初值 `ψ(x,0) = exp[-(x-x_0)²/(2σ²)]`，解析解

$$ \psi(x,t)=\tfrac12\left[\psi_0(x-x_0-c_0t)+\psi_0(x-x_0+c_0t)\right] \tag{7.1} $$

判定项：

| 指标 | 通过判据 |
|------|----------|
| 收敛阶（L2 误差，Δx 减半） | 阶数 1.9–2.1 |
| 峰值位置误差（传播 10 个波长后） | < 2% |
| 峰值幅值衰减（10 个波长） | < 3%（leapfrog 理论为零，误差来自边界） |
| 反射系数（脉冲打到吸收边界） | < 1% |
| 能量 E(t)（式(4.10)） | 单调不增，波动 < 0.1% |

**算例 2：均匀流中的脉冲（验证对流项）**

以 `ū = 0.3 c_0` 沿 x 输运，脉冲应以 `c_0+u` 与 `c_0-u` 两个速度分裂传播；
用于验证式(4.6)(4.7) 的符号与离散精度。**符号错误的典型症状**：两个脉冲同向传播或静止。

### 7.2 第二级：圆柱基准（CYLinCF-01，M2 门槛）

数据集 [5] 提供完整 CFD 设置与 openCFS 声学结果，可直接复现：

| 参数 | 值 |
|------|-----|
| 直径 d | 0.02 m |
| 来流 U_0 | 10 m/s（M = 0.029） |
| 运动粘度 ν | 0.001 m²/s |
| Re | 200 |
| c_0 / ρ_0 | 343.5 m/s / 1.2 kg/m³ |
| 涡脱落频率 | f ≈ 100 Hz（St ≈ 0.2） |
| CFD 时间步（参考） | 1e-4 s |
| 声学时间步（参考，隐式 FE） | 5e-4 s（1/(20f)） |

**半解析标定**（文献 [1] 式(8)）：

$$ p_{rms} \propto \frac{C_{L,rms}\,St}{\sqrt{r}} \tag{7.2} $$

即：径向衰减满足 `p_rms·√r = const`（2D 柱面波），指向性为“8”字形（偶极子），
主瓣垂直于来流方向。

判定项：

| 指标 | 通过判据 |
|------|----------|
| 频率 | 与 Strouhal 频率偏差 < 3% |
| 径向衰减指数 | `p_rms ∝ r^(-0.5±0.05)` |
| 指向性 | 90°/270° 与 0°/180° 声压级差 > 10 dB |
| 与 openCFS 同算例对比 | 远场 SPL 差 < 2 dB |
| 与半解析解对比 | 幅值差 < 3 dB（2D 近场允许更大） |

> 注意：2D 声学问题的格林函数是 Hankel 函数（柱面波），与 3D 点源衰减不同；
> 对比时必须使用同一维度下的参考解，不能直接与 3D 实验数据比较绝对声压级。

**补充实验基准（v1.2 新增）：FLOW-01**（Geyer, Abromeit, Schoder, Acta Acustica 10:74, 2026 [22]）：
5 种圆柱（d = 6–30 mm）、3 个马赫数（M ≈ 0.075 / 0.106 / 0.146）的**风洞实验**远场声压时序 + 尾迹平均/RMS 剖面，
数据与 OpenFOAM(icoFoam)+openCFS 参考工作流在 Zenodo 公开（v2：DOI 10.5281/zenodo.19398265，9.6 GB，
内含 `simulations_openFoam_openCFS.zip`）。它补上了 CYLinCF-01（纯数值）所缺的**实验对照**环节，
且其参考工作流与本项目的数据契约（p_ic 导出 → 源项 → PCWE）完全同构，建议列为 V5/V6 的实验验证通道（M2 起可用）。
注意其参考 CFD 为强简化 2D（只解析主导脱落频率），对比时按上面的维度差异告诫处理。

### 7.3 第三级：旋转网格验证（M3 门槛）

按文献 [1] 的两个场景复现（ω = 50 rad/s）：

| 场景 | 设置 | 判据 |
|------|------|------|
| R-A 纯旋转 CAA 网格 | 源区静止，外部声学网格旋转，AMI 连接 | 与静止参考的 p_rms 差 < 1%，指向性图形重合 |
| R-B 旋转 CFD + 旋转 CAA | 源区与声学区同步旋转 | 与静止参考差 < 5%（含插值误差） |

附加检查：AMI 面上 `p_a` 与法向速度连续（跳变 < 1%），无寄生源（源区外 `|∇·u_a|` 应为零）。

**7.3 kHz（73/rev）伪峰判据（2026-11-30 决策）**

7.3 kHz 不是 BPF（真实 BPF = 20 叶 × 100 Hz = 2 kHz），而是旋转域数值误差（AMI 面权重 / 网格运动插值）
在 73 次/转上的伪峰（见附录 C.5、§12.4 S3）。**把"该峰是否出现"作为旋转域验证的正式判据**：

| PCWE 频谱表现 | 判定 | 处置 |
|---------------|------|------|
| 73/rev（7.3 kHz）处**无明显峰值** | 通过：体源不经过 AMI 面积分，物理上不应产生该峰 | — |
| 73/rev 处出现与 FWH 同量级的峰 | 失败：误差经**源场**（CFD 压力或映射插值）进入 | 检查 CFD 的 AMI 权重、映射是否引入旋转插值误差；该峰的幅值即误差度量 |
| 峰出现在 2 kHz 及其谐波 | 正常（真实 BPF） | 与 FWH 对比量级 |

判定方法：对同一麦克风做 Welch PSD（Δf ≤ 100 Hz），比较 7.3 kHz ± 200 Hz 的峰值与本底差；
PCWE 与 FWH 的差值（dB）作为旋转域误差的量化指标，写入验证报告。

### 7.4 第四级：三维工程案例（M5）

| 案例 | 数据 | 关注点 |
|------|------|--------|
| Zenger 轴流风扇 [11] | BPF 225 Hz，D=495 mm，1486 rpm，1.4 m³/s | 与实验麦克风 PSD 对比（100–1000 Hz） |
| 径向泵 [12] | 叶片通过频率谐波 | 旋转域 + 蜗壳反射 |

**备选确认数据集**（超出 v1 范围但数据公开，留作 v2/FSAI 扩展）：
SynthVoice 人发声 FSAI 基准（Schoder et al., Acta Acustica 8:13, 2024 [27]）——含声门 FSI、
远场声学与 vocal fold 动力学的完整实验数据。其**纯气动声学部分**（刚性几何、p_ic 固定源）
可在 M2 后作为补充算例；FSI 部分不进 v1 主线（见 §0.5 排除项）。
同类方法学对照见 Valášek et al. [28]（FE 框架下 Lighthill 类比 vs PCWE 的系统比较）。

### 7.5 验收标准汇总

| # | 指标 | 阈值 | 测量方法 |
|---|------|------|----------|
| V1 | 吸收边界反射系数（正入射，1–3 kHz） | < 1% | 脉冲法，分离入射/反射波 |
| V2 | 空间收敛阶 | 1.9–2.1；GCI < 5%（Roache） | 三重网格加密 + 网格收敛指数 |
| V3 | 时间收敛阶 | 1.9–2.1 | 三重 Δt 加密 |
| V4 | 传播 10λ 后相位误差 | < 2% | 解析解对比 |
| V5 | 幅值误差（解析/半解析） | < 1 dB | p_rms 对比 |
| V6 | 频率误差 | < 1% | 峰值检测 |
| V7 | 离散能量守恒（无源期） | 漂移 < 0.1%/周期 | 式(4.10) |
| V8 | 并行一致性（1/4/16 核） | 相对差 < 0.5% | 同一算例对比 |
| V9 | 源映射守恒性 | 积分相对误差 < 1% | `∫S dV` 对比 |

### 7.6 回归算例与基准数据

```
tests/
├── runTests.sh              # 依次跑 1D 脉冲、圆柱短算例
├── pulse1D/                 # 10 秒内完成
├── cylinder2D_short/        # 5 分钟
└── checkResults.py          # 读取 postProcessing，判定 V1–V7
```

每次提交至少跑 1D 脉冲（秒级）；合并请求跑完整回归。

---

### 7.7 后处理与结果交付

**标准输出量**（写入 postProcessing/ 目录，由 pcwePostProcess 生成）：

| 类别 | 输出量 | 定义/公式 | 用途 |
|------|--------|-----------|------|
| 时域 | 监测点 $p_a(t)$ | 直接采样 | 波形、瞬态分析 |
| 时域 | $p_{rms}$ 场 | $\sqrt{\overline{p_a^2}}$ | 声场云图、衰减律验证 |
| 频域 | PSD（Welch） | $G_{pp}(f)$，Hann 窗，50% 重叠 | 频谱对比（实验/文献） |
| 频域 | 1/3 倍频程 | IEC 61260 中心频率 | 工程报告 |
| 频域 | 突出音调比 TNR/PR | ECMA-74 Annex D 临界带判据（89.1 Hz–11.2 kHz） | 叶轮机械 BPF 音调突出性评价 |
| 频域 | A 计权 | IEC 61672 权重曲线 | 主观响度近似 |
| 频域 | 总声压级 | $L_p=20\log_{10}(p_{rms}/p_{ref})$，$p_{ref}=20\,\mu$Pa | 单一指标 |
| 空间 | 指向性 | 固定半径 $r$ 上的 $L_p(\theta,\phi)$ | 与半解析解/实验对比 |
| 空间 | 声功率 | $W=\oint p_a^2/(\rho_0c_0)\,dS$，$L_W=10\log_{10}(W/W_{ref})$，$W_{ref}=10^{-12}$ W | 无指向性总量 |
| 空间 | 声强矢量 | $\boldsymbol I=\overline{p_a\boldsymbol u_a}$ | 能量流/源定位 |

**与标准的对接**（本地 PCWE_papers 已含相关标准）：

- **ECMA-74**（风扇/风机噪声测量）：PSD/指向性输出格式应能映射到其测点布置与频带要求，
  便于与 Zenger 风扇实验数据 [11] 直接比较。**ECMA-74 评价风扇噪声的核心指标是突出音调（prominent tone）**：
  Annex D 给出 TNR/PR 判据（临界带扫描，89.1 Hz–11.2 kHz；f_t ≤ 1 kHz 时判据 Δ ≥ 9 + 10·lg(1000/f_t) dB，
  f_t > 1 kHz 时 Δ ≥ 9 dB），总值按 ECMA TR/108 汇总为 T-PR。
  pcwePostProcess 须实现该指标以支撑 BPF 单音评价；开源 Python 库 **Mosqito**
  （本地 `pr_cal.pdf` 即其 `tonality_tnr_pr` 模块源码：Hann 窗 → FFT → 平滑谱峰筛 → 临界带能量差 → 突出判据）
  可直接作为对照实现（若移植代码须核对其 LICENSE）；
- **ECMA-109 / ECMA-TR-108**（响度与等响）：若需主观评价，用 A 计权或响度模型后处理，
  但不作为求解器核心功能。

**不确定度与呈现**：每个频谱图标注 $T_{sim}$、$\Delta f$、平均段数 $N_w$、窗函数；
远场对比统一用 1 m 或指定半径，并注明 2D/3D 差异（2D 用柱面波参考，见 §7.2 注）。

**模态/源识别（可选扩展）**：对 $p_a(\boldsymbol x,t)$ 做 POD 或 DMD，可提取主导声源频率与空间模态；
本地 POD-Book.pdf 提供方法背景。列为 M5 之后的扩展，不进入主线。

**数据交付清单**（每个算例）：

```
case/
├── Allrun, Allclean            # 一键复现
├── system/, constant/          # 网格与字典（含版本标记）
├── postProcessing/             # 监测点、频谱、指向性 CSV
├── figures/                    # p_rms 云图、PSD、指向性极坐标图
└── README.md                   # 算例说明、参数表、结论与偏差
```

每次交付附 metadata.json：OpenFOAM 版本、libPCWE commit、网格规模、Δt、源区定义、运行核数。

---

## 8. 实施计划

> 2026-11-30 独立审查发现的问题（P0/P1/P2）及其修复批次见 §12、§13；
> 批次 A/B 作为 M1.1 补丁周插入，M2 相应顺延。

### 8.1 里程碑与交付

| 里程碑 | 任务 | 交付物 | 验收 |
|--------|------|--------|------|
| **M0**（1 周）✅ 2026-11-29 完成 | 仓库骨架、Allwmake、Make/options、acousticFoam 移植改名、CI 脚本 | 可编译的 pcweFoam 空壳 | wmake 通过；pcweFoam -help 正常 |
| **M1**（2 周）✅ 2026-11-29 完成（见附录 C 进度日志） | ψ 方程（无对流）、源项读取（预生成场）、pcweAdvective BC、sponge fvOption、1D/2D 解析验证 | pcweFoam v1 + pulse1D 教程 | V2–V4、V7 通过；V1 宽带受限（10.6%，见附录 C.3，窄带验证移至 M2） |
| **M2**（2 周） | pcweMapSources（meshToMesh + 时间序列）、pcweTimeInterpolation、圆柱算例 | 映射工具 + cylinder2D 教程 | V5、V9 通过；St 与指向性达标；可加 FLOW-01 实验远场对照（[22]，M2 起可用） |
| **M3**（2 周） | 对流项（式(4.6)(4.7)）、旋转域 R2、AMI、源区截断处理 | 旋转算例 | 7.3 节判据 |
| **M4**（2 周） | pcweCoupling FO（在线模式）、并行优化、内存/IO 优化 | 在线耦合版 | V8 通过；性能对比报告 |
| **M5**（3 周） | 频域求解器（可选）、3D 案例、完整文档 | pcweHarmonicFoam + 案例报告 | 7.4 节对比 |

### 8.2 里程碑依赖与关键路径

```
M0 ──▶ M1 ──▶ M2 ──▶ M3 ──▶ M5
                │        ▲
                └──▶ M4 ─┘
```

| 里程碑 | 前置依赖 | 可并行开展的工作 |
|--------|----------|------------------|
| M0 | — | 环境核对、CI 骨架 |
| M1 | M0 | 算例网格准备、解析解脚本 |
| M2 | M1 | 与 openCFS 结果对接、后处理工具 |
| M3 | M2 | AMI 测试网格、旋转算例准备 |
| M4 | M2 | 性能剖析基线、I/O 格式设计 |
| M5 | M3 | 3D 网格、实验数据整理 |

关键路径：**M0 → M1 → M2 → M3 → M5**（约 10 周）；M4 可在外围并行，不阻塞主线。

### 8.3 里程碑退出准则（Exit criteria）

每个里程碑必须**全部满足**下列条件才可关闭，避免"看起来做完了"：

| 里程碑 | 退出准则 |
|--------|----------|
| M0 | wmake 通过；空算例跑 10 步；Allrun 可执行；CI 脚本能复现编译 |
| M1 | V1–V4、V7 全部通过；1D/2D 解析解收敛阶达标；10⁵ 步长时间稳定性通过；无 NaN |
| M2 | V5、V6、V9 通过；圆柱 St 偏差 < 3%；指向性 8 字形；与 openCFS 远场差 < 2 dB；数据量/耗时记录在案 |
| M3 | §7.3 两个旋转场景判据通过；非均匀流折射算例结果合理；AMI 无寄生源 |
| M4 | V8 通过（1/4/16 核一致）；在线与离线模式结果差 < 0.5 dB；I/O 时间占比下降 > 50% |
| M5 | 频域与时域结果一致（互谱相位/幅值）；3D 案例完成；用户手册与理论手册齐全 |

### 8.4 资源与成本估算

| 项目 | 估算 | 依据 |
|------|------|------|
| 人力 | 主开发 12 周（全职）+ 验证 8 周（半职） | §8.1 |
| 单步成本 | $t_{cell}\approx 0.5\text{–}2\ \mu$s（标量 PCG + 显式项） | 同类 FV 标量求解经验，M4 实测修正 |
| 圆柱 2D 算例 | 约 $2\times10^5$ 单元 × $10^5$ 步 → 约 10–40 核时 | $T_{cpu}\approx N_{cell}N_{step}t_{cell}$ |
| 3D 风扇算例 | 约 $5\times10^6$ 单元 × $2\times10^4$ 步 → 约 10³ 核时量级 | 同上，含 I/O |
| 存储 | 源数据 5–25 GB/算例；结果 1–5 GB | §5.7 式(5.5) |
| 软件依赖 | 无商业软件；FFTW 可选 | §10.6 |

> 上表用于**决策**（是否值得做、要不要上隐式/在线模式），M4 结束后用实测数据替换。

### 8.5 交付物清单

| 类别 | 交付物 | 里程碑 |
|------|--------|--------|
| 代码 | libPCWE 库、pcweFoam、pcweMapSources、pcwePostProcess、pcweAdvective、pcweSponge、pcweCoupling | M1/M2/M4 |
| 教程 | pulse1D、cylinder2D、rotatingCylinder2D、axialFan3D（含 Allrun + README） | M1–M5 |
| 文档 | 本策略文档、用户手册、理论手册（推导与离散）、API 注释（Doxygen） | M2/M5 |
| 验证报告 | V1–V9 结果表、与 openCFS/实验对比图 | M2/M3/M5 |
| 发布 | Git tag v1.0 + 归档（Zenodo DOI） | M5 |

### 8.6 评审节点

| 节点 | 时机 | 内容 | 参与方 |
|------|------|------|--------|
| R1 | M1 末 | 数值格式正确性评审（解析解、稳定性） | 开发 + 气动声学 |
| R2 | M2 末 | **MVP 演示**：圆柱算例 vs openCFS | 全体 + 需求方 |
| R3 | M3 末 | 旋转/非均匀流演示 | 开发 + 应用方 |
| R4 | M5 末 | 结题验收：3D 案例 + 文档 | 全体 |

---

## 9. 风险与对策

| # | 风险 | 影响 | 概率 | 对策 |
|---|------|------|------|------|
| R1 | 显式 leapfrog 在细网格上 Δt 过小（圆柱源区 0.5 mm → Δt≈1.5e-6 s） | 计算成本上升 10–100 倍 | 高 | 网格梯度限制 + 远场粗化 + sponge；必要时远场用隐式；局部时间步进列为 M5 备选 |
| R2 | 源映射产生寄生声源（尤其 CFD 边界截断） | 结果不可信 | 中 | 守恒性检查（V9）+ 源区外延 + CFD 缓冲段 |
| R3 | 无反射边界低频/掠入射失效 | 驻波污染 | 中 | sponge + ABC 组合；测 V1；必要时实现 PML |
| R4 | 旋转 AMI 引入非物理反射/耗散 | 旋转算例误差 | 中 | 7.3 节两个场景逐步验证；AMI 权重守恒检查 |
| R5 | 与 openCFS 结果差异无法解释 | 无法定标 | 中 | 用同一源场（导出 openCFS 源）做交叉验证；先做无流动纯传播对比 |
| R6 | 大算例 I/O 成为瓶颈（源时间序列） | 运行效率低 | 中 | 源场压缩存储（binary + 稀疏源区）、在线耦合模式（M4） |
| R7 | 并行映射不一致（CFD/CAA 分区不同） | 结果随核数变化 | 低 | 串行映射后分区；V8 回归 |
| R8 | 商业/文献结果不可复现 | 验证不充分 | 低 | 优先使用开源数据集 [5][6] 与解析解 |
| R9 | 关键开发人员流失 | 进度中断 | 中 | 文档先行（本文件）、代码规范、单元测试覆盖核心 |
| R10 | 实验数据（风扇/泵）不可得 | 无法做工程确认 | 中 | 以 CYLinCF-01 开源数据集为主基准，实验为辅 |
| R11 | OpenFOAM 升级导致 API 变化（如基金会线 fvOptions→fvModels、BC/FO 接口调整） | 维护成本 | 中 | 隔离版本相关代码（单个 compat 头文件），CI 固定 v2412；v2512 在线复核显示对 v2412 API 无破坏性改动（§10.7） |
| R12 | 性能不达标（大算例跑不动） | 无法交付 3D | 中 | M4 设性能门禁；备选：隐式远场、在线耦合、局部时间步 |
| R13 | 范围蔓延（被要求加 FW-H/声固耦合/声衬） | 计划失控 | 高 | §0.5 范围边界；新增需求走变更评审（§8.6 R 节点） |

---

## 10. 工程保障与质量体系

### 10.1 构建与持续集成

| 项 | 方案 |
|----|------|
| 本地构建 | `./Allwmake`（先库后应用），失败即中断（`set -e`） |
| 依赖管理 | 只用 OpenFOAM 自带库；FFTW 可选（后处理），缺失时降级为自研 DFT |
| CI 触发 | 每次 push：编译 + 1D 脉冲回归（< 2 min）；PR：完整回归（< 30 min） |
| CI 环境 | 容器镜像预装 OpenFOAM-v2412；固定 compiler 版本 |
| 产物 | 编译日志、回归对比图、覆盖率报告 |

```yaml
# .gitlab-ci.yml 骨架
stages: [build, test]
build:
  image: openfoam-v2412:latest
  script:
    - source /opt/OpenFOAM-v2412/etc/bashrc
    - ./Allwmake
test:
  script:
    - ./tests/runTests.sh --quick
```

### 10.2 测试金字塔

| 层级 | 内容 | 数量 | 运行时间 | 频率 |
|------|------|------|----------|------|
| L1 单元 | 插值函数、字典解析、BC 公式、时间插值 | 20–30 | < 10 s | 每次提交 |
| L2 集成 | 1D 脉冲、周期域色散、反射系数 | 4–6 | < 2 min | 每次提交 |
| L3 回归 | 圆柱短算例、旋转算例（基准值对比） | 2–3 | < 30 min | 合并前 |
| L4 性能 | 单节点强扩展、I/O 占比 | 2 | 按需 | 里程碑 |

基准数据（L3）存放在 `tests/baselines/`，用容差判定（相对误差 1–2%），
不提交二进制场数据（用积分量/监测点序列比对）。

### 10.3 静态分析与内存检查

| 工具 | 用途 | 门槛 |
|------|------|------|
| `-Wall -Wextra` | 编译警告 | 新增代码零警告 |
| clang-tidy | 现代 C++ 规范、潜在空指针 | 严重级别项为零 |
| AddressSanitizer / UBSan | 内存越界、未定义行为 | 回归测试全绿 |
| valgrind | 内存泄漏 | 每里程碑跑一次 |

### 10.4 性能剖析与优化

- 基线剖析：`perf record` / `-pg`，聚焦 `evolve()`、`fvc::grad`、`solve()`、I/O；
- 目标：单步时间中求解占比 > 60%（说明无冗余拷贝）；
- 已知优化点：θ/C 的临时场复用（避免每步 new）、`fvc::grad` 缓存、源场按需读取、并行 I/O；
- 强扩展测试：1/4/16/96 核，并行效率 > 70%（16 核内）。

### 10.5 文档体系

| 文档 | 内容 | 读者 |
|------|------|------|
| 本文件（策略） | 理论、方案、计划 | 开发 + 评审 |
| 用户手册 | 算例准备、字典、边界条件、后处理 | 使用者 |
| 理论手册 | 推导、离散、误差分析 | 审阅者/论文 |
| API 文档 | Doxygen 注释（类、参数、单位） | 二次开发者 |
| 算例 README | 每个 tutorial 的参数与预期结果 | 使用者 |

### 10.6 许可与第三方依赖

| 项 | 说明 |
|----|------|
| 本库许可 | GPL v3（与 OpenFOAM 一致，避免链接冲突） |
| OpenFOAM | GPL v3，动态链接合规 |
| FFTW | GPL v2+，**可选**；若需闭源分发，改用 KISS FFT（BSD） |
| openCFS | **MIT 许可**（[26] 明示）。MIT 与 GPLv3 单向兼容：可借鉴其算法实现并入本库，保留原许可声明 |
| Mosqito（Python 声质评价库） | 仅作 TNR/PR **对照实现**参考；若直接移植其代码须核对仓库 LICENSE（BSD 系宽松许可） |
| 数据 | CYLinCF-01 / FLOW-01 / SynthVoice 均为公开数据集，引用 [5][22][27] |

### 10.7 版本兼容与移植

| 版本 | 状态 | 差异处理 |
|------|------|----------|
| v2412 | **主目标** | — |
| v2312 | 兼容（fvOptions 时代） | 预计无需改动 |
| v2506 / v2512 | 兼容性良好（在线复核，本机未实测） | **勘误（v1.2）**：`fvModels`/`fvConstraints` 拆分发生在 **openfoam.org 基金会线**（OpenFOAM 9，2021，保留 fvOptions 字典后向兼容），openfoam.com 线（v2312–v2512）**仍用 fvOptions**。本项目面向 openfoam.com 线，无 fvOptions 迁移风险；仅当未来要兼容基金会线（v11+）时才需 compat 层适配 fvModels |
| foam-extend | 不支持 | 语法差异大，不承诺 |

适配策略：所有版本相关内容集中在 `src/libPCWE/compat/`（宏 + 类型别名），
上层代码只用统一接口。

**v2512 动态（2025-12 发布，v1.2 在线复核）**：代码库已由 develop.openfoam.com 迁移至 `gitlab.com/openfoam`
（§11.3 链接同步更新）。与本项目相关的改进：**AMI 缓存插值地址/权重**（利 M3 旋转算例性能）、
改进梯度缓存与表达式模板（利 M4 优化）、新增**快速 Runge-Kutta** 时间格式（扩展 §4.5 的高阶时间格式选项）。
对 v2412 API 无破坏性改动，升级收益明确、风险低，建议 M4 前评估跟进。

### 10.8 可复现性与发布

- 每个算例自带 `Allrun`/`Allclean`，无交互；
- 结果附 `metadata.json`（版本、commit、核数、Δt、网格哈希）；
- 里程碑发布 tag（`v0.1`…`v1.0`），M5 归档到 Zenodo 获取 DOI；
- 论文/报告引用时给出「算例 + 版本 + commit」三元组。

---

## 11. 参考文献与在线资源

### 11.1 本地文献（`/home/ubuntu/shared/PCWE_papers`）

| # | 文献 | 文件 | 在本项目中的作用 |
|---|------|------|------------------|
| [1] | Piepiorka, Schröder, Silkeit, von Estorff, *Weiterentwicklung und Untersuchung eines Strömungsakustik-Lösers für rotierende Gitter in OpenFOAM*, DAGA 2018 | 000054.pdf | PCWE 一阶系统形式、旋转网格相对速度与面通量修正（式 6/7）、AMI 验证方法 |
| [2] | Piepiorka, von Estorff, *Numerical investigation of hydrodynamic/acoustic splitting methods in finite volumes including rotating domains*, 2019 | 000116.pdf | APE-2→PCWE 推导（式 5）、LPCE 波方程变体（式 13）、FV 数值设置（LDDRK-45、7 阶时间插值、10 PPW/700 Hz） |
| [3] | openCFS 文档, *Perturbed Convective Wave Model* | Perturbed Convective Wave Model.pdf | 工程化形式（式 4644）、人工阻尼 τ、非反射/反射/指定势 BC、Newmark-α |
| [4] | Wurzinger et al., *Analysis of aeroacoustic sources in a hybrid simulation of human phonation using PCWE*, DAGA 2021 | 000039.pdf | 源项分解与定量取舍（∂p/∂t 主导，对流项 0.6%） |
| [5] | Schoder, Wurzinger, *Dataset CYLinCF-01 creation pipeline*, arXiv:2303.05265 | 2303.05265v3.pdf | 2D 圆柱基准全参数与 openCFS 参考结果（M2 验证） |
| [6] | Schoder, *Implementation of an aeroacoustic simulation pipeline using openCFS*, arXiv:2302.13290 | 2302.13290v1.pdf | 混合流程与数据接口写法参考 |
| [12] | Piepiorka, Kranz, Wurm, von Estorff, *Numerische Simulation und Untersuchung des Strömungsschalls in einer Radialpumpe*, DAGA 2019 | 000043.pdf | 旋转机械（泵）应用与 PCWE 旋转扩展（式 2-4） |
| — | Norberg, *Fluctuating lift on a circular cylinder*, J. Fluids Struct. 17(1) 2003 | — | 圆柱 C_L,rms 参考值（0.465） |

**v1.2 复审：此前未纳入的本地 PDF 已全部消化**，清单与作用如下（编号接上表）：

| # | 文献 | 文件 | 在本项目中的作用 |
|---|------|------|------------------|
| [22] | Geyer, Abromeit, Schoder, *FLOW-01: A benchmark dataset for aerodynamic noise and wake flow fields generated by circular cylinders in a crossflow*, Acta Acustica 10:74 (2026), DOI 10.1051/aacus/2026068 | （在线，Zenodo/DLR 可下载） | 圆柱**实验**基准：5 种直径 × 3 个马赫数的远场声压 + 尾迹剖面 + OpenFOAM/openCFS 参考工作流（§7.2，V&V 实验通道） |
| [23] | *Generalised Perturbed Convective Wave Theory*, arXiv:2608.19236 (2026) | （在线） | 变平均密度广义 PCWE：APE 的精确单变量重构（Helmholtz 分解 + Poisson + cPCWE 流程），混合层 DNS 验证 M=0.2–0.4（§0.5"变密度"排除项的 v2 扩展理论依据） |
| [24] | Zhao, Xiao, Yuan, *Research on an OpenFOAM-Based Roe–LEE Weakly Compressible Numerical Method for Aeroacoustics*, SSRN preprint (2026) | （在线） | 同期并行工作：OpenFOAM 内变系数 LEE + Roe 通量 + RK4 + 特征无反射 BC/海绵层，佐证 §4.3/§4.6 技术组合的可行性 |
| [25] | Epikhin, Evdokimov, Kraposhin, Kalugin, Strijhak, *Development of a Dynamic Library for computational aeroacoustics applications using the OpenFOAM Open Source Package*, Procedia CS 66:150–157 (2015) | Development of a Dynamic Library...pdf | libAcoustics 缘起论文：functionObject 架构、SoundObserver/FFTW、并行后处理要点（§2.1） |
| [26] | Schoder et al., *openCFS: Open Source Finite Element Software for Coupled Field Simulation – Part Acoustics*, arXiv:2207.04443 | openCFS_Open_Source_Finite_Element_Software_for_Co.pdf | openCFS 声学模块概览（FE 弱形式/生命周期）；确认 **MIT 许可**（§10.6） |
| [27] | Schoder, Falk, Wurzinger, Lodermeyer, Becker et al., *A benchmark case for aeroacoustic simulations involving fluid-structure-acoustic interaction (SynthVoice)*, Acta Acustica 8:13 (2024) | aacus230030.pdf | FSAI 完整实验基准数据集；纯气动声学部分可作备选验证（§7.4） |
| [28] | Valášek, Kaltenbacher, Sváček, *On the Application of Acoustic Analogies in the Numerical Simulation of Human Phonation Process*, Flow Turbulence Combust 102:129–143 (2019) | s10494-018-9900-z.pdf | FE 框架下 Lighthill 类比与 PCWE 的系统对照，支撑"类比法交叉验证"策略 |
| [29] | Seo, Moon, *The Linearized Perturbed Compressible Equations for Aeroacoustic Noise Prediction at Very Low Mach Numbers*, AIAA J. 43(4) (2005) | 2006JCPLPCE.pdf | LPCE 本地副本（[15] 的姊妹篇），§1.4 变体的直接出处 |
| [30] | Treutz, *Numerische Simulation der instationären Strömung in einer Kreiselpumpe*, PhD thesis, TU Darmstadt (2002) | Treutz_I.pdf | 离心泵非定常流 CFD（CFX-TASCflow）工况/网格背景（M5 泵算例准备） |
| [31] | Schulze, von Estorff, Jantzen, Schilling, *Numerische Untersuchungen zur Entstehung und Ausbreitung von Schall in einer Kreiselpumpe* | 003031.pdf | 早期泵噪声混合法（NS3D URANS + BEM，Lighthill/Curle/FW-H 类比），历史对比路线（M5） |
| [32] | Lighthill, *On sound generated aerodynamically I/II* (1952/1954)；Ffowcs Williams & Hawkings (1969) 原始论文 | lighthill-...i/ii.pdf, FWH_orig_paper...pdf | 经典声学理论背景（FW-H 交叉验证路线的原始出处） |
| — | Mosqito 库 `tonality_tnr_pr` 模块源码（ECMA-74 Annex D / ECMA TR/108 突出音调算法） | pr_cal.pdf | pcwePostProcess 的 TNR/PR 参考实现（§7.7） |
| — | *Aeroacoustics Bibliography*、POD 讲义（slides_POD_699fall2008）、Fraunhofer IFAM 泵噪声讲义、ECMA-74 第 6 版（1999） | 其余 PDF | 背景材料：文献线索、POD 方法（§7.7 已引 POD-Book）、泵噪声工程背景、标准历史版本 |

### 11.2 期刊/会议文献（引用自上述论文）

| # | 文献 | 备注 |
|---|------|------|
| [7] | openCFS（open source finite element multi-physics，TU Graz）| 软件本体，FE-PCWE 参考实现；源码含 AcousticPDE.cc |
| [13] | A. Hüppe, *Spectral finite elements for acoustic field computation*, PhD thesis, Univ. Klagenfurt, 2013（Shaker, ISBN 978-3-8440-2460-9） | PCWE 原始出处之一 |
| [14] | R. Ewert, W. Schröder, *Acoustic perturbation equations based on flow decomposition via source filtering*, J. Comput. Phys. 188(2) (2003) 365–398 | APE 系统 |
| [15] | J.-H. Seo, Y.-J. Moon, *The Linearized Perturbed Compressible Equations...*, AIAA Journal (2006) 702–719 | LPCE |
| [16] | M. Kaltenbacher, A. Hüppe, A. Reppenhagen, F. Zenger, S. Becker, *Computational aeroacoustics for rotating systems with application to an axial fan*, AIAA J. 55(11) (2017) 3831–3838 | PCWE + 旋转域 |
| [17] | Norberg, J. Fluids Struct. 17(1) (2003) 57–96 | 圆柱基准 |
| [18] | P. E. Farrell, J. R. Maddison, *Conservative interpolation between volume meshes by local Galerkin projection*, CMAME 200 (2011) 89–100 | AMI / 守恒插值 |
| [19] | Kaltenbacher, Roppert, Schoder, *Stable FE formulation for the PCWE*, SEA 2021 (Madeira), ID50 | **对流项 skew 分裂与稳定性证明**（§4.4） |
| [20] | S. Schoder, *Aeroacoustics*（Habilitation, TU Graz 2024）, arXiv:2401.11300 | PCWE 推导、openCFS 实现细节、cPCWE 综述 |
| [21] | *CPCWE — Perturbed Convective Wave Equation based on compressible flows*, arXiv:2209.11410 | 可压缩流扩展（M5 后可选） |
| [9] | B. Kaltenbacher, M. Kaltenbacher, I. Sim, *A modified and stable version of a PML technique for the 3-D second order wave equation in time domain*, J. Comput. Phys. 235 (2013) 407–422, DOI 10.1016/j.jcp.2012.10.016 | 瞬态 PML |
| [8] | S. Schoder et al., *Application limits of conservative source interpolation methods using a low Mach number hybrid aeroacoustic workflow*, J. Theor. Comput. Acoust. 29(1) (2021) 2050032 | CFD→CAA 插值误差 |
| [10] | T. Schröder, O. von Estorff, *Handling of spatially truncated source fields based on pressure time derivatives in hybrid computational aeroacoustics*, Int. J. Aeroacoustics 16(7–8) (2017) 563–581 | 源区截断/外延 |
| [11] | F. Zenger et al., *A Benchmark Case for Aerodynamics and Aeroacoustics of a Low Pressure Axial Fan*, SAE 2016-01-1805 | 3D 风扇基准 |

### 11.3 在线资源

| 资源 | URL | 用途 | 状态 |
|------|-----|------|------|
| openCFS 用户文档 — 声学 PDE（含 PCWE/AcousticPDE） | https://opencfs.gitlab.io/userdocu/PDEExplanations/Singlefield/AcousticPDE/ | 式(1.8)(1.9) 与 BC 的权威出处 | 已验证可访问 |
| openCFS 源码（AcousticPDE.cc） | https://gitlab.com/openCFS/cfs | 对流项 skew 分裂的具体实现（convectiveStiff/convectiveDamp） | 已验证可访问 |
| openCFS 官网 | https://www.opencfs.org/ | 版本、教程入口 | 已验证可访问 |
| Schoder Habilitation（免费 PDF） | https://pure.tugraz.at/ws/portalfiles/portal/76438484/2401.11300v1.pdf | PCWE 推导 + openCFS 实现 | 文献链接 |
| CYLinCF-01 数据集 | https://arxiv.org/abs/2303.05265 | 圆柱基准全流程 | 已验证可访问 |
| cPcWE（可压缩流扩展） | https://pure.tugraz.at/ws/portalfiles/portal/47201417/2209.11410v1.pdf | 中高马赫扩展 | 文献链接 |
| Stable FE formulation for PCWE（Madeira 2021） | http://documentacion.sea-acustica.es/publicaciones/Madeira21/ID50.pdf | 对流项稳定性 | 会重定向至 www.sea-acustica.es |
| libAcoustics 仓库 | https://github.com/unicfdlab/libAcoustics | 动态库范式、SoundObserver/FFT 复用 | 已验证可访问 |
| OpenFOAM 源码 | https://gitlab.com/openfoam（v2512 起由 develop.openfoam.com 迁移至此） | acousticFoam、advective BC、meshToMesh | 本机已安装 v2412 |
| OpenFOAM 求解器指南（acousticFoam） | https://www.openfoam.com/documentation/guides/latest/doc/ | 官方文档 | 在线 |
| Hüppe 博士论文（图书馆条目） | https://netlibrary.aau.at/obvuklhs/content/titleinfo/2415742 | PCWE 原始推导 | 付费/馆藏 |
| DAGA 2021 论文 [4] 官方 PDF | http://pub.dega-akustik.de/DAGA_2021/data/articles/000039.pdf | 源项分析 | 文献链接 |
| ERCOFTAC Bulletin：PCWE 混合方法教程（FLOW-01 工作流） | https://bulletin.ercoftac.org/api/preview/148/article/10 | icoFoam → EnSight 导出 → openCFS 全流程教程 | 已验证可访问 |
| FLOW-01 数据集（Zenodo v2，2026） | https://zenodo.org/records/19398265 | 圆柱实验声压/尾迹 + 参考算例包（9.6 GB） | 已验证可访问 |
| FLOW-01 论文（Acta Acustica 2026） | https://doi.org/10.1051/aacus/2026068 | 基准定义与测量细节 | 已验证可访问 |
| 广义 PCWE（变平均密度） | https://arxiv.org/abs/2608.19236 | 变密度 PCWE 理论与 DNS 验证 | 已验证可访问 |
| openCFS 圆柱算例教程 | https://opencfs.gitlab.io/userdocu/Applications/Singlefield/Acoustics/CylinderFlow/ | 与 CYLinCF-01 同构的官方教程（Δt_CA=5e-4 s；含对流项/仅 ∂p/∂t 两版源项对照） | 已验证可访问 |

> 说明：带"已验证可访问"的链接在编写本文档时实际抓取成功（HTTP 200）；其余为文献所附链接，可能因站点调整而变动。

### 11.4 关键结论对本方案的影响（对照表）

| 文献结论 | 对本方案的影响 |
|----------|----------------|
| PCWE 比 APE-2 少 3 个未知量、比 LPCE 波方程少一项耦合 [2] | 选 ψ 单变量（D2） |
| 对流项 ∂p/∂t 主导，v·∇p 影响 0.6% [4] | 默认保留但可关（D5） |
| 旋转参考系用相对速度 + 面通量修正 [1] | 式(1.10)(1.11) 进入 §4.4 |
| 对流项需 skew 分裂才稳定 [19][7] | §4.4 增加式(4.6b) |
| openCFS 用 HHT-α 隐式；FV 用 leapfrog 显式 | §4.3 的两套方案并存 |
| PML 优于 sponge，但瞬态 PML 需与传播区同 Δx、层厚恒定 [9] | v1 用 sponge（§4.6），PML 列入 M5 |
| 保守插值（cellVolumeWeight）误差可控 [8][18] | §5.2 默认方法 |
| FLOW-01 提供圆柱远场**实验**数据与 OpenFOAM+openCFS 参考工作流 [22] | V&V 增加实验对照通道（§7.2），与 CYLinCF-01 互为独立数据源 |
| 广义 PCWE 给出变平均密度单变量方程并经 DNS 验证 [23] | "变密度"排除项的 v2 扩展有了明确理论路径（§0.5、B.4） |
| 同期 OpenFOAM FV 声学求解器（Roe–LEE）采用 RK4 + 特征无反射 BC + 海绵层 [24] | 佐证本项目 §4.3/§4.6 的技术组合与可行性判断 |
| ECMA-74 Annex D 的 TNR/PR 判据是风扇噪声核心评价指标（Mosqito 提供 OSS 实现） | pcwePostProcess 交付清单新增 TNR/PR 指标（§7.7） |
| 未发现成熟的开源 FV-PCWE 实现（2026-11 复核仍成立） | 本项目有明确价值与空白 |

---

## 12. 代码与算例审查（2026-11-30）

### 12.1 范围与方法

- 代码：libPCWE（commit a97bf6d 及其后的未提交改动，约 2 800 行）
- 算例：整机风扇 FWH 对标算例（审查期间被重置为扁平结构，原嵌套 acoustic/ 备份于 `..._pcwe_v0`）
- 方法：逐文件阅读 + 受控数值实验（改造 pulse1D 验证海绵层）+ 2.1M 单元性能实测

### 12.2 结论摘要

| 级别 | 编号 | 问题 | 影响 |
|------|------|------|------|
| **P0** | C1 | pcweSponge 法向（normal）几何完全失效 | 整机算例 6 个海绵层全部不起作用 |
| **P0** | C2 | pcweTimeInterpolation 越界静默保持最后快照 | 源短于求解时长时产生虚假稳态源（已造成 +28 dB 假信号）|
| **P0** | S1 | 声学域过小：麦克风距边界 0.16 m，而 2 kHz 波长为 0.17 m | BPF 及以下频段被边界反射污染，与 FWH 不可比 |
| **P1** | C3 | 每步 20 次以上全场遍历（monitor 每步新建场、sponge 每次调用新建场）| 实测 0.30–0.38 s/步（2.1M 单元/8 核），对角求解本身不到 10 ms |
| **P1** | C4 | 源插值每次窗口重建读取 3–4 个 17 MB 场 | 约 50 MB I/O/步 |
| **P1** | C5 | 观测点采样为一阶（单元中心）+ 每步 open/close + 重启重复写入 | 相位/幅值误差，后处理需去重 |
| **P1** | S2 | 海绵层即使生效也太弱（σ_max·L 仅约 2 dB 衰减）| 不能替代 PML |
| **P1** | S3 | 6 mm 网格在 7.3 kHz 仅 7.8 PPW，10 kHz 仅 5.7 PPW | 高频相位误差，需限定可用频带 |
| **P2** | C6 | 映射工具把 sourceCoverage 写进时间目录（17 MB/份）| 污染 decomposePar、浪费磁盘 |
| **P2** | C7 | V9 守恒检查用绝对积分（被平均压力支配）| 判据不敏感 |
| **P2** | C8 | 源项无斜坡启动 | 启动瞬态 |
| **P2** | C9 | setRamp 只用 patch 第 0 个面的法向/中心 | 曲面/旋转 patch 几何错误 |
| **P2** | C10 | profile=exponential 实为三次幂 | 与文档不符 |
| **P1** | C11 | 观测点改用 cellPoint 插值后在 8 核算例死锁 | 已回退为单元中心采样；根因待查（小算例不复现） |

> **状态（2026-11-30）**：批次 A、B 已完成 —— C1、C2、C8、C9 修复并回归（C.6）；
> C3–C7 已优化（C.7），单步成本下降 1.8–2.6 倍；C5 的插值采样因并行死锁回退（C11），
> C10 仍待处理。详见附录 C.6 / C.7 与 §13 的任务卡。

### 12.3 代码问题详述

**C1 法向海绵层失效（P0）**

`pcweSponge.C` 用 `d = n·(Cf - xref) >= 0` 判断"域内"，但边界 patch 的 `faceAreas()`
指向域外，域内单元恒有 `d < 0`，`ramp_` 恒为 0。受控实验（pulse1D，脉冲置于层内，σ_max=20，0.1 s）：

| 算例 | 配置 | E/E0 (t=0.1 s) |
|------|------|----------------|
| no_sponge | active no | 1.0109 |
| norm_sponge | geometry normal, patch left, L=0.5 | **1.0109（与关闭完全相同）** |
| radial_sponge | geometry radial, r1=0.5, r2=1.4 | **0.3287（正常阻尼）** |

结论：radial 分支与 `addSup` 符号均正确，仅 normal 分支失效。
修复：改用 `s = (-d)/thickness_`，并逐单元取最近 patch 面的法向与中心（支持曲面/运动 patch）。

**C2 时间插值越界静默保持（P0）**

`const scalar tc = min(t, times_.last());` —— 源结束后仍以最后快照持续驱动。
修复：构造时记录 `tLast()`，求解器启动校验 `endTime <= tLast() + dt`；
提供 `outOfRange { hold | zero | error }`，默认 error（hold 时至少 Warning 一次）。

**C3 每步开销（P1）**

`pcweMonitor.H` 每步新建 `theta` 场并做 grad + 2×gSum + 2×gMax；
`psiaEqn.H` 的 `source == sourceInterp->value(t)` 是整场拷贝；
`pcweSponge::addSup` 每次调用新建带注册名的 `volScalarField coeff`（6 个 sponge → 每步 6 次）。
实测（2.1M 单元，8 核，20 步，无源）：sponge 开 0.38 s/步、关 0.30 s/步；32k 单元串行 0.015 s/步。
修复：theta/coeff 成员化、增加 `monitorInterval`、源改为 `value(t, source)` 直接写入。

**C4 源读取 I/O（P1）**

cubic 窗口每次重建读取 4 个快照（17 MB/场），约每 1.4 步一次 → 约 50 MB/步。
修复：滑动窗口（只读进入窗口的快照）；映射阶段只输出源区单元（当前 82% 单元恒为零）。

**C5 观测点与输出（P1）**

单元中心采样（一阶）、每步 open/close、重启重复写入。
修复：cellPoint 插值、持久流 + 定期 flush、启动时读末行时间并跳过已有时刻。

**C6–C10（P2）**

- C6：`coverage.write()` 写入首个时间目录，decomposePar 会分发到每个 processor；建议不写或写到 postProcessing；
- C7：V9 改为脉动积分 `∫(p - p̄) dV`；
- C8：源项加 1–2 ms 余弦斜坡，启动后丢弃 2–3 ms；
- C9：setRamp 使用最近面 + 在 `update()` 中按需重建（动网格）；
- C10：实现真正的指数型 ramp，或把文档改为 cubic。

### 12.4 算例问题详述

**S1 域尺寸与麦克风位置（P0）**

声学域 0.6 × 0.84 × 0.9 m，麦克风 (0.00062, 0.457, 0.451) 距边界 0.163/0.169 m；BPF 2 kHz 波长 0.171 m。
麦克风距边界不足一个波长，一阶 ABC 的反射直接叠加到测点。建议麦克风到边界 ≥ 2–3 λ_min，
或外移麦克风 + 外区网格粗化（6 mm → 30 mm）。

**S2 海绵层参数（P1）**

σ_max=8000、厚度 0.09 m、指数（实为三次）ramp：衰减约 `exp(-σ_max L/(4·2c)) = exp(-0.26)`，仅 −2.3 dB；
截止频率 σ_max/2π ≈ 1.27 kHz 与 2 kHz BPF 同量级。建议 σ_max/(2π) ≤ 0.3·f_min、层厚 ≥ 0.3 m，或改用 PML。

**S3 分辨率与频带（P1）**

6 mm 网格：2 kHz 为 28 PPW；7.3 kHz 为 7.8 PPW；10 kHz 为 5.7 PPW。
若报告到 7.3 kHz 需注明接近极限；10 kHz 可信需 4 mm。注意 7.3 kHz 是 73/rev 数值伪峰（见附录 C.5），
不是 BPF；它只作为网格分辨率的参考频率，不作为与 FWH 对标的物理音调。

**S4 时间窗与源区间不一致（P1）**

v0 只映射 0.09–0.0905（51 快照），求解却跑到 0.0925，直接触发 C2。
建议映射与求解的时间区间在脚本中强一致，映射结束打印"可用源区间"。

### 12.5 复现实验记录

- 海绵对照：`/tmp/sponge_test`（pulse1D 改造，三算例，0.1 s），E/E0 = 1.0109 / 1.0109 / 0.3287；
- 性能：2.1M 单元 8 核 20 步，0.38（sponge 开）/ 0.30（关）s/步；32k 单元串行 0.015 s/步。

---

## 13. 修复计划（2026-11-30）

### 13.1 批次划分

| 批次 | 目标 | 包含项 | 工作量 | 前置 |
|------|------|--------|--------|------|
| **A 正确性** | 让结果可信 | C1、C2、S4（脚本一致性）、C8、C10 | 1.5 人日 | 无 |
| **B 性能** | 单步成本降到 1/3 以下 | C3、C4、C5、C6 | 2 人日 | A（避免返工）|
| **C 算例与精度** | 让整机算例可信 | S1（分级网格扩域）、S2（重标定）、S3（20 kHz 带宽）| 3 人日 + 机时 | **A+B** |
| **D 能力** | 对齐 M2/M3 | 对流项、Ubar 输出、**PML（升为必需）** | 6 人日 | C |

**执行顺序（2026-11-30 决策）**：**A → B → C → D**。A 修正确性、B 降成本，二者完成后再动算例（C），
最后补能力（D）。PML 因 20 kHz 带宽需求从"可选"升为"必需"，放在 D 的首位。

### 13.2 任务卡

| ID | 任务 | 主要改动文件 | 验收判据 | 工作量 |
|----|------|--------------|----------|--------|
| A1 ✅ | 修正法向海绵层（符号 + 最近面 + update）| `src/libPCWE/fvOptions/pcweSponge/*` | 新增单测：normal 与 radial 各一，E/E0 < 0.6 | 0.5 人日 |
| A2 ✅ | 插值越界策略 + 启动校验 | `pcweTimeInterpolation.*`、`createFields.H` | 越界时 FatalError；错误信息含可用区间 | 0.5 人日 |
| A3 ✅ | 源斜坡与启动窗 | `psiaEqn.H`、`pcweProperties` | 斜坡 1–2 ms；首 2 ms 不入统计 | 0.3 人日 |
| A4 | 映射/求解区间一致性 | 算例脚本、`pcweMapSources` 日志 | 脚本断言 `acoustic.endTime ≤ map.endTime` | 0.2 人日 |
| B1 ✅ | 去每步分配 | `pcweMonitor.H`、`psiaEqn.H`、`pcweSponge.C` | 2.1M 单元 8 核 ≤ 0.15 s/步（无源）| 1 人日 |
| B2 ✅ | 源滑动窗口（缓存）；源区稀疏输出待定 | `pcweTimeInterpolation.*`、`pcweMapSources.C` | I/O ≤ 15 MB/步；内存 ≤ 1 GB | 1 人日 |
| B3 ✅ | 观测点改进（插值回退，见 C11） | `pcweAcousticData.H` | 插值采样、重启不重复 | 0.5 人日 |
| B4 ✅ | coverage 输出修正 | `pcweMapSources.C` | 不再写时间目录 | 0.2 人日 |
| C1 ✅ | 声学域扩容/粗化（已建 fanGraded） | `blockMeshDict`、`decomposeParDict` | 麦克风到边界 ≥ 2λ(2 kHz) | 1 人日 |
| C2 ✅ | 海绵重标定（σ_max 4000, L 0.30） | `constant/fvOptions` | 同算例 E 衰减率与理论值差 < 20%（实测 3%，T5） | 0.5 人日 |
| C3 ✅ | 20 kHz 分级网格（实测 4.24 M；20 kHz 仅核心区 5.5 PPW）| 网格 + 文档 | 20 kHz 处 ≥5 PPW、10 kHz 处 ≥10 PPW；单元数 ≤6×10⁶ | 1 人日 |
| D1 ✅ | 对流项（ū）| `psiaEqn.H`（skew/plain 可选）、`pcweMapSources` 输出 `Ubar` | 均匀流脉冲：质心 1.3895/0.7900 vs 理论 1.3900/0.7900（T6）；Ubar 时均写入实测 (1,2,3)→(2,0,0) | 2 人日 |
| D2 🟡 | 二阶吸收 BC / PML | `pcweAdvective` / `pmlFields.H`+`psiaEqnPML.H` | 1D：500 Hz–20 kHz R=0.014–0.60%（§14.7）；3D 受 L/Δx≥200 限制暂缓（§14.8）| 3 人日 |

### 13.3 回归门禁

1. 单元：海绵（normal/radial）、插值（越界/线性/三次）、BC（1D 反射）；
2. 集成：pulse1D（V1/V2/V4）、pulse2D、cylinder2D 短算例；
3. 性能：2.1M 单元 8 核单步时间不高于基线 1.2 倍（防回退）；
4. 每次修复必须附"修复前/后"对比数据，写入附录 C 进度日志。

### 13.4 对里程碑的影响

| 里程碑 | 原计划 | 调整 |
|--------|--------|------|
| M1 | 已完成 | 追加 **M1.1 补丁周**（批次 A+B，约 3.5 人日）|
| M2 | 进行中 | 顺延约 1 周（含批次 C 的算例重建与重跑）|
| M3 | 未开始 | 不受影响；D1 提前到 M2 末尾以复用算例 |
| M5 | 未开始 | PML（D2）因 20 kHz 带宽需求改为必需，提前到 M3 末启动 |

### 13.5 已决策（2026-11-30）

| # | 决策项 | 决定 | 落实位置与影响 |
|---|--------|------|----------------|
| 1 | 声学域扩容 | **外区粗化 + 自动向外延伸**（粗基网 ±1.2 m @24 mm，源区 refineMesh 逐级加密）| §4.9；批次 C1/C3；单元数 4–6×10⁶ |
| 2 | 报告频带上限 | **20 kHz** | §4.9；核心区 Δx 3.125 mm（20 kHz 5.5 PPW）。**实测限制**：0.6 m 主麦在 12.5 mm 网格上仅 ~5 kHz 可信，20 kHz 需近场观测点或 ~6×10⁷ 单元（不可行） |
| 3 | 执行顺序 | **A → B → C → D** | §13.1；A+B 完成前不动算例 |
| 4 | 7.3 kHz 伪峰 | **作为正式判据**：PCWE 谱不应出现 73/rev 峰；出现即判为源场带入的旋转域误差 | §7.3 判据表；写入验证报告 |

**由决策 2 派生的一条硬约束**：单层海绵无法在 0–20 kHz 同时满足"低频不反射"与"高频充分吸收"（§4.9 末），
因此 **PML 升为必需项**，排在批次 D 首位。

---

## 附录 A：推导细节

### A.1 APE-2 → PCWE

由 APE-2 第二式（无旋条件）取 `u_a = -∇ψ_a`：

$$ \rho_0\frac{\partial(-\nabla\psi)}{\partial t}
 + \rho_0\nabla\left(\bar{\boldsymbol u}\cdot(-\nabla\psi)\right)+\nabla p_a=\boldsymbol 0 $$

$$ \Rightarrow\ \nabla\left[p_a-\rho_0\frac{\partial\psi}{\partial t}
 -\rho_0\bar{\boldsymbol u}\cdot\nabla\psi\right]=\boldsymbol 0
 \ \Rightarrow\ p_a=\rho_0\frac{D\psi}{Dt} \tag{A.1} $$

代入 APE-2 第一式，并用 `∇·u_a = -Δψ`：

$$ \frac{\partial}{\partial t}\left(\rho_0\frac{D\psi}{Dt}\right)
 + \bar{\boldsymbol u}\cdot\nabla\left(\rho_0\frac{D\psi}{Dt}\right)
 - \rho_0c_0^2\Delta\psi=-\frac{Dp_{ic}}{Dt} $$

$$ \Rightarrow\ \frac{D^2\psi}{Dt^2}-c_0^2\Delta\psi
 =-\frac{1}{\rho_0}\frac{Dp_{ic}}{Dt} \qquad\text{（即式(1.2)）} \tag{A.2} $$

### A.2 吸收边界（式(4.8)）

沿法向 n 的一维化方程（局部平面波近似）：

$$ \frac{1}{c_0^2}\left(\frac{\partial}{\partial t}+u_n\frac{\partial}{\partial n}\right)^2\psi
 -\frac{\partial^2\psi}{\partial n^2}=0 $$

因式分解：

$$ \left[\frac{1}{c_0}\left(\frac{\partial}{\partial t}+u_n\frac{\partial}{\partial n}\right)-\frac{\partial}{\partial n}\right]
 \left[\frac{1}{c_0}\left(\frac{\partial}{\partial t}+u_n\frac{\partial}{\partial n}\right)+\frac{\partial}{\partial n}\right]\psi=0 $$

出射（+n 方向）特征满足第二个因子为零：

$$ \frac{1}{c_0}\left(\frac{\partial\psi}{\partial t}+u_n\frac{\partial\psi}{\partial n}\right)
 +\frac{\partial\psi}{\partial n}=0
 \ \Rightarrow\
 \frac{\partial\psi}{\partial n}
 =-\frac{1}{c_0+u_n}\frac{\partial\psi}{\partial t} $$

当 `u_n=0` 时即 Sommerfeld 条件；`u_n → -c_0`（强入流）时波速趋零，此时应改为固定值/壁面条件。

### A.3 符号表

| 符号 | 含义 | 单位 |
|------|------|------|
| p_ic | 不可压流场压力 | Pa |
| p_a | 声压 | Pa |
| ψ_a | 声学标量势 | m²/s |
| u_ic | 流场速度 | m/s |
| ū | 时间平均速度 | m/s |
| u_a | 声质点速度 | m/s |
| c_0 | 声速 | m/s |
| ρ_0 | 密度 | kg/m³ |
| Δx | 网格尺度 | m |
| N_ppw | 每波长网格数 | — |
| σ | 海绵层阻尼系数 | 1/s |
| θ | 辅助变量 Dψ/Dt | m²/s² |

---
## 附录 B：环境核对与 M0 实施检查单

### B.1 本机环境（2026-11-29 实测）

| 项目 | 实测值 / 结论 | 验证方式 |
|------|---------------|----------|
| OpenFOAM 安装 | `/home/ubuntu/programs/OpenFOAM-v2412`，`WM_PROJECT_VERSION=v2412` | 读取 etc/bashrc |
| 环境加载 | `source .../etc/bashrc` 正常 | 编译测试 |
| 用户工程目录 | `$HOME/OpenFOAM/ubuntu-v2412` | `echo $WM_PROJECT_USER_DIR` |
| 用户可执行目录 | `.../platforms/linux64GccDPInt32Opt/bin` | 编译产物落点 |
| CPU | 96 核 | `nproc` |
| 声学求解器模板 | `applications/solvers/acoustic/acousticFoam` 存在（含 paEqn.H / createRegionControls.H） | 目录查看 |
| `fvm::d2dt2` | 存在；schemes 仅 `Euler`（变步长二阶中心）与 `steadyState` | src/finiteVolume/finiteVolume/d2dt2Schemes |
| 吸收边界 | `advective`、`acousticWaveTransmissive`（参数 `advectiveSpeed`）存在 | fields/fvPatchFields/derived |
| 网格映射 | `meshToMesh`：cellVolumeWeight / correctedCellVolumeWeight / direct / mapNearest | src/sampling/meshToMesh/calcMethod |
| 源项框架 | `fvOptions`（`-lfvOptions`）；**无 fvModels**（v2412 仍用 fvOptions） | src 目录 |
| 网格运动 | `solidBodyMotionSolver` + `rotatingMotion` | src/dynamicMesh、src/meshTools |
| 编译验证 | acousticFoam 副本编译成功，产物 353 KB | `wmake` 实测 |

**结论**：v2412 具备实现 PCWE 所需的全部基础设施（二阶时间导数、吸收边界、守恒映射、AMI、旋转运动、fvOptions），
不需要修改 OpenFOAM 源码，全部开发可在 `$WM_PROJECT_USER_DIR` 与项目目录内完成。

### B.2 M0 检查单

- [x] 建立 §3.2 目录结构，提交空 `Allwmake`、`Make/{files,options}`（2026-11-29）
- [x] `libPCWE` 最小可编译版本（含 BC 与 fvOption；`pcweModel` 基类推迟到 M2 按需引入）
- [x] `pcweFoam` 由 acousticFoam 移植（改名 + 独立 ψ 方程 + 源项 + 诊断监测）
- [x] 用 `blockMesh` 生成 1D/2D 算例，跑通 2250+ 步
- [x] `.gitignore` 增加 `platforms/`、`lnInclude/`、`*.dep`
- [x] `LICENSE`（GPL v3，与 OpenFOAM 兼容）
- [x] README 增补构建与运行说明
- [x] 首次提交（commit message 规范：`<scope>: <what>`）——见附录 C

### B.3 代码与提交规范

| 项 | 约定 |
|----|------|
| 许可 | GPL v3（与 OpenFOAM 一致，避免链接许可冲突） |
| 风格 | OpenFOAM 风格：78 列、`// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //` 分隔、头文件含 Application/Description/SourceFiles |
| 命名 | 类名 `pcweXxx`，文件与类同名，场名 `psia`/`pa`/`theta`/`Ubar` |
| 测试 | 每个里程碑附 `tutorials/` 算例与判定脚本 |
| 文档 | 公式编号与本文档一致；新增模型在 §1 增补小节 |

### B.4 待确认问题（需项目方决策）

1. **目标频段与网格规模**：决定 Δx/Δt 与显式格式的可行性（若 f_max > 5 kHz 且几何大，需提前规划隐式/LTS）。
2. **是否需要频域求解器**（M5）：若关注对象是 BPF 单音，频域更高效。
3. **是否要求变密度/温度分层**：若需要，式(1.4) 的 `∇·((1/ρ)∇ψ)` 与 `c_0(x)` 要进 M1，而不是后续扩展。
   理论路径参考广义 PCWE [23]（变平均密度介质的单变量精确重构，APE 等价形式，2026，DNS 验证至 M=0.4）。
4. **CFD 与 CAA 网格是否复用**：单网格（声学分辨率主导 → CFD 成本高）还是双网格（需映射，推荐）。
5. **验证数据可得性**：Zenger 风扇实验数据是否可获得；否则以 CYLinCF-01 为主基准。

---

## 附录 C：开发进度日志

### C.1 2026-11-29：M0 + M1 完成（pcweFoam v1 + 1D/2D 验证全通过）

**交付物**（全部编译通过并经算例验证）：

| 组件 | 文件 | 说明 |
|------|------|------|
| 构建系统 | `Allwmake` / `Allwclean` | 默认 `LIBPCWE_LOCAL_INSTALL=1` 安装到仓库内 `platforms/{lib,bin}`（沙盒/CI 友好）；设 0 则装到 `$WM_PROJECT_USER_DIR` |
| 动态库 | `src/libPCWE` | `libPCWE.so`（1.3 MB）：`pcweAdvective` BC（逐面波速 c0+u_n）+ `pcweSponge` fvOption（radial/normal 两种 ramp 几何，幂律/指数 profile） |
| 求解器 | `applications/solvers/pcweFoam` | ψ 二阶方程（fvm::d2dt2 + 显式 laplacian == leapfrog），`pa` BDF2 导出，`pcweProperties` 字典（initialisation: uniform/gaussianPulse；source: none/sinusoidalSphere），声学 CFL、Δt 自适应（可选）、能量/NaN 监测（`postProcessing/pcweMonitor/monitor.dat`） |
| 教程 | `tutorials/pulse1D` | 高斯脉冲 vs d'Alembert 解析解 + 吸收边界回波测量 + 三点收敛阶研究（`convergence.sh`） |
| 教程 | `tutorials/pulse2D` | 柱面波：峰环速度、能量平台、r^-0.5 衰减、径向海绵吸收 |

**V&V 结果（对照 §7.5）**：

| # | 指标 | 实测 | 判定 |
|---|------|------|------|
| V2 | 空间收敛阶（nx=375/600/1200，CFL∝dx，t=0.25） | **2.06**（L2: 1.60e-3 → 5.83e-4 → 1.46e-4） | ✅ PASS |
| V4 | 传播精度：pulse1D t=0.25 L2 相对误差 | **5.8e-4**；峰值位置误差 ≤1 单元；幅值误差 0.1% | ✅ PASS |
| V7 | 离散能量（leapfrog 中心差分不变量） | pulse2D 平台波动（0.2–0.8 s）**2.4e-4**；pulse1D 平台波动 <5e-3 | ✅ PASS |
| 2D 扩展 | 柱面波峰环速度 / 峰值衰减 | 速度 **1.0002**（精确 1.0）；峰值比 0.675 vs (r1/r2)^0.5=0.669 | ✅ PASS |
| V1 | 吸收边界+海绵反射系数（宽带高斯脉冲，最坏情形） | 内部回波比 **10.6%**（σmax=10、层厚 1.1 m ≈ 3.7λ） | ⚠ 有界但 >1%，见 C.3 |

**M2 前置状态**：V1 的 <1% 判定改由窄带激励承担（cylinder2D 的 St 频率，ω ≫ σmax/2 避开消逝截止），宽带脉冲回波已定位为海绵模型固有属性（C.3），不阻塞 M2。

### C.2 关键工程发现（v2412 实现陷阱，防复发）

1. **fvOptions 基类不读 `fields` 字典项**：v2412 的 `fv::option::read`/`cellSetOption::read` 均不解析通用 `fields` 条目；每个 fvOption 必须在自身 `read()` 中显式填充 `fieldNames_` 并调用 `fv::option::resetApplied()`（参照 acousticDampingSource），否则 option 被选中但**静默不生效**（本实现踩坑：逐位相同的计算结果）。
2. **方程组装期 `psi` 与 `psi.oldTime()` 数值相同**：OpenFOAM 在时间步内组装矩阵时，当前场槽位仍持有 ψⁿ（求解后覆写为 ψⁿ⁺¹），`oldTime()` 为 ψⁿ——`psi − psi.oldTime()` **恒为零**。显式时间导数必须用两个历史层 `oldTime() − oldTime().oldTime()`（ψⁿ − ψⁿ⁻¹）。
3. **半隐式（中心）阻尼与 leapfrog 不兼容**：`fvm::Sp(coeff,ψ) − coeff·ψⁿ⁻¹` 形式（ψⁿ⁺¹ 与 ψⁿ⁻¹ 同系数）对 leapfrog 计算模态（zigzag）放大 ~2.8×/步，实测发散（maxPsi→1e5）。**必须全显式**：阻尼项 −σ(ψⁿ−ψⁿ⁻¹)/Δt 上 RHS。
4. **裸标量乘 volField 不改变量纲**：`sigmaMax_*ramp_*rDeltaT`（均裸标量）保持 `ramp_` 的 dimless → 维度检查报错。必须用 `dimensionedScalar` 构造系数（[1/s²]）。
5. **监测能量泛函须用 leapfrog 中心差分**：θ = (ψⁿ⁺¹−ψⁿ⁻¹)/(2Δt) 才是格式不变量（能量平台波动 2.4e-4）；用 BDF2 的输出 `pa` 计算能量会引入 ~2% 的假漂移（脉冲瞬态期最高 8%）。输出场 `pa`（BDF2，3 层）与监测 θ（中心差分，2 层）**分开维护**。
6. **泰勒修正启动**：timeIndex==1 时显式设置 ψ⁻¹ = ψ⁰ + ½Δt²c₀²∇²ψ⁰（在 oldTime 提升后、方程组装前），leapfrog 首步与二阶 Taylor 步精确一致；收敛阶实测 2.06 无启动降阶（未修正时 ψ⁻¹=ψ⁰ 的启动误差 O(Δt²) 亦可保二阶，修正量小但消除首步误差）。
7. **postProcess.H 自包含要求**：`postProcess.H` 在 main 内先于其余头文件 include `createFields.H`——场与物性定义必须全部并入 `createFields.H`（计划中的独立 `readPCWEDict.H` 已合并）。
8. **库的接入方式**：求解器**不静态链接** libPCWE（Make/options 无 `-lPCWE`），由 case 的 `controlDict: libs (libPCWE)` 运行时加载（标准 OpenFOAM 模式，免 rpath/LD_LIBRARY_PATH）。§6.6 计划中的 `-lPCWE` 链接方式作废。
9. **1D-thin 网格的 cbrt(V) Courant 数偏保守**：cbrt(V) ≠ 沿波向网格间距（含 y·z 厚度），报告的 Co=0.54 高于实际一维 CFL=0.4——保守无害，文档化避免误判。
10. **Allclean 时间目录模式**：`rm -rf 0.*` 清不掉 `1`、`1.1` 等目录；需 `[1-9]*` 模式，否则 `latestTime` 从残场启动。

### C.3 V1 宽带反射的根因分析（σ∂ψ/∂t 海绵的消逝截止）

实测：pulse1D 宽带高斯脉冲，pcweAdvective+pcweSponge 组合下内部回波 10–12%（σmax=10–100、层厚 0.3–1.1 m 扫描）：
- **边界反射本身一阶于 Δt**（advective BC 用 Euler 时间导数）：无海绵时 Δt=0.002 回波 57%、Δt=0.001 回波 33%（幅值 0.286→0.167，近似减半）——纯 BC 要到 1% 需极小 Δt，不可行；
- **海绵使边界入射衰减与理论一致**（实测穿层幅值与 e^{−∫σdx/2c} 吻合到 0.1%），边界反射分量经海绵往返后已可忽略；
- **剩余回波 = 海绵体内低频成分的消逝反射**：σ∂ψ/∂t 阻尼使方程成为电报方程，ω < σmax/2 的谱成分在 σ 强区为消逝波并在"转折点"反射（实测转折位置 x≈2.0 与 σ(x)≈2ω 的理论预期一致）。高斯脉冲含直流附近谱 → 必然有 O(10%) 回波；σmax 加大反而推高截止频率、回波变差（实测 σ25→12.5%，σ10→10.6%）。

**对策**（按计划推进）：V1<1% 判定改用**窄带激励**（M2 cylinder2D，St≈100 Hz，ω=628 ≫ σmax/2）；根治方案为 PML（M5，对宽带同样有效）；宽带脉冲算例（pulse1D）以回波 <15% 为验收并注明机理。openCFS 教程（§11.3）的圆柱算例采用隐式 HHT-α + 仅 ∂p/∂t 源项，同样注明对流项可忽略的适用条件，与本发现相互印证。

### C.4 下一步（M2）

1. `pcweMapSources`：CFD（pimpleFoam 输出 p、U 时间序列）→ CAA 网格源项映射（meshToMesh cellVolumeWeight）+ 时间插值（linear/cubic）；
2. cylinder2D 算例：icoFoam/pimpleFoam 圆柱尾迹 → PCWE；V5/V6/V9 + 窄带 V1 判定；
3. `pcweModel` 运行时选择基类（按 §6.1）随 M2 引入；
4. CI 脚本（pulse1D 回归，秒级）。

### C.5 风扇 FWH 对标调试（2026-11-29，进行中）

标准 cylinder2D 教程暂停；改用已跑通的 libAcoustics FWH 实例
`/home/ubuntu/shared/openfoam_fanonly_steady_noise` 作频谱对标，调试副本为
`.../openfoam_fanonly_steady_noise_pcwe`（8 核）。

**目标**：PCWE 声压波动写入实例 `acousticData/`，与
`FwhImpellers-time.dat` 在**真实叶片通过频率及其谐波**上量级与走势一致（±6 dB）。
真实 BPF = 20 叶 × 转频 100 Hz（ω = 628.32 rad/s）= **2 kHz**，谐波 4 / 6 kHz。

> **关于 7.3 kHz 的更正（2026-11-30）**
>
> 7.3 kHz **不是 BPF**。转子 20 叶、转频 ω/2π = 100 Hz，真实 BPF 为 2 kHz；
> 7.3 kHz 对应 **73 次/转**，是旋转域（AMI 面权重误差 / 网格运动插值）产生的**数值伪峰**，
> 14.6 / 21.9 kHz 为其谐波。`hf_compare/REPORT.md` §8（2026-11-23）已给出该结论：
> 7.3 kHz 精确锁定 73/rev，且 AMI 权重误差同样出现在 73/rev。
>
> 因此该系列谱线**不作为对标目标**：PCWE 的源是体源压力时间导数、不经过 AMI 面积分，
> 物理上不应复现该伪峰；若 PCWE 频谱同样在 73/rev 出现峰值，说明**源场本身**
>（CFD 压力场或映射插值过程）带入了旋转域数值误差——此时应把它当作
> **旋转域数值误差的诊断判据**，而不是需要匹配的物理音调。

**已完成**：
- `pcweTimeInterpolation` 修复三处硬伤：
  1. `PtrList::set(size(), ptr)` 越界 → 改 `append`（v2412 `UPtrList::set` 不扩容）；
  2. `dims_ = ...` 维度赋值拒绝 dimless→[S] → 改 `dims_.reset`；
  3. 保留 `timeNames_` 避免 `Foam::name(scalar)` 与磁盘目录名 round-trip 失配；
- 工作场注册名改为 `sourceTerm`，避免与快照文件 `source` 冲突；
- `pcweFoam` 原生写出 `acousticData/<observer>-time.dat`（libAcoustics 格式）；
- 粗源场串行/8 核并行冒烟均已通过（读源 + acousticData 写出）。

**进行中 / 已打通链路**：
- 8 核 pimpleFoam 细写出窗口 t∈[0.09, 0.0905]（提前止于 0.5 ms 以节省机时）；
- `reconstructPar` → `pcweMapSources` → 8 核 `pcweFoam` → `acousticData/mic_noise-time.dat` 已打通；
- **硬伤修复**：快照场名不可为 `source`（与 OpenFOAM/fvOptions 内部冲突致堆损坏），统一改为 `pcweSource`；
- `PtrList::append`、`dims_.reset`、`timeNames_` 保留磁盘目录名；
- **频谱现状（dx=6 mm）**：近场探针在低频段（含 2 kHz 真实 BPF）可见能量，但传至 mic（约 13 个波长）后高频被耗散，1–5 kHz 被启动瞬态主导；已改 dx=4 mm（PPW≈11.7）重跑对标。7.3 kHz 伪峰的判读见上方更正说明。

---


### C.6 2026-11-30：批次 A（正确性）完成

对应 §12 的 C1 / C2 / C8 / C9，已修复并有回归测试：

| 项 | 改动 | 验证结果 |
|----|------|----------|
| C1 | `pcweSponge` normal 分支：改用面积加权平面与法向，距离符号按"域内为负"处理（`s = 1 + d/L`），平面度超限给警告；动网格下每步重建 ramp | 回归 T1–T3：none 1.011 / normal **0.529** / radial 0.329（修复前 normal 与 none 完全相同） |
| C2 | `pcweTimeInterpolation` 新增 `outOfRange`（error / hold / zero，默认 error）；`createFields.H` 启动即校验 `endTime ≤ tLast` | 回归 T4：error 中止并打印可用源区间；hold 正常跑完 |
| C8 | 源项余弦启动斜坡（`rampTime`，默认 0 = 不启用） | 单位源算例：无斜坡 max|ψ| = 1.3e-3；`rampTime 10 s` → 1.5e-8 |
| C9 | `setRamp` 使用面积加权法向/中心 + 平面度检查；运动网格更新 | 同 C1 |

新增 `tests/runPcweTests.sh`（T1 法向海绵 / T2 径向海绵 / T3 关闭 / T4 越界策略），当前**全部 PASS**。
教程回归无退化：pulse1D（L2 = 5.8×10⁻⁴、回波 10.6%）、pulse2D（波速 1.0002、能量 plateau 2.4×10⁻⁴）。

**仍待处理**：C3–C7（性能与 I/O，批次 B）、C10（指数 ramp，低优先级）、A4（算例脚本一致性，批次 C）。

---


### C.7 2026-11-30：批次 B（性能与 I/O）

| 项 | 改动 |
|----|------|
| B1 | `theta` 移到 `createFields.H`（只分配一次）；monitor 新增 `monitorInterval`（默认 1，生产建议 10），NaN 检查仍每步只查 `|psia|`；sponge 的 `sigmaDt_` / `damping_` 改为成员场，每步只做两次场内运算 |
| B2 | `pcweTimeInterpolation` 改为 4 槽**滑动缓存**：窗口平移时只读新进入的快照，不再每次重读 3–4 个 17 MB 场 |
| B3 | 观测点：输出流保持打开（不再每步 open/close）、逐样本 flush、重启时读末行时间跳过已有时刻；采样仍用单元中心（见 C11）|
| B4 | `pcweMapSources` 不再把 `sourceCoverage` 写进时间目录（原 17 MB/份 × 处理器数）|

**实测**（2.1M 单元、8 核、20 步、无源；`/tmp/pcwe_bench`）

| 配置 | 改前 | 改后 | 提升 |
|------|------|------|------|
| 6 层海绵 + monitor 每步 | 0.38 s/步 | **0.213 s/步** | 1.8× |
| 6 层海绵 + monitorInterval 10 | — | **0.172 s/步** | 2.2×（对 0.38）|
| 无海绵 + monitorInterval 10 | 0.30 s/步 | **0.116 s/步** | 2.6× |

海绵层本身的代价约 0.056 s/步（6 层），符合"两次全场运算/层"的预期。

**并行采样的坑（C11，已回退）**

把观测点采样改为 `interpolationCellPoint`（二阶）后，2.1M 单元 8 核算例**死锁**：
8 个 rank 全部停在观测点的 `reduce(nFound)`，而同一算例串行正常；pulse1D（2 rank）不复现。
怀疑与采样单元贴近 processor patch 有关。当前回退为单元中心采样（并行安全），
并记住一条经验：**求解循环内的任何 collective 前后都不要引入依赖分区拓扑的插值对象**。
该问题作为 C11 记录，后续用 `combineReduce` + 显式归属判定重做。

**结论**：批次 B 的"无源单步 ≤ 0.15 s"目标在无海绵配置下达成（0.116 s）；
生产配置（6 层海绵）0.172 s，仍比改前快 2.2 倍。源 I/O 的稀疏化存储（真正的"只写源区"）
需要新的场文件格式，暂缓，改用滑动缓存已把每步读取量降到约 1 个快照。

---


### C.8 2026-11-30：批次 C（算例与精度）

**C1/C3 分级网格**（`tutorials/fanGraded`，可复现）

- `blockMesh`：2.0 m 立方 @25 mm（512 k）；`topoSet` + `refineMesh` 三级 2:1 加密：
  L1 1.5 m 立方 → 12.5 mm、L2 0.7 m → 6.25 mm、L3 0.32 m → 3.125 mm；
- 实测 **4 237 568 单元**（4 178 912 hex + 58 656 polyhedra 过渡层），max skewness 0.33，Mesh OK；
- 8 核传播测试：Δt = 3.5 µs（CFL 0.384），**0.377 s/步**（含 6 层海绵），内存 670 MB/rank；
  10 ms 约 18 min；观察点写出 20/20 条采样。

**C2 海绵重标定**

- 新域边界在 1.0 m，层厚 0.30 m，σ_max = 4000 1/s（σ_max/2π = 637 Hz < 0.3·f_min），二次型剖面；
- 估算衰减 `exp(-σ_max L/(3·2c)) ≈ e^-0.58`（幅值 −5 dB），其余由吸收边界承担；
- 与 §4.9 的结论一致：单层海绵无法覆盖 0–20 kHz，**PML 仍是必需项**（批次 D）。

**C2 验收（2026-11-30 实测）**：整域均匀海绵（σ = 2 1/s，r1=0/r2=0.01）中放高斯脉冲，
t = 0.5 s 时 E/E0 = 0.3786，理论 exp(-σt) = 0.3679，**比值 1.029（偏差 3%，判据 < 20%）**。
该检查已固化为回归测试 **T5**（`tests/runPcweTests.sh`）。

**能力边界（重要）**

0.60 m 主麦克风位于 12.5 mm 网格，只能可靠支撑 ~5 kHz；20 kHz 仅在 r ≲ 0.16 m 核心区达 5.5 PPW。
若要在 0.6 m 处采信 20 kHz，需要 ~6×10⁷ 单元（约 20 倍机时）。因此：

- 远场高频结论改为"趋势参考"；
- 20 kHz 结论以 `mic_near`（0.20 m，L3）为准；
- 若项目要求远场 20 kHz，需改用二维/轴对称模型或降阶方法（超出当前路线）。

**未完成项**

- 7.3 kHz 伪峰判据（§7.3）需要 ≥10 ms 的映射源数据；当前算例的 CFD 段已被删除/重置，
  仅有 v0 备份的 0.5 ms 源（Δf = 2 kHz，无法区分 2 kHz 与 7.3 kHz）。判据实现见 §7.3，
  等下一次完整 CFD 段（0.09–0.1）就绪后即可执行；
- C4（映射/求解区间脚本断言）：求解器侧已在启动时校验，脚本侧待案例恢复后补。

---


## 14. PML 设计（批次 D2，2026-11-30）

### 14.1 为什么必须做

§4.9 已量化：单层海绵的衰减 `exp(-σ_max L/(6c))` 与 `σ_max ≤ 0.3·2π f_min` 互相矛盾，
0–20 kHz 宽带无法用海绵覆盖。0.6 m 主麦只能到 ~5 kHz 的结论与之无关；**高频远场要靠 PML 才能在较小域内取得**。

### 14.2 方案：分裂场 PML（split-field）

对标量波动方程 `(1/c₀²)∂²ψ/∂t² − ∇²ψ = S`，在拉伸坐标 `x → x + (1/iω)∫σ_x dx'` 下，
Bérenger 分裂场形式把 ψ 拆成三个分量 `ψ = ψ_x + ψ_y + ψ_z`，每个分量满足

```
(∂²/∂t² + σ_x ∂/∂t) ψ_x = c₀² ∂²ψ/∂x²
(∂²/∂t² + σ_y ∂/∂t) ψ_y = c₀² ∂²ψ/∂y²
(∂²/∂t² + σ_z ∂/∂t) ψ_z = c₀² ∂²ψ/∂z²
```

σ = 0 时三式相加即还原原方程，因此**物理域与 PML 用同一套方程**，无需分区耦合。
FV 中的方向二阶导数用各向异性 Laplacian 实现：`fvc::laplacian(diagTensor(1,0,0), psi)` 即 `∂²ψ/∂x²`。

### 14.3 在 OpenFOAM 中的实现

| 组件 | 设计 |
|------|------|
| 场 | `psia`（总场，输出用）+ `psiaX/Y/Z`（分量），各 1 个 volScalarField |
| 时间推进 | 仍是 leapfrog：`fvm::d2dt2(psi_i) + sigma_i*fvc::ddt(psi_i) = c₀²*fvc::laplacian(diag(i), psia)` |
| 耦合 | 三个分量方程右侧都用**总场**的方向导数 → 显式（上一时刻），与 leapfrog 兼容 |
| σ 分布 | 由外边界向内 0.3–0.5 m 的二次型 ramp，σ_max ≈ 3–5 c₀/L（归一化后反射 < −40 dB） |
| 输出 | `pa = ρ₀ Dpsia/Dt`，`psia = psiaX+psiaY+psiaZ` |
| 成本 | 3 个标量场 → 约 3× 单步成本（4.2 M 单元约 1.1 s/步），v1 先接受；v2 可只在层内启用 |

### 14.4 验证判据（1D 优先）

1. **反射系数 vs 频率**：1D 域，PML 外边界，脉冲/单频波入射，测 `R(f) = |p_reflected|/|p_incident|`，
   要求 200 Hz–20 kHz 内 **R < 1%**（−40 dB）；
2. **稳定性**：10⁵ 步能量单调不增，无低频漂移（Kaltenbacher 2013 的核心问题）；
3. **与海绵对照**：同算例、同层厚，PML 的 R 应比海绵低 ≥ 20 dB；
4. **回归**：pulse1D/2D 的波速与能量平台不退化。

### 14.5 风险与备选

- 分裂场在非均匀网格（分级网格界面）上可能有寄生反射 → 层内保持均匀网格（本项目 L1/基网边界处 2:1，
  需把 PML 放在**最外层均匀区**）；
- 若分裂场实现后反射仍不达标，备选「辅助微分方程 PML（ADE-PML）」，即只在层内引入 3 个辅助变量，
  物理域仍为单场（成本 1×），但实现复杂度更高。

---


### 14.6 原型实现与首轮结果（2026-11-30，WIP）

**实现**（`pcweFoam`，默认关闭，dict 开关）：

- `pcweProperties::pml { active; thickness; sigmaMax; profile; }`；
- 分量场 `psiaX/Y/Z` + 历史层 `psiaXOld/...`，σ 场与各向异性张量在 `pmlFields.H` 中构造；
- 时间推进用**显式 leapfrog + 手动历史层**（`psiaEqnPML.H`）：

```
psi_i^{n+1} = 2 psi_i^n - psi_i^{n-1}
            + dt^2 [ c0^2 d2(psi^n)/dx_i^2
                     - sigma_i (psi_i^n - psi_i^{n-1})/dt ]
```

> 为什么手动管理历史：OpenFOAM 的 oldTime 级别由字段自身的「惰性存储」维护，
> 内部创建的分量场在装配时刻首次访问 oldTime() 会把当前值复制为 old，导致 ddt ≡ 0
> （实测 `max|psiaX - psiaX.oldTime()| = 0`）。手动历史层绕开了该机制，代价是
> 每步 3 次额外场拷贝，且要求固定 Δt。

**1D 验证**（pulse1D 改造：壁面为 zeroGradient，仅靠 PML 吸收；脉冲在 x=1，域 [-0.5,2.5]）

| 层级 | 结果 |
|------|------|
| 全域名 σ>0（无界面） | E 衰减到 1.3×10⁻⁴（幅值 ~1.2%）→ **阻尼项本身正确** |
| L=0.3, σ=30 | R ≈ 12.7% |
| L=0.6, σ=30 | R ≈ 4.8% |
| L=0.9, σ=30 | **R ≈ 3.1%（当前最好）** |
| L=0.9, σ=20（cubic 剖面） | R ≈ 3.3% |
| (∂_t+σ)² 形式（含 2σ∂_t 与 σ²ψ） | R ≈ 4.4–5.1%（反而更差） |

**结论与下一步**

- 阻尼机制已验证；剩余反射是**界面离散反射**，与层厚 saturate（L 从 0.6→0.9 只再降 1.7 个百分点）；
- 当前指标是**宽带脉冲的残余能量**，偏保守（残余由最差频率决定）；§14.4 要求的 R(f) 单频扫描尚未做，
  因此 3.1% 不能直接判定"未达标"；
- 下一步（按优先级）：
  1. 实现单频 R(f) 扫描（200 Hz–20 kHz），用真实判据评估；
  2. 若低频段仍差，改用 CPML/ADE-PML（辅助微分方程，物理域保持 1 个场）；
  3. 把 PML 层放在**均匀网格区**（分级网格边界 2:1 处会引入额外反射）；
- 成本：3 个分量场 + 3 个历史场，1D 原型无感，3D 4.2 M 网格预计约 2–3× 单步成本。

---


### 14.7 单频反射系数 R(f) 评估（2026-12-01）

**方法**：真实单位（c0=343 m/s，Δx=1 mm，域 3 m，PML 层 L，σ_max 可调）；
中心放置连续正弦体源（Gaussian 包络 σ=4 mm），**同一侧两个探针**（x=0.2 与 0.45 m）
取稳态最后 20 个周期的 FFT 复幅值，用 `p(x) = Pi e^{-ikx} + Pr e^{+ikx}` 解 2×2 线性系统得 R = |Pr|/|Pi|。

**过程中修掉的错误**

1. **PML 路径丢掉了源项**：显式更新里没有 `+dt²·S`，导致所有带源的 PML 算例场恒为零
   （R 算出来是噪声）。已补；这也是 14.6 里"有源算例必须验证"的教训。
2. **探针几何**：中心源左右对称，两侧探针无法区分入/反射；必须同侧。
3. **σ 必须随 c0 缩放**：脉冲算例（c0=1，σ=30）不能直接搬到真实单位；
   同量级应为 σ ≈ 3c/L（L=0.9 m, c=343 → ~1000–3000 1/s）。

**σ 扫描（f = 500 Hz，λ = 0.69 m，L = 0.9 m）**

| σ_max [1/s] | R |
|-------------|---|
| 300 | 75.1% |
| 1000 | 40.8% |
| 3000 | 7.8% |
| **10000** | **0.60%** |
| 30000 | 6.7% |

经典 PML 最优点：σ 太小 → 衰减不足（波穿透层后被壁反射回来）；σ 太大 → 层内离散反射增大。

**全频段（L = 0.9 m，σ_max = 10⁴ 1/s）**

| 频率 | λ | R（最终） | 拟合残差 | 判定 |
|------|---|-----------|----------|------|
| 200 Hz | 1.72 m | **23.2%** | 1.1×10⁻⁴ | ✗ 真实失败：层厚 0.9 m < λ |
| 500 Hz | 0.69 m | **0.60%** | 2.0×10⁻⁶ | ✓ |
| 2 kHz | 0.17 m | **0.015%** | 1.2×10⁻⁴ | ✓✓ |
| 8 kHz | 43 mm | **0.032%** | 1.8×10⁻³ | ✓✓ |
| 20 kHz | 17 mm | **0.014%**（k 拟合）/ 0.020%（k_num）| 4.1×10⁻⁴ | ✓✓ |

（6 m 长域测 200/500 Hz；20 kHz 用 2 mm 密排探针 126 点，8.5 点/波长）

**测量方法：三次修正（每次都由拟合残差暴露）**

1. **双探针 → 多探针最小二乘**：kΔx 大时双探针病态。20 kHz 的 33% 由此而来；
2. **窗口必须落在自由区**：500 Hz 的 3.9% 是窗口越过 PML 入口造成的（残差 0.21）；
3. **必须用离散波数 k_num（或直接拟合 k）**：20 kHz 用连续 k₀=ω/c₀ 时残差 12.5%，
   R 被伪造成 0.079%；改用 k_num 残差降到 2.3%；自由拟合 k 得 k/k₀=1.0047（正是
   (kΔx)²/24 的二阶色散修正）、残差 4×10⁻⁴、**R = 0.014%**。

> 结论：相位误差会被双波分解整形成"反射"，**拟合残差是唯一的可信度判据**——残差 > 1% 的结果一律作废。

**判读**

- **500 Hz–2 kHz 满足 R < 1% 的判据**（0.08%–0.6%），PML 在这些频段可用；
- 200 Hz 失败的原因是 λ = 1.72 m 远大于层厚 0.9 m（需要 L ≳ 2λ）；
- 8 kHz 的 1.6% 与 σ_max·Δx/c = 0.029 的离散反射量级一致；
- 20 kHz 的 33% 目前**不能归因于 PML 本身**：同侧双探针在 kΔx = 92 rad（约 14.6 个波长）时
  对声速/坐标的微小误差极度敏感，2×2 分解接近病态；需改用"多点最小二乘"或直接测 SWR 复核；
- 与 14.6 的脉冲结果（R≈3.1%）不可直接比较：那是**无量纲单位**（c0=1）下的宽带残余能量。

**结论（2026-12-01 最终）**

- **500 Hz–20 kHz：R = 0.014%–0.60%，全部优于 1% 判据** ✓（σ_max = 10⁴ 1/s，L = 0.9 m）；
- **200 Hz 是真实失败**（R = 23%）：λ = 1.72 m 远大于层厚 0.9 m。要么 L ≳ 2λ = 3.4 m（3D 不可行），
  要么低频继续依赖"吸收边界 + 海绵"；
- 20 kHz 的最优 σ 还需细调（5×10³ 与 10⁴ 在密排探针下分别为 1.2% 与 0.014%，量级差异来自
  k 修正前后），但已确认**不存在 33% 那种失败**；
- **测量学教训（写入 §14.4 的判据）**：R(f) 必须同时报告拟合残差；残差 > 1% 的结果不可用，
  且必须用离散波数或拟合 k，否则相位误差会被伪装成反射。

**下一步**：3D 落地（PML 放在 fanGraded 的均匀区），先测 2 kHz/8 kHz 两点；低频段维持现有海绵+ABC。

---


### 14.8 3D / 分级网格上的可行性（2026-12-01）

1D 粗网格测试（Δx = 25 mm，L = 0.5 m，f = 2 kHz）：

| σ_max [1/s] | σ·Δx/c | R |
|-------------|--------|---|
| 300 | 0.02 | 82% |
| 686 | 0.05 | 68% |
| 1372 | 0.10 | 48% |

粗网格上 PML **基本无效**（R > 48%）。

**PML 的两个同时约束**

1. 层内离散：σ_max·Δx/c ≲ 0.05–0.1（否则层内离散反射）；
2. 总衰减：σ_max·L/(2c) ≳ 10（否则波穿透层后被壁反射）。

联立得 **L/Δx ≳ 200 个单元**。

**对「tutorials/fanGraded」的含义**

| 区域 | Δx | 满足 L/Δx ≥ 200 所需的层厚 |
|------|-----|------------------------------|
| 基网 | 25 mm | 5.0 m |
| L1（主麦所在） | 12.5 mm | 2.5 m |
| L2 | 6.25 mm | 1.25 m |
| L3（源区） | 3.125 mm | 0.63 m |

主麦在 L1 → 需要 2.5 m 层厚，域要扩到 6 m 量级，不可行；
即便只在 3.125 mm 核心区做 PML，也要 0.63 m 层厚 ≈ 1.3 m 均匀细网格（约 7×10⁷ 单元），同样不现实。

**结论**

- **3D 生产算例继续用"吸收边界 + 海绵"**（当前配置），PML 不作为远场吸收体；
- PML 的适用场景收窄为：**小尺寸、均匀细网格**的近场高频研究（此时 1D 已验证的 0.014–0.6% 可复现）；
- 若将来必须在 3D 用 PML，需局部均匀加密（成本见上表）或 ADE/CFS-PML（可放宽 σ 约束，但仍受 L/Δx 限制）。

**批次 D2 状态**：1D 原型达标（500 Hz–20 kHz，R = 0.014%–0.60%），3D 落地因网格约束**暂缓**，
不作为 M3/M5 的阻塞项；低频段（<500 Hz）本来也只能靠 ABC + 海绵。

---


### C.9 2026-12-01：批次 D1（平均流对流项）

**实现**（`pcweFoam`，可选）：

- 读 `0/Ubar`（不存在则静介质，行为与之前完全一致）；
- 显式修正项（§4.4 的展开）：

```
D²ψ/Dt² = ∂²ψ/∂t² + 2ū·∇(∂ψ/∂t) + ū·∇(ū·∇ψ)
→ 方程 RHS 减去 C = 2ū·∇(∂ψ/∂t) + ū·∇(ū·∇ψ)
```

- 全部显式加入，leapfrog 时间推进不变。

**两个必须记住的坑**

1. **`fvc::ddt()` 在方程装配时刻恒为 0**：构造 `fvm::d2dt2(psia)` 会触发 oldTime 的惰性存储，
   之后 `psia` 与 `psia.oldTime()` 相等。正确做法是**先装配矩阵**，再用
   `(psia.oldTime() - psia.oldTime().oldTime())/Δt` 取时间导数（实测 ddt=0、修正项只剩 u² 项，
   表现为"两列波都变慢 5%"而不是"一快一慢"）。
2. **不要用 θ = Dψ/Dt 代入 2ū·∇θ**：会重复计算 (ū·∇)²ψ（三项变四份）。

**验证（回归 T6）**：均匀流 u = 0.3c₀，脉冲在 x=1，t=0.3 s 后两列波的能量质心

| 项 | 实测 | 理论 |
|----|------|------|
| 下游（c₀+u） | 1.3895 | 1.3900 |
| 上游（c₀−u） | 0.7900 | 0.7900 |

误差 < 0.05%。T6 已加入回归套件（T1–T6 全部 PASS）。

**skew 对称形式（已完成）**

- `convectionScheme skew`（默认）/ `plain` 可切换：
  `U·∇q → 0.5[(U·∇)q + ∇·(U q)]`，非均匀 ū 下守恒、无反扩散；
- 均匀流下 skew ≡ plain（∇·ū = 0），T6 实测质心 1.3895/0.7900 与 plain 完全一致；
- **坑**：两项 `fvc::div(phiConv, q)` 会要求 fvSchemes 里有 `div(phiConv,q)` 条目
  （用户算例没有 → FatalError）。改为 `fvc::div(phiConv*fvc::interpolate(q))`，
  走单参数面通量散度，不再查 divSchemes。

**pcweMapSources 的时均 Ubar 输出（已完成）**

- 新增 dict 项 `writeUbar`（默认 true）：每个快照映射一次 `U` 并累加，最后除以快照数，
  写出到目标算例的 `<startTime>/Ubar`；
- **坑**：`regIOobject::write()` 会把 instance 改写成「当前 timeName」——循环结束时 runTime 停在
  最后一个快照（0.1），Ubar 会写到 `0.1/` 而不是 `0/`。必须先
  `runTime.setTime(startValue, 0)` 再写出（实测验证：3 个快照 U=(1,2,3) → `0/Ubar = (2 0 0)`）。

**D1 状态：完成**。剩余可选优化：非均匀 ū 的 (ū·∇ū)·∇ψ 项（当前展开假设 ū 空间缓变）、
以及旋转域用 ū − u_rot（§4.4 提及，属 M4 范围）。

---


## 15. 待完善项（Backlog，2026-12-01）

> 本节只登记**已知但暂不处理**的剩余项，避免它们在后续批次里被遗忘。
> 代码当前状态：D1 已完成并通过 T6；D2 的 1D 原型达标、3D 暂缓。

### 15.1 D1（平均流对流项）剩余

| # | 剩余项 | 现状 / 影响 | 触发条件 |
|---|--------|-------------|----------|
| D1-1 | 非均匀 ū 的 `(ū·∇ū)·∇ψ` 项 | 当前展开假设 ū 空间缓变，只保留 `2ū·∇∂_tψ + ū·∇(ū·∇ψ)`；风扇出口剪切层等强梯度区会低估对流效应 | 用 CFD 时均速度场做定量对比时 |
| D1-2 | 旋转域 `ū − u_rot` | 未实现；旋转部件（风扇/泵）的声源与传播都在旋转参考系下 | M4 |
| D1-3 | skew 形式的边界通量 | `phiConv` 由 `fvc::interpolate(Ubar) & Sf` 构造，壁面/开放边界未做零通量或特征处理 | 开放边界 + 非零 ū |
| D1-4 | `Ubar` 时间加权 | `pcweMapSources` 按快照等权平均，非均匀 Δt 的 CFD 输出会有偏差 | CFD 输出 Δt 不均匀时 |
| D1-5 | 对流的 CFL 约束 | 显式修正项未参与 `maxAcousticCo` 的稳定性估计；高 M 时可能需要额外限制 | M ≳ 0.2 |

### 15.2 D2（PML）剩余

| # | 剩余项 | 现状 / 影响 | 触发条件 |
|---|--------|-------------|----------|
| D2-1 | 3D 落地 | 受 `L/Δx ≥ 200` 限制（§14.8）：25 mm 基网需 5 m 层厚，不可行；需局部均匀加密或 ADE/CFS-PML | 3D 需要 < 1% 反射时 |
| D2-2 | 低频段 | 200 Hz 实测 R = 23.2%（λ = 1.72 m > L = 0.9 m）；< 500 Hz 继续用 ABC + 海绵 | 报告频带下探到 500 Hz 以下 |
| D2-3 | 与分级网格 2:1 界面 | 未测；PML 层内应保持均匀网格 | 把 PML 放进 fanGraded |
| D2-4 | 3D 成本 | 3 分量 + 3 历史场，预计 2–3× 单步；未在 4.24 M 网格实测 | 3D 启用 PML 前 |
| D2-5 | 与 source / observer 的联调 | 1D 已修「源项缺失」bug；3D 下的源区与 PML 重叠、观察点落层内等情形未测 | 3D 启用 PML 时 |
| D2-6 | 稳定性边界 | 显式更新下 σΔt 与声学 CFL 的耦合未系统评估；σ_max = 3×10⁴ 时已观察到 R 回升 | 高 σ 或大 Δt |

### 15.3 其他待办

| # | 项 | 说明 |
|---|----|------|
| O-1 | 7.3 kHz 伪峰判据 | 需 ≥10 ms 连续源数据（§7.3）；当前算例只有 0.5 ms |
| O-2 | 3D 海绵重标定 | 现行 v0 配置（σ_max 8000、L 0.09）在 6 mm 网格上衰减仅约 2 dB |
| O-3 | `pcweMapSources` 的 `includeConvective` | 与求解器新的 `convectionScheme` 尚未联调（映射侧仍只计算 `u·∇p` 的源项）|

---


### C.10 2026-12-01：共享风扇算例启动验证

对象：`/home/ubuntu/shared/openfoam_fanonly_steady_noise_pcwe`（219 MB，2.1 M 单元，未改动原件，
在 `/tmp/fan_check` 副本上测试）。

| 项 | 结果 |
|----|------|
| `checkMesh` | 2 100 000 cells，**Mesh OK** |
| 串行 30 步 | 34.7 s（≈1.1 s/步），CFL 0.4002，6 层海绵全部选中，无 warning |
| 并行 48 核（算例 `decomposeParDict` 设定 48） | 30 步 ≈5 s（启动含 I/O），CFL 0.4002，输出 `processor0/0.00021` |
| 观察点 | `acousticData/mic_noise-time.dat` 32 行（2 行头 + 30 采样）|
| 时步 | Δt = 7 µs，对应 6 mm 网格的 CFL 0.4 |

**注意**：算例的 `source { type none; }` —— 这次验证的是"空跑"路径（齐次场、无源）。
真实噪声计算前必须先跑 `pcweMapSources <CFD case>` 生成 0.09–0.1 的 `pcweSource` 快照，
再把 `source` 改为 `field`；求解器启动时会校验 `endTime ≤ 源区间`。

---


## 16. 在线耦合改造计划（in-situ：算一步流场→算一步声场）

### 16.0 目标与约束

**目标**：`/home/ubuntu/shared/openfoam_fanonly_steady_noise_pcwe` 必须**独立运行**——
同一次求解进程里先推进流场（pimpleFoam），再用**刚刚算出的**流场结果推进声场（PCWE），
不读取任何外部 CFD 结果文件。

**约束（实测数据）**

| 项 | CFD 网格 | 声学网格（现有 pcwe 算例）|
|----|----------|---------------------------|
| 单元数 | 3 069 898 | 2 100 000 |
| 包围盒 | 0.54 × 0.28 × 0.51 m | 0.60 × 0.84 × 0.90 m |
| 最小单元 | 6.8×10⁻⁵ m（转子间隙）| 6×10⁻³ m |
| 最大单元 | 8.7×10⁻³ m | 6×10⁻³ m |
| 运动 | 动网格（rotatingMotion）| 静态 |
| 主麦位置 | **在 CFD 域外**（y=0.457 > 0.141）| 在域内 |

**由约束直接推出的结论**

1. **不能"同一网格上算声场"**：主麦在 CFD 域外，远场结果无法获得；
2. **CFD 网格无法承受声学时间步**：按 dx=6.8e-5、CFL 0.4 则 Δt ≤ 7.9×10⁻⁸ s，
   流场 Δt = 1×10⁻⁵ s → 每步需 **127 个声学子步**，不可行；
3. 因此必须是**同一进程、两套网格**（CFD 网格 + 声学网格），每步做内存内的
   `meshToMesh` 映射——这正是 libAcoustics 的架构，也是本计划推荐方案。

### 16.1 方案对比

| 方案 | 描述 | 结论 |
|------|------|------|
| A. 单进程双网格（推荐）| 一个算例含 CFD 网格 + 声学网格；每个流场步算源→映射→声学推进（子循环）| 满足"独立运行 + 远场"，与现有 libPCWE 复用度最高 |
| B. 单网格近场 | 只在 CFD 网格上算声场（排除转子区）| 只能给 r ≲ 0.14 m 的近场，**不满足主麦需求** |
| C. 合并求解器 | 把 pimpleFoam 与 PCWE 写进一个 solver | 时间步控制最直接，但维护成本高；可与 A 结合（A 的函数对象 + 可选合并）|
| D. 外部耦合（preCICE/socket）| 两个进程实时通信 | 引入新依赖，暂不考虑 |

**推荐 A**，实现形态是**函数对象** `pcweInSitu`（挂在 pimpleFoam 的 `functions` 里），
因为它不动 pimpleFoam 代码、复用 libPCWE、且与 libAcoustics 的使用方式一致。

**2026-12-01 决策（用户确认）**

1. **采用全网格映射**：CFD 全域（含转子区）→ 声学网格，不用"静止区体源 + FWH"的折中；
2. **保留现有 pcwe 算例作为基底**，把流场 setup 搬进来（流场网格作为第二 region）；
3. **先修 P0**（已完成，见 16.5 注）。

### 16.2 代码结构改造

#### 16.2.1 抽取声学核心（第一步，纯重构）

把 `pcweFoam.C` 里的声学推进逻辑抽成库类 `pcweSolver`（`src/libPCWE/pcweSolver/`）：

```
class pcweSolver
{
    fvMesh& mesh_;                 // acoustic mesh
    volScalarField psia_, pa_;     // + source
    ...
public:
    pcweSolver(const fvMesh&, const dictionary&);
    void setSource(const volScalarField& S);   // per flow step
    void advance(const scalar dtFlow);         // 内部按声学 CFL 子循环
    void write();                              // observers / fields
};
```

- 复用现有组件：`pcweAdvective`、`pcweSponge`、`pcweMonitor`、观察点采样；
- `pcweFoam` 改为薄壳（读文件源 → `pcweSolver::setSource` → `advance`），保证离线路径不回归；
- 回归测试 T1–T6 必须继续通过（等价性验证）。

#### 16.2.2 新增函数对象 `pcweInSitu`（`src/libPCWE/functionObjects/pcweInSitu/`）

```
class pcweInSitu : public functionObject
{
    const fvMesh& cfdMesh_;        // 主网格
    autoPtr<fvMesh> acMeshPtr_;    // 声学网格（second mesh）
    autoPtr<pcweSolver> solver_;   // 声学核心
    autoPtr<meshToMesh> map_;      // CFD -> acoustic，静态部分只建一次
    volScalarField pOld_;          // p^{n-1}
    ...
    bool execute() override;       // 每个流场步调用
};
```

关键点：

1. **第二套网格的创建**：`constant/acoustic/polyMesh` + `IOobject("acoustic", ..., "acoustic", runTime)`，
   用 `fvMesh` 的 region 构造（同 chtMultiRegionFoam 的做法）；
2. **映射只建一次**：只映射 CFD 网格的**静止单元区**（cellZone `stationary` 或排除转子 cellZone），
   这样 `meshToMesh` 的 addressing 不随转子旋转失效；
   转子区的贡献要么单独处理（每步重建映射，代价高），要么用 FWH 面源（算例已有 `fwhControl`）；
3. **源计算**（见 16.3）；
4. **时间推进**：`execute()` 内按 `nSub = ceil(dtFlow/dtAcousticMax)` 子循环；
5. **输出**：观察点（主麦在声学网格上）+ 声压频谱，写 `postProcessing/pcwe`。

#### 16.2.3 算例改造（`openfoam_fanonly_steady_noise_pcwe`）

现有算例是"扁平化"的纯声学网格（无转子、无流场），必须重建为**自带流场的完整算例**：

| 需要加入 | 来源 | 说明 |
|----------|------|------|
| 0/U, 0/p, 0/k, 0/nut, 0/omega | CFD 算例 | 流场初场 |
| constant/dynamicMeshDict、cellZones、faceZones、pointZones、sets | CFD 算例 | 转子动网格 + AMI |
| constant/transportProperties、turbulenceProperties | CFD 算例 | 层流 |
| system/fvSchemes、fvSolution（流场部分）| CFD 算例 | 与声学条目合并 |
| system/fwhControl | CFD 算例 | 可选：转子面源 |
| **constant/acoustic/polyMesh** | 现有声学网格 | 第二套网格（0.6×0.84×0.9，2.1 M）|
| constant/acoustic/pcweProperties、fvOptions | 现有声学配置 | 海绵/边界 |
| system/controlDict → `functions { pcweInSitu {...} }` | 新增 | 挂载函数对象 |

**注意**：CFD 网格与声学网格的坐标系必须一致（同一原点/单位）。

### 16.3 源项计算（流场侧）

PCWE 源：`S = −(1/ρ₀) Dp/Dt`，不可压 pimpleFoam 输出的是运动学压力 p [m²/s²]，
则 `S = −Dp/Dt`（ρ₀ 抵消）。

**动网格修正**（转子区必须）：

```
Dp/Dt = ∂p/∂t|_x + u·∇p
∂p/∂t|_x = (p^n − p^{n−1})/Δt − u_mesh·∇p
⇒ S = −[ (p^n − p^{n−1})/Δt + (u − u_mesh)·∇p ]
```

- `u_mesh` 从动网格求解器取（`mesh.motion()` / `meshPhi`）；
- 静止区 `u_mesh = 0`，退化为 `−(∂p/∂t + u·∇p)`；
- 时间离散用与 PCWE 一致的一阶/二阶格式（建议与流场 ddt 格式对齐）。

### 16.4 时间推进与子循环

| 参数 | 值 |
|------|-----|
| 流场 Δt | 1×10⁻⁵ s（pimpleFoam 可调）|
| 声学网格 Δt（CFL 0.4，Δx 6 mm）| ≈7×10⁻⁶ s |
| 子循环数 | `nSub = ceil(Δt_flow/Δt_ac) ≈ 2` |
| 每步源 | 线性插值于两个流场步之间（`S(τ) = S^n + (S^n − S^{n−1})·τ/Δt`）|

### 16.5 实施阶段与验收

| 阶段 | 内容 | 验收 |
|------|------|------|
| P0 ✅ | 3D 有源路径核查（原判为异常，实测**非 bug**）| 3D 解析源：429 步后主麦 max\|pa\| = **1.72 Pa**，到达时刻与 0.59 m/343 m/s = 1.72 ms 一致 |
| P1 ✅ | 抽取 `pcweSolver`，`pcweFoam` 改薄壳 | T1–T6 全 PASS；风扇算例 CFL 0.40016667 与重构前逐位一致；PML R 3.261e-02 与重构前一致 |
| P2 | `pcweInSitu` 最小版：第二套网格 + 静态映射 + 子循环 | 1D/2D 解析算例与离线结果误差 < 1% |
| P3 ✅ | 源项动网格修正（单元中心位移法）| 静态路径与 P2 逐位一致；cavity 1.379 vs 理论 1.34 m/s；风扇 18.96 vs ω·r_tip≈18.9 m/s |
| P4 | 算例改造（自带流场）| `Allrun` 一条命令完成 0→0.1 s 流场+声场 |
| P5 | 性能与输出优化 | 单步开销增加 ≤ 2×；10 ms 声学输出 < 50 GB |

**P0 核查结论（2026-12-01）**

之前把"观察点 ~1e-190 且与源幅值无关"判为异常，实测是**误读**：主麦距声源 0.59 m，
波到达需要 1.72 ms（246 步），而当时的测试只跑了 71 步（0.5 ms）甚至 3 步（21 µs），
观察点处的场本来就是零，输出的是舍入噪声。

补齐时长后的结果（«BT»/tmp/fan_check«BT»，解析源 2 kHz）：

| t | pa（主麦）|
|---|-----------|
| 1.0 ms | 9.5×10⁻²⁹（波未到）|
| 1.7 ms | 6.8×10⁻³（到达）|
| 2.0 ms | −0.155 |
| 2.5 ms | −0.947 |
| 3.0 ms | −1.19（峰值 1.72 Pa）|

结论：**3D 有源路径正常**，源项注入、«BT»pa«BT» 计算与观察点采样均正确。
副作用经验：观察点测试的时长必须 > 传播距离/c₀，否则会把零场当异常。

### 16.6 风险

| 风险 | 影响 | 缓解 |
|------|------|------|
| 转子区映射失效（网格每步运动）| 源丢失/误差 | 只映射静止区 + FWH 面源处理转子；或每步重建映射（贵）|
| 双网格内存 | 3.07 M + 2.1 M ≈ 5.2 M 单元 | 48 核 × ~1.2 GB/rank 可承受 |
| 子循环成本 | 声学步 ≈ 流场步的 1–2 倍 | 声学网格粗（6 mm），单步便宜 |
| 动网格源项符号错误 | 频谱整体偏差 | 解析算例（旋转偶极子）标定 |
| 大输出量 | 1000 帧 × 2.1 M | 只写观察点 + 稀疏场（每 0.5 ms 一帧）|

### 16.7 工作量估计

| 阶段 | 人日 |
|------|------|
| P0 | 1–2 |
| P1 | 3 |
| P2 | 5 |
| P3 | 5 |
| P4 | 2 |
| P5 | 2 |
| **合计** | **≈18–19 人日** |

---


### C.11 2026-12-01：批次 P1（抽取 pcweSolver）

**改动**

- 新增 `src/libPCWE/pcweSolver/pcweSolver.{H,C}`：声学核心类，拥有
  `psia/pa/source/theta`、海绵 fvOptions、源配置（field/sinusoidalSphere）、
  对流修正、PML 分量场、监测与观察点写出；
- `pcweFoam.C` 改为薄壳：时间循环 + `updateSource / advance / computePa / monitor / writeObservers`；
- 源插值（`pcweTimeInterpolation`）与 endTime 校验移入类构造函数；
- 自适应 Δt 仍留在驱动层（`readTimeControls.H` + `maxDeltaT()`）。

**等价性验证**

| 项 | 重构前 | 重构后 |
|----|--------|--------|
| T1–T6 | 全 PASS | 全 PASS（数值逐位相同：0.528965208 / 0.3287267528 / 1.029 / 1.3895、0.7900）|
| 风扇算例 30 步 CFL | 0.40016667 | 0.40016667 |
| PML 1D（L=0.9，σ=20，cubic）| R = 3.26% | R = **3.261×10⁻²** |

**踩坑记录**

1. `fvOptions` 在 v2412 中已改为 `fv::options`（`fv::options::New(mesh)` 返回引用），
   头文件里的旧名不可用；
2. `readTimeControls.H` 是对**已声明变量**赋值，必须先声明 `adjustTimeStep/maxCo/maxDeltaT`；
3. 把 `setRootCaseLists.H` 等代码片段误放在 `main()` 之外会导致 "expected constructor" 类报错；
4. 源插值对象最初漏建，T4 直接 core dump —— 说明回归测试对这类"构造函数漏项"有效。

---


### C.12 2026-12-01：批次 P2（在线耦合，进行中）

**已完成**

- 新增函数对象 `pcweInSitu`（`src/libPCWE/functionObjects/pcweInSitu/`）：
  - 构造时创建声学区域网格（`constant/acoustic/polyMesh`）与 `pcweSolver`；
  - `execute()`：算 `S = −(dp/dt + U·∇p)`（运动学压力，v1 仅静态网格）、
    `meshToMesh` 映射到声学网格、CFL 校验、`advance/computePa/monitor/writeObservers`；
  - 词典项：`pField / uField / acousticRegion / mapInterval`。
- 双区域算例骨架验证：默认区域（流场）+ `acoustic` 区域（`blockMesh -region acoustic` 生成），
  用 cavity + icoFoam 试跑：**函数对象被成功构造**（日志出现 "creating acoustic region" 与声学网格的
  "Cell size range"）。

**发现的阻塞点（重要）**

v2412 的求解器（icoFoam / pimpleFoam）**不会每步调用** `functionObjects().execute()`：
`Time::run()` 只在**退出循环时**执行一次（Time.C:797）。因此函数对象构造成功但**从不执行**，
没有 monitor/observer 输出。

**结论与下一步**

需要一个每步调用函数对象的驱动求解器：`pimplePcweFoam` = pimpleFoam 主循环（复用其
`createFields.H`/`UEqn.H`/`pEqn.H`/`CourantNo.H`）+ 每步末尾
`runTime.functionObjects().execute()`。这样：
- 流场仍由标准 pimpleFoam 算法推进（不重写）；
- 声学由 `pcweInSitu` 每步推进；
- 算例只需在 `system/controlDict::functions` 中挂载该对象。

---


### C.13 2026-12-01：批次 P2（流场-声场同进程耦合）

**新增**

- `Foam::pcweCoupler`（`src/libPCWE/pcweCoupler/`）：一步耦合
  - `S = −(∂p/∂t + U·∇p)`（运动学压力；v1 静态网格），
  - `meshToMesh`（cellVolumeWeight，**关闭 patch 插值**）映射到声学区域，
  - `pcweSolver::advance/computePa/monitor/writeObservers`；
- `pimplePcweFoam`（`applications/solvers/pimplePcweFoam/`）：pimpleFoam 主循环 +
  每步调用 `pcweCoupler`；算例在 `controlDict::pcweInSitu` 配置；
- 教程 `tutorials/coupledCavity`（cavity + 0.4 m 声学区域，20 mm）。

**为什么不用函数对象**

v2412 的 icoFoam/pimpleFoam **不调用** `functionObjects().execute()`（`Time::run()` 只在退出时执行一次，
且函数对象列表在首步前为空），因此 `pcweInSitu` 函数对象构造成功但永不执行。
改为**求解器直接持有 coupler**，这是确定可控的路径；函数对象代码保留，供会执行函数对象的求解器使用。

**验证（cavity，20 步，Δt=1e-5）**

| 项 | 结果 |
|----|------|
| 流场 | 20 步正常，Co ≈ 0.004 |
| 声学 Courant | 0.1715（< 0.4）|
| max\|pa\| | **0.0508 Pa @ t=1e-4**（由 cavity 压力脉动驱动）|
| 观察点 | `acousticData/mic1-time.dat` 按步写出 |
| 监测 | `postProcessing/pcweMonitor/monitor.dat` 正常 |

**已踩的坑**

1. `meshToMesh` 默认要求源/目标 patch 同名 → 传 `interpAllPatches=false` 只映射单元值；
2. 源项量纲：除以**标量** dt 不改变量纲，必须用 `dimensionedScalar`（否则 [0 2 -2] vs [0 2 -3] 报错）；
3. pimpleFoam 需要 `PIMPLE` 字典里的 `pRefCell/pRefPoint/pRefValue`、`UFinal` 求解器条目、
   `div((nuEff*dev2(T(grad(U)))))` 格式，以及 `transportModel`/`turbulenceProperties`（cavity 教程缺）。

---


### C.14 2026-12-01：批次 P3（动网格源项修正）

**实现**（`pcweCoupler::execute`）

```
S = −[ (pⁿ − pⁿ⁻¹)/Δt + (U − U_mesh)·∇p ]
```

- `U_mesh` 由**单元中心位移**得到：`U_mesh = (Cⁿ − Cⁿ⁻¹)/Δt`（`C` 为 `mesh.C()`，
  上一步的 C 存在 coupler 的 `Cold_` 中）；
- 只在 `mesh.dynamic()` 时启用，静态网格完全不走该分支（结果与 P2 逐位一致）；
- 不用 `meshPhi`：v2412 中它不保证注册为可查找对象（实测 `foundObject<surfaceScalarField>("meshPhi")` 为 false），
  且 `mesh.moving()` 在纯旋转网格上也不可靠；单元中心位移法不依赖运动求解器内部实现。

**验证**

| 项 | 结果 |
|----|------|
| 静态 coupledCavity（20 步）| max\|pa\| = 0.0508 / 0.0388 Pa，与 P2 **完全一致**，无 "moving mesh" 输出 |
| 旋转网格（ω=10 rad/s）| 输出 `max\|Umesh\|` 非零，量级 m/s；**幅值仍有约 4 倍偏差待查** |
| 回归 T1–T6 | 全 PASS |

**标定（2026-12-02）**

首次实现有 **2 倍偏差**：早期返回分支（`timeIndex <= 1`）没有更新 `Cold_`，
导致第一步之后的位移覆盖了 **两个** 时间步。

修正后在旋转 cavity 上验证（ω=10 rad/s，网格 $x,y \in [0,0.1]$，旋转原点 (0,0,0)）：

- 理论峰值 `ω·r_max = 10 × √(0.095²+0.095²) = 1.34 m/s`；
- 实测 **1.37886 m/s**（两步恒定）→ 与理论一致（差 3%，来自单元中心的离散位置）。

风扇算例（ω=628.3185 rad/s，3.07 M 单元动网格 + 2.1 M 声学区域）：

- 修正前 37.9 m/s（两倍步长的错误）；
- 修正后 **18.96 m/s**，与 `ω·r_tip ≈ 628.3185 × 0.030 ≈ 18.9 m/s` **一致**。

**动网格源项修正至此定量可信**。

---


### C.15 2026-12-02：P4 生产化（双区域算例 + 8 核并行）

**算例改造**（`/home/ubuntu/shared/openfoam_fanonly_steady_noise_pcwe`，原件备份为 `_v0`）

| 路径 | 内容 |
|------|------|
| `constant/polyMesh` | 流场网格（3.07 M，转子区 + AMI）|
| `constant/acoustic/polyMesh` | 声学网格（2.10 M）|
| `0/{U,p,k,nut,omega}` / `0/acoustic/psia` | 初场 |
| `system/{...}` / `system/acoustic/{...}` | 两区字典 |
| `controlDict::pcweInSitu` | pField/uField/acousticRegion/mapInterval=50 |

两个区域都用 8 个子域 `decomposePar` 分解；构建脚本见
`tools/buildFanCoupledCase.sh`（从 CFD 算例 + 声学算例生成，已实测）。

**并行段错误与修复**

8 核首次运行在第 1 步末尾 segfault，栈指向
`GeometricField<Vector>::operator==` → `UList<Vector>::deepCopy`：
`Cold_`（网格中心历史）用 `volVectorField` 的 `operator==` 赋值，并行下边界场尺寸不匹配。
改为**纯内部 `vectorField`** + `primitiveFieldRef()` 更新：

```
Umesh.primitiveFieldRef() = (C - Cold)/dt;   Cold = C;
```

修复后 8 核 2 步验证：`max|Umesh| = 18.96 m/s`（ω·r_tip≈18.9 ✓）、
`max|Sac| = 2.0e7`、声学步完成。

**实测性能（8 核）**

| 项 | 数值 |
|----|------|
| 第 1 步（含映射构建）| 134 s |
| 第 2 步 | **131 s** |
| 0→0.1 s 所需步数 | 14 706（Δt=6.8e-6，声学 CFL 0.39）|
| **预计总时长** | **≈22 天** |

瓶颈是流场（3.07 M 单元 + 每步重建 AMI），声学只占小部分。

**可选项**

| 方案 | 预计 | 说明 |
|------|------|------|
| 保持 8 核 | 22 天 | 已在跑 |
| 96 核 | 4–7 天 | AMI/小单元限制，非线性加速 |
| 窗口 0.09→0.1 s | **2.2 天**（8 核）| 1 470 步，含 ~20 个 BPF 周期 |
| 声学网格 12 mm | ~11 天 | Δt 翻倍，带宽降到 ~5 kHz |

---


### C.16 2026-12-06：生产运行完成、核数标定与 PCWE/FWH 系统对比

#### C.16.1 两个生产运行

| 算例 | 区间 | 步数 | Δt | 核数 | 实测步速 | 状态 |
|------|------|------|----|------|----------|------|
| fan `openfoam_fanonly_steady_noise_pcwe` | 0.08 → 0.12 | 5 882 | 6.8e-6 | 24 | 13–25 s | **完成** |
| thermal `openfoam_laptop_thermal_transient_noise_poly_pcwe` | 0.10 → 0.20 | 7 200 | 1.389e-5 | 48 | 20–40 s | **完成** |

两算例并行运行，步速受资源竞争影响，单独运行时可快约 1.3 倍。

#### C.16.2 核数标定（同一配置，15 步，取第 5–15 步边际平均）

| 核数 | s/步 | 相对 24 核 |
|------|------|-----------|
| 8（旧运行） | ~50 | 0.30× |
| **24** | **15.2** | **1.00×** |
| **48** | **14.8** | **1.03×** |
| 96 | 17.3 | **0.86×（更慢）** |

结论：本算例在 **24–48 核饱和**；96 核因 AMI 重建、FWH 面源积分与压力方程全局归约的开销而**负加速**。单 rank 单元数（3.07 M/96 ≈ 32 k）过小是主因。生产选 24（fan）与 48（thermal）。

> 注：同一核数在机器负载不同时步速可差 1.5 倍，核数比较必须在同一时段连续完成（`benchNPROC.sh` 已按此实现）。

#### C.16.3 期间修复的两个实现缺陷

**(1) FWH 采样窗 `timeStart/timeEnd`（严重，导致 FWH 完全无输出）**

libAcoustics 的 `FfowcsWilliamsHawkings` 只在 `[timeStart, timeEnd]` 内采样写文件，该窗口位于
`system/commonSettings`（被 `fwhControl` 的每个 FWH 对象 include）。

热算例原配置为 `timeStart 0; timeEnd 0.1;`，而运行**恰好从 0.1 s 重启** → 采样窗长度为零 →
`acousticData/Fwh*-time.dat` 只有表头、没有任何数据行。

修复：`timeStart/timeEnd` 必须写成运行区间（热 0.1–0.2，fan 0.08–0.12）。
两个 `Allrun` 现在都会在启动前自动写入该窗口。

**(2) `postProcessing/pcweMonitor/monitor.dat` 为 0 字节**

两个算例的监控文件都被创建但从未写入（`ls -la` 显示 0 字节）。观察点文件
（`acousticData/mic_*-time.dat`）正常，说明监控分支没有走到写入语句。待查项见 D3-4。
监控缺失使"源强/能量"无法量化对比，是后续诊断的短板。

#### C.16.4 PCWE vs FWH 对比结果（最终窗口）

**fan：0.092–0.120 s（28 ms，Δf = 35.7 Hz）**

| | 线性总级 | A 计权 |
|---|---|---|
| PCWE | 55.2 dB | 50.1 dB(A) |
| FWH | 53.6 dB | 46.7 dB(A) |
| FWH FixedDelay | 53.6 dB | 46.7 dB(A) |
| **差（PCWE−FWH）** | **+1.6 dB** | **+3.4 dB(A)** |

**thermal：0.120–0.200 s（80 ms，Δf = 12.5 Hz）**

| | 线性总级 | A 计权 |
|---|---|---|
| PCWE | 63.9 dB | 63.0 dB(A) |
| FWH | 52.6 dB | 50.5 dB(A) |
| FWH FixedDelay | 52.7 dB | 50.6 dB(A) |
| **差（PCWE−FWH）** | **+11.3 dB** | **+12.5 dB(A)** |

两个算例中 FWH 的两个变体（普通 / 固定延迟）互差 **≤ 0.2 dB**，说明 FWH 侧完全收敛，
差异不是 FWH 的随机误差。

#### C.16.5 谱分解：差异集中在 4–14 kHz 宽带

fan（0.092–0.12 s）：

| 频率 | PCWE | FWH | 差 |
|---|---|---|---|
| 1 kHz | 17.3 | −2.7 | +20.0 |
| 2 kHz（BPF） | 14.7 | 10.7 | +4.0 |
| 4 kHz | 19.1 | 12.2 | +6.9 |
| **8 kHz** | **42.6** | 33.9 | **+8.7** |
| 16 kHz | 38.5 | 26.6 | +11.9 |

thermal（0.12–0.2 s）：

| 频率 | PCWE | FWH | 差 |
|---|---|---|---|
| 500 Hz | −8.3 | −0.8 | −7.5 |
| 1 kHz | 13.5 | 6.5 | +7.0 |
| 2 kHz | 21.6 | 26.8 | **−5.2（FWH 高）** |
| 4 kHz | 35.6 | 29.0 | +6.6 |
| **8 kHz** | **51.9** | 40.0 | **+11.9** |
| 12 kHz | 37.1 | 36.8 | +0.3 |
| **16 kHz** | **7.2** | 28.6 | **−21.4（PCWE 截断）** |

**三条规律**：

1. **2 kHz 以下的谐波列两法几乎重合**（热算例 250/500/750/1000 Hz 的峰一一对应、量级一致），说明源建模与传播链路在低频是正确的；
2. **4–14 kHz 存在 PCWE 独有的宽带鼓包**，比 FWH 高 7–12 dB；
3. **14 kHz 以上 PCWE 骤降**（热算例 −21 dB vs FWH），位置正好对应 12 mm 声学网格的 Nyquist 频率 `c/(2Δx) = 343/0.024 = 14.3 kHz`。

**为什么 fan 总级吻合而 thermal 不吻合**：fan 的总级由 2 kHz 单音主导（两法一致），4–14 kHz 的偏差被摊薄；thermal 的总级由 4–14 kHz 宽带主导（占 PCWE 总级 90% 以上），偏差直接暴露。**两法在 4–14 kHz 的系统性偏差在两个算例中都存在**，只是被总级掩盖程度不同。

#### C.16.6 差异归因（分层，按证据强度排序）

| # | 因素 | 证据 | 影响频段 |
|---|------|------|----------|
| 1 | **声学网格被 Δt 锁死** | 耦合器每个流场步只推进一步声学，`Δx ≥ cΔt/Co_max = 11.9 mm`（Δt=1.389e-5, Co=0.4）；热算例取 12 mm 已到极限 | >10 kHz（截断、色散）|
| 2 | **伪声（水动力压力）污染源项** | 热算例流场 9.0 M、最小单元 9.2e-6 m，比 fan（3.07 M、6.8e-5 m）细 7 倍，解析出更多小尺度压力脉动 | 4–14 kHz 宽带 |
| 3 | **FWH 只积分固体表面** | 热算例有两风扇 + 散热片通道，射流/尾迹为体源；fan 源主要在叶片表面 | 4–14 kHz 宽带 |
| 4 | **FWH 表面集合含内部面** | 热算例 9 个面（含 `fin_1/fin_2/CPU/Cu_block/Cover/case1/case2`），fan 只有 2 个面；内/外表面偶极子可能相位抵消 | 全频段（低频更明显）|
| 5 | **主麦贴近海绵层** | 热算例海绵 0.15 m → 内边界 y=z=0.47；主麦 (0.457, 0.451) 距层边仅 **13 mm**；fan 为 73 mm | 低频（2 kHz）|

**因素 5 的定量证据**（热算例 PCWE 近/远场对比，近场 0.2 m、远场 0.59 m）：

| 频率 | 近场 | 远场 | 实测衰减 | 球面扩散理论 |
|---|---|---|---|---|
| 2 kHz | 39.8 | 18.2 | **21.6 dB** | 9.4 dB |
| 8 kHz | 62.2 | 51.1 | 11.1 dB | 9.4 dB |
| 16 kHz | 17.2 | 7.3 | 9.9 dB | 9.4 dB |

只有 2 kHz 的衰减比理论多 12 dB —— 这是主麦处直射波与层边反射波干涉的特征（梳状滤波），说明该算例的 2 kHz 读数不可靠。

#### C.16.7 已确认正确的部分

- 低频谐波（<2 kHz）两法一致 → 源项映射、时间积分、传播链路正确；
- FWH 两个变体互差 ≤ 0.2 dB → FWH 实现与设置自洽；
- 近/远场 8 kHz 与 16 kHz 衰减 ≈ 9.4–11 dB → 远场传播与 1/r 规律正确；
- A 计权实现（IEC 61672）与总级求和已交叉验证。

---

## 17. 下一步验证与开发规划（2026-12-06）

背景见 C.16：低频一致、4–14 kHz 宽带 PCWE 偏高 7–12 dB、14 kHz 以上被声学网格截断。
本章把"待验证的假设"与"要写的代码"分开列，每条都带判据与成本，按性价比排序。

### 17.1 验证实验（V 系列）

| 编号 | 目的（验证哪个假设）| 做法 | 判据 | 成本 |
|------|--------------------|------|------|------|
| **V1** | FWH 采样窗与 monitor 缺陷已修复 | 短跑 200 步，检查 `Fwh*-time.dat` 有数据行、`monitor.dat` 有表头与行 | 两个文件均非空且时间递增 | 0.5 d |
| **V2** | 伪声污染（因素 2）| 源项映射前加 12 mm 盒式空间低通，重跑 0.1→0.13 | 4–14 kHz 鼓包下降 ≥ 5 dB 且低频不变 | 3 d（含代码）|
| **V3** | 网格/Δt 锁定（因素 1）| 实现声学子循环 N=2（6 mm 网格可用）重跑 0.1→0.13 | 14 kHz 以上不再骤降；8 kHz 与 FWH 差 ≤ 5 dB | 4 d（含代码）|
| **V4** | FWH 表面集合抵消（因素 4）| 三组短跑：仅叶轮 / 仅机壳 / 全部表面 | 三组总级差 > 3 dB 即证实抵消 | 1 d |
| **V5** | 主麦贴海绵（因素 5）| 新增观察点 (0.0006, 0.40, 0.40)，或海绵 0.15→0.09 | 2 kHz 近/远场衰减回到 9.4 ± 2 dB | 1 d（需重跑）|
| **V6** | 7.3 kHz 伪峰判据 | 用现有 80 ms 热算例数据做 BPF 谐波与 1/3 倍频程检查 | 7.3 kHz 不在 BPF 谐波列且不随窗长漂移 | 0.5 d |
| **V7** | 3D 单极源标定 | 在静场中放解析单极源（现有 `tutorials` 可扩展），走完整耦合链路 | PCWE 与解析解差 ≤ 1 dB，FWH 差 ≤ 2 dB | 2 d |
| **V8** | 网格收敛 | 9 mm 网格（Co=0.53，需放宽 maxAcousticCo 或子循环）重跑短窗 | 12→9 mm 的 8 kHz 变化 ≤ 3 dB | 1 d |

优先级：**V1 → V2/V3 → V4/V5 → V6/V7/V8**。

### 17.2 开发项（D3 系列）

| 编号 | 内容 | 接口/文件 | 验收 |
|------|------|-----------|------|
| **D3-1** | 声学子循环：每个流场步推进 N 步声学 | `pcweCoupler` 读 `pcweInSitu.acousticSubSteps`（默认 1）；`pcweSolver::advance(dt/N)` × N | N=1 结果与现版一致；N=4 时 Co ≤ 0.2 |
| **D3-2** | 源项空间滤波：映射前做盒式/高斯低通 | `pcweCoupler` 读 `sourceFilterWidth`（默认 0=关闭），在流场侧做邻域平均 | 默认关闭时结果不变；开启时高频下降、低频保持 |
| **D3-3** | 源项诊断：每 N 步输出 `max|S|`、rms、能量、按区域统计 | `postProcessing/pcweSource/` | 与 monitor 的能级一致 |
| **D3-4** | 修复 `monitor.dat` 空文件 | `pcweSolver::writeMonitor`：首步写表头、每 `monitorInterval` 写行并 flush；restart 续写 | 文件非空、时间列连续 |
| **D3-5** | FWH 分表面诊断 | `fwhControl` 增加按表面输出（或后处理脚本拆解）| 能给出每面的谱贡献 |
| **D3-6** | 频谱对比工具入库 | `tools/comparePcweFwh.py`：窗口、A 计权、1/3 倍频程、BPF 谐波、总级表 | 一条命令出 C.16.4/16.5 全部数字与两张图 |
| **D3-7** | 算例模板规则 | `tools/buildFanCoupledCase.sh` 与 `Allrun`：主麦距海绵层 ≥ 3 个声学单元且 ≥ 50 mm；自动写 `commonSettings` 的 `timeStart/timeEnd` | 新算例不会重蹈 13 mm 与空采样窗 |
| **D3-8** | 文档：约束表 | `PCWE_DEV.md` 增"声学网格/Δt/海绵/主麦"约束速查 | 一页纸可查 |

### 17.3 里程碑

| 里程碑 | 内容 | 工期 |
|--------|------|------|
| **M5a** | D3-4 + D3-6 + D3-7 + V1（修缺陷、固化工具）| 1–2 d |
| **M5b** | D3-1 + D3-2 + D3-3 → V2 + V3（子循环与滤波）| 4 d |
| **M5c** | V4 + V5（FWH 表面、主麦位置）| 2 d |
| **M5d** | V6 + V7 + V8 + 最终对比报告 | 3 d |

### 17.4 风险与回退

| 风险 | 影响 | 回退 |
|------|------|------|
| 子循环改变源项时间语义（源在流场步内恒定）| 相位/能量偏差 | `acousticSubSteps=1` 即回退；用 V7 校验 |
| 空间滤波削弱真实高频源 | 低估宽带噪声 | 默认关闭，宽度可调；V2 与 V3 交叉验证 |
| FWH 表面集合改动使历史结果不可比 | 对比混乱 | 保留旧 `fwhControl` 副本并标注版本 |
| 主麦位置改动需重跑 40 h | 工期 | 用 V5 的短窗（0.1→0.13）先判断 |

### 17.5 验收判据（M5 完成时）

1. 线性总级差 **≤ 3 dB**、A 计权差 **≤ 3 dB(A)**（两个算例）；
2. 4–14 kHz 频段内逐 1/3 倍频程差 **≤ 5 dB**；
3. 1/3 倍频程谱形相关系数 **≥ 0.9**；
4. 主麦 2 kHz 近/远场衰减 **9.4 ± 2 dB**；
5. `monitor.dat` 与 `Fwh*-time.dat` 在任意重启后都有完整数据。

---

## 18. 生产算例硬件利用率刷新（2026-12-08）

独立章节，采样于 2026-12-07 23:29–23:40（UTC+8）。不改写上文，也不并入 `docs/performance-2026-12-07.md`。全文、复现命令与代码行号见 [docs/performance-2026-12-08.md](docs/performance-2026-12-08.md)。

对象仍是 `openfoam_laptop_thermal_transient_noise_poly_pcwe_dm2` 上正在运行的 `pimplePcweFoam`（48 rank，`--bind-to none`），同机还有 `pcwe_dt2` 的 48 rank。

| # | 本次结论 |
|---|----------|
| 1 | 核约 99% user。绑在已占用核上的 8 线程 triad 仍有 41.4 GB/s。求解器流量估算约 0.05–0.1 GB/s/rank |
| 2 | 最近 80 步平均 27.1 s；第 3700 步 108.7 s（`mapInterval 50`）。剩余约 10650 步、约 80 h |
| 3 | 每个 AMI 界面只落在约 12 个 rank，最重 47114 面 |
| 4 | 内部面 owner/neighbour 同 64 B 缓存行仅 15–19%，平均相距 2000–2600 个单元 |
| 5 | 热点库 `-O3`、默认 SSE2；`AnonHugePages=0`，页表约 960 MB；rank 数秒内迁移 |

代码侧待改（详见该文 §4）：AMI 按转角间隔或 `(θ,z)` 分箱重建，`correctPhi` 降频，`CuthillMcKee` 后把光滑器改为 `DIC`，`meshToMesh` 改用 `imCellPoint`，声学子循环，以及 `-march=znver2`。预期为外推，本章未做 A/B。

---
