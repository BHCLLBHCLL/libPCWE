# PCWE 求解器开发策略（libPCWE / OpenFOAM-v2412）

> 文档状态：开发策略 v1.1（2026-11-29 完整性复审后补充工程保障、范围边界与计划细则）
> 目标平台：OpenFOAM-v2412（openfoam.com，C++ FVM 工具箱）
> 理论来源：/home/ubuntu/shared/PCWE_papers 下文献 + openCFS 文档 + 在线资料
> 仓库：/home/ubuntu/programs/libPCWE（当前仅含 README 与初始提交 b17a531）
> 编写日期：2026-11-29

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
| D7 | 验证基线 | 1D 脉冲解析解 → 2D 圆柱 CYLinCF-01（Re=200, M=0.03）→ 旋转圆柱 → 3D 风扇/泵 | §7；[5][6] 提供完整数据集与半解析解 |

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
| 变密度/温度分层 | 需 c(x)、ρ(x) 与相应离散 | 见附录 B.4 决策项 |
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

### 7.3 第三级：旋转网格验证（M3 门槛）

按文献 [1] 的两个场景复现（ω = 50 rad/s）：

| 场景 | 设置 | 判据 |
|------|------|------|
| R-A 纯旋转 CAA 网格 | 源区静止，外部声学网格旋转，AMI 连接 | 与静止参考的 p_rms 差 < 1%，指向性图形重合 |
| R-B 旋转 CFD + 旋转 CAA | 源区与声学区同步旋转 | 与静止参考差 < 5%（含插值误差） |

附加检查：AMI 面上 `p_a` 与法向速度连续（跳变 < 1%），无寄生源（源区外 `|∇·u_a|` 应为零）。

### 7.4 第四级：三维工程案例（M5）

| 案例 | 数据 | 关注点 |
|------|------|--------|
| Zenger 轴流风扇 [11] | BPF 225 Hz，D=495 mm，1486 rpm，1.4 m³/s | 与实验麦克风 PSD 对比（100–1000 Hz） |
| 径向泵 [12] | 叶片通过频率谐波 | 旋转域 + 蜗壳反射 |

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
| 频域 | A 计权 | IEC 61672 权重曲线 | 主观响度近似 |
| 频域 | 总声压级 | $L_p=20\log_{10}(p_{rms}/p_{ref})$，$p_{ref}=20\,\mu$Pa | 单一指标 |
| 空间 | 指向性 | 固定半径 $r$ 上的 $L_p(\theta,\phi)$ | 与半解析解/实验对比 |
| 空间 | 声功率 | $W=\oint p_a^2/(\rho_0c_0)\,dS$，$L_W=10\log_{10}(W/W_{ref})$，$W_{ref}=10^{-12}$ W | 无指向性总量 |
| 空间 | 声强矢量 | $\boldsymbol I=\overline{p_a\boldsymbol u_a}$ | 能量流/源定位 |

**与标准的对接**（本地 PCWE_papers 已含相关标准）：

- **ECMA-74**（风扇/风机噪声测量）：PSD/指向性输出格式应能映射到其测点布置与频带要求，
  便于与 Zenger 风扇实验数据 [11] 直接比较；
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

### 8.1 里程碑与交付

| 里程碑 | 任务 | 交付物 | 验收 |
|--------|------|--------|------|
| **M0**（1 周） | 仓库骨架、Allwmake、Make/options、acousticFoam 移植改名、CI 脚本 | 可编译的 pcweFoam 空壳 | wmake 通过；pcweFoam -help 正常 |
| **M1**（2 周） | ψ 方程（无对流）、源项读取（预生成场）、pcweAdvective BC、sponge fvOption、1D/2D 解析验证 | pcweFoam v1 + pulse1D 教程 | V1–V4、V7 通过 |
| **M2**（2 周） | pcweMapSources（meshToMesh + 时间序列）、pcweTimeInterpolation、圆柱算例 | 映射工具 + cylinder2D 教程 | V5、V9 通过；St 与指向性达标 |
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
| R11 | OpenFOAM 升级导致 API 变化（如 fvOptions→fvModels） | 维护成本 | 中 | 隔离版本相关代码（单个 compat 头文件），CI 固定 v2412 |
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
| 数据 | CYLinCF-01 为公开数据集，引用 [5] |

### 10.7 版本兼容与移植

| 版本 | 状态 | 差异处理 |
|------|------|----------|
| v2412 | **主目标** | — |
| v2312 | 兼容（fvOptions 时代） | 预计无需改动 |
| v2506+ | 待评估（本机未安装，未实测） | 若上游已迁移到 `fvModels`/`fvConstraints`，用单个适配头文件封装 |
| foam-extend | 不支持 | 语法差异大，不承诺 |

适配策略：所有版本相关内容集中在 `src/libPCWE/compat/`（宏 + 类型别名），
上层代码只用统一接口。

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
| OpenFOAM v2412 源码 | https://develop.openfoam.com/Development/openfoam | acousticFoam、advective BC、meshToMesh | 本机已安装 |
| OpenFOAM 求解器指南（acousticFoam） | https://www.openfoam.com/documentation/guides/latest/doc/ | 官方文档 | 在线 |
| Hüppe 博士论文（图书馆条目） | https://netlibrary.aau.at/obvuklhs/content/titleinfo/2415742 | PCWE 原始推导 | 付费/馆藏 |
| DAGA 2021 论文 [4] 官方 PDF | http://pub.dega-akustik.de/DAGA_2021/data/articles/000039.pdf | 源项分析 | 文献链接 |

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
| 未发现成熟的开源 FV-PCWE 实现 | 本项目有明确价值与空白 |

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

- [ ] 建立 §3.2 目录结构，提交空 `Allwmake`、`Make/{files,options}`
- [ ] `libPCWE` 最小可编译版本（含一个 `pcweModel` 基类）
- [ ] `pcweFoam` 由 acousticFoam 移植（改名 + 保留 paEqn.H 作为对照）
- [ ] 用 `blockMesh` 生成 1D/2D 空算例，跑通 10 步
- [ ] `.gitignore` 增加 `platforms/`、`lnInclude/`、`*.dep`
- [ ] `LICENSE`（GPL v3，与 OpenFOAM 兼容）
- [ ] README 增补构建与运行说明
- [ ] 首次提交（commit message 规范：`<scope>: <what>`）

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
4. **CFD 与 CAA 网格是否复用**：单网格（声学分辨率主导 → CFD 成本高）还是双网格（需映射，推荐）。
5. **验证数据可得性**：Zenger 风扇实验数据是否可获得；否则以 CYLinCF-01 为主基准。

---

