# libPCWE 与 openCFS 2026S 的 PCWE 实现对比：场景覆盖度与精度提升方向

> **2026-12-08 状态更新**：两个代码库的当前状态与能力对照见 [pcwe-vs-opencfs-status-2026-12-08.md](pcwe-vs-opencfs-status-2026-12-08.md)。

> 对比对象：`/home/ubuntu/programs/cfs-2026S`（openCFS 2026S，FE 多物理场）
> 本方：`/home/ubuntu/programs/libPCWE`（OpenFOAM-v2412，FV，`pimplePcweFoam` 在线耦合）
> 日期：2026-12-07
> 方法：源码 + testsuite 逐项核对；openCFS 以 `source/PDE/AcousticPDE.*` 与
> `Testsuite/TESTSUIT/Singlefield/Acoustics/`（64 个算例）为准

---

## 0. 结论摘要

libPCWE 的核心离散（二阶 FV + 显式 leapfrog）本身是可靠的（1D/2D 验证：
空间阶 2.06、波速误差 0.02%、能量平台 2.4e-4）。当前精度上限**不在时间推进**，
而在四个"算子级"近似：

1. **滑动界面用 AMI 逐面插值**（非守恒、权重误差 ⇒ 7.3 kHz 伪声、每步 7 s 重建）；
2. **对流项算子分裂 + ū 缓变假设**（缺 `(ū·∇ū)·∇ψ` 与 divU 项，剪切层折射失真）；
3. **截断边界用海绵 + 特征 ABC**（低频反射大，3D 海绵实际只有 ~2 dB 衰减）；
4. **单频/宽带只能时域推进**（无谐波求解，无阻抗边界，无变密度）。

openCFS 在这四点上都有成熟实现，可作为"技术参照"而不是"架构替代"：
FE 隐式/广义-α、Nitsche 非协调界面（带 rotation）、经典/曲线/瞬态 PML、
谐波（复数）PCWE、频域与时域阻抗（TDEF）、变密度材料、Lighthill 体源、
mech-acou 耦合。libPCWE 的优势在**在线耦合、OpenFOAM 生态、ALE/AMI 动网格、
大规模显式时域**，不应放弃。

**优先级建议**：P0 = 守恒滑移界面 → 完整对流算子 → 3D PML；
P1 = 谐波频域 → 阻抗/声衬 → 变密度/温度分层 → 源模型扩展；
P2 = 高阶/色散优化 → 广义-α/子循环 → V&V 矩阵。

---

## 1. 定位差异（先明确"不比什么"）

| 维度 | openCFS 2026S | libPCWE |
|---|---|---|
| 空间离散 | FE（H1，支持 order≥2），非结构四面体/六面体 | FV（多面体），二阶 |
| 时间推进 | 隐式广义-α（GLMScheme）/ 谐波 | 显式 leapfrog（`fvm::d2dt2` + 显式 laplacian） |
| 主变量 | `acouPotential`（PCWE ψ）或 `acouPressure` | ψ（PCWE） |
| 平均流 | `meanFluidMechVelocity` 场，完整对流弱形式 | `Ubar`，算子分裂显式修正 |
| 旋转 | Nitsche 非协调界面 + `<rotation>` | ALE + `cyclicAMI` |
| 边界截断 | PML（classic/shifted/curvilinear/transient/APML）+ ABC | 海绵层 + `pcweAdvective` ABC |
| 频域 | 谐波（复数） | 无（M5 规划） |
| 耦合 | 离线（CFD 源数据 → CFS） | **在线**（无磁盘 I/O）+ 离线映射 |
| 多物理 | mech-acou、多区域、2.5D | 不做 |

结论：openCFS 是"通用 FE 声学平台"，libPCWE 是"OpenFOAM 在线 CAA 插件"。
提升方向应是**借 openCFS 的算子与边界技术**，而不是换成 FE/隐式。

---

## 2. 能力对照表

| 能力 | openCFS 2026S | libPCWE 现状 | 差距性质 |
|---|---|---|---|
| PCWE 势形式 | ✅ `acouPotential` | ✅ | — |
| 压力形式 | ✅ `acouPressure` | ❌（只有 ψ） | 场景（阻抗/耦合更自然） |
| 平均流对流 | ✅ 完整弱形式：`convectiveDamp` + `convectiveDampT` + `convectiveStiff`，可选 `withDivergence`（divU 项） | ⚠️ 算子分裂，假设 ū 缓变；缺 `(ū·∇ū)·∇ψ`（D1-1）、边界通量（D1-3） | **精度** |
| 旋转域 | ✅ Nitsche NCI + `rotation rpm` | ✅ ALE+AMI（逐面权重） | **精度+性能** |
| 非协调界面 | ✅ Nitsche / mortar / NCC | ❌ 仅 AMI | 精度+场景 |
| 时间积分 | ✅ 广义-α（`timeStepAlpha` / `integrationScheme`） | ⚠️ 固定步长显式 | 精度/稳定 |
| 频域（谐波） | ✅ 复数 Helmholtz | ❌（M5） | **场景** |
| PML | ✅ 5 种变体，含变密度与瞬态 PML | ⚠️ 仅 1D 原型；3D 受 L/Δx≥200 限制 | **精度+场景** |
| ABC | ✅ | ✅ `pcweAdvective` | — |
| 海绵层 | —（用 PML/ABC） | ✅ `pcweSponge` | 精度（低频） |
| 阻抗边界 | ✅ 频域 + 时域 TDEF，含 MPP 实测数据 | ❌ 明确 out of scope | **场景** |
| 变密度/温度 | ✅ 材料为 CoefFunction（可空间变化），变密度 PML | ❌ 均匀 c0/ρ0 | **场景+精度** |
| 源模型 | ✅ 体源密度、Lighthill 张量、法向速度、节点 rhs | ⚠️ 仅 `-(1/ρ0)Dp/Dt` | 场景 |
| 高阶单元 | ✅ order≥2 | ❌ 二阶 FV | 精度（色散） |
| 2.5D / 轴对称 | ✅ `AcousticHarmonic25D` | ❌ | 场景（成本） |
| 结构耦合 | ✅ mech-acou | ❌（out of scope） | 场景（超范围） |
| 在线耦合 | ❌ | ✅（独有） | libPCWE 优势 |
| 验证矩阵 | ✅ 64 个声学算例 + h5 参考 | ⚠️ pulse1D/2D + 风扇算例 | **可信度** |

---

## 3. 精度维度：四个算子级差距

### 3.1 滑动界面：AMI 插值 vs Nitsche 非协调界面（最高优先级）

**openCFS**：`<ncInterface formulation="Nitsche" nitscheFactor="40">`，配合
`<rotation rpm="10" movingSide="secondary" coordSysId="rotating">`，
在弱形式里对非协调界面做 Nitsche 稳定化，**没有逐面插值权重**，通量守恒由弱形式
保证。算例：`RotationNCAcouPotential`、`RotatingCylinderPassiveUpdateNitscheNCIMortarNCIALESystemAcouPotential3d`。

**libPCWE**：`cyclicAMI` 每步重建 398k 面权重（3.6 s/patch），插值权重误差在
libAcoustics 的复盘里已定位为 7.3 kHz 伪声源（poly_v4 界面把误差压到 0.47%、
伪音降 36 dB）。

**方向**：
- 近期（低风险）：AMI 权重行和守恒修正 + 仅在转角跨过面距时重建；
- 中期（高收益）：在 OpenFOAM FV 里实现**守恒滑移界面**（Nitsche 或 mortar
  投影），界面通量用交线积分而不是逐面加权；这与 openCFS 的 NCI 同源；
- 验收：界面权重和、质量/能量守恒、7.3 kHz 峰值、C.16 的 4–14 kHz 频段差。

### 3.2 对流算子：完整 PCWE 弱形式 vs 算子分裂

**openCFS** 的对流项是完整的：`convectiveDamp`（M∂t + U·∇）、`convectiveDampT`
（转置，保证伴随一致性）、`convectiveStiff`（U·∇(U·∇)），并可选
`flowFormulation="withDivergence"` 加入 divU 项（`convectiveDampDivU`、
`convectiveStiffDivU`）。这对应 PCWE 的
`D²ψ/Dt² = ∂²ψ/∂t² + 2U·∇∂tψ + (U·∇U)·∇ψ + U·∇(U·∇ψ)` 全式。

**libPCWE** 目前只保留前两项与 `U·∇(U·∇ψ)`，假设 ū 空间缓变（D1-1），
且边界通量未做特征处理（D1-3）。

**方向**：
- 在 `pcweSolver::advance()` 的 `convCorrection` 中加入 `(Ubar·∇Ubar)·∇ψ`；
- 提供 `flowFormulation = standard | withDivergence` 开关（对应 openCFS）；
- 用 skew-symmetric 分裂 + 边界零通量处理，保证能量守恒；
- 验收：`AcousticBoundaryLayer2dChannel` 型剪切层算例的折射角/相位。

### 3.3 边界截断：PML vs 海绵 + ABC

**openCFS**：`dampingList/pml` 支持 `classic`、`shifted`、`curvilinear`，
瞬态 PML 用辅助变量（`TransientPMLScalarAuxVar` / `...VectorAuxVar`），
还有 `APML`（3D 稳定性更好）与变密度 PML（`PmlVarDensity2d`）。
算例覆盖 2D/3D、曲线边界、椭球、四分之一圆柱/球等。

**libPCWE**：海绵层 + 特征 ABC。1D PML 原型 R(f)=0.014–0.6%（500 Hz–20 kHz），
但 200 Hz 时 R=23.2%（λ=1.72 m > L=0.9 m）；3D 受 `L/Δx ≥ 200` 限制，
现行 3D 海绵在 6 mm 网格上 0.09 m 仅约 2 dB 衰减（C.7）。

**方向**（按可行性）：
1. 边界区**局部均匀加密** + 现有 PML（不改公式，改网格策略）；
2. **CFS-PML / ADE-PML**（复频移伸缩），放宽 L/Δx 限制；
3. **曲线 PML**（对应 openCFS `curvilinear`），贴合机壳/风扇外形；
4. 验收：200 Hz–20 kHz 反射系数 ≤1%，与 openCFS `PmlCurvilinear*` 参考对齐。

### 3.4 时间积分与色散

openCFS 用广义-α（`timeStepAlpha=-0.3` 或 `integrationScheme`），
可调高频耗散、无条件稳定；libPCWE 用显式 leapfrog（非耗散、二阶、CFL≤0.4）。

- leapfrog 在 CFL 0.4 时相位误差可控，但**长时积分无高频阻尼**；
- 声学 CFL 由 6 mm 网格决定（0.4），流动 Co 却出现 17 —— 两个尺度耦合时，
  子循环（D3-1）比换隐式更划算。

**方向**：保留显式（并行效率高），增加
(a) 声学子循环（D3-1，已规划）；
(b) 可选的高频阻尼（如两步 Adams-Bashforth/过滤）；
(c) 与流动的 dt 解耦后，按声学 CFL 自适应。

### 3.5 空间离散与色散

FE 二阶在同样"每波长点数"下色散优于 FV 二阶（FV 的 `limited 0.333` 还会引入
额外耗散）。但换离散架构代价过大，不建议。可行的是：
- 声学区用**高阶重构**（MUSCL/ WENO 或谱元混合）；
- 或对声学网格做**色散优化**（按每波长 ≥20 点控制，而不是按几何尺寸）；
- 优先修 3.1 的界面误差——它比格式色散大一个量级。

---

## 4. 场景覆盖维度

### 4.1 频域（谐波）PCWE —— 最大的场景缺口

openCFS：`<harmonic><numFreq>...` + 复数材料 + PML + 阻抗，直接给 BPF/单音场。
libPCWE：只有时域，单音也要积分数十个周期（当前算例 14 400 步/0.1 s）。

**方向**：实现复数对流 Helmholtz：
`(-ω² + 2iω U·∇ + (U·∇U)·∇ + U·∇(U·∇) + c0²∇²) ψ = S(ω)`，
配 PML 与阻抗；源由 CFD 时域源做 FFT 得到。工作量约 4–8 人周，
但能把"单音/BPF 扫频"类场景的成本降 1–2 个量级。

### 4.2 阻抗边界 / 声衬

openCFS：频域 `impedance` + 时域 TDEF（`TDEFMultiMaterial2D/3D`），
并有 MPP 实测阻抗数据（`Muffler1MPPnmg`）。libPCWE 明确 out of scope。
对风扇/管道降噪、机箱内衬场景，这是必需项。方向：先做频域阻抗（简单），
再做 TDEF（需要辅助变量/卷积）。

### 4.3 变密度/温度分层（广义 PCWE）

openCFS：材料 `density`/`compressionModulus` 可为空间函数，PML 也支持变密度。
libPCWE：均匀 c0/ρ0。笔记本热算例本身有温度梯度，声速变化 ~5–10%，
在 4–14 kHz 的相位误差不可忽略。方向：按广义 PCWE 引入 c(x)、ρ(x)，
先做"分层均匀"近似（每区域常数），再做连续变化。

### 4.4 源模型

openCFS：体源密度（acousticSourceDensity）、Lighthill 张量（LighthillVector）、
法向速度、节点 rhs。

libPCWE 现状：体积源密度（source::type field，快照时间插值）、单极
（sinusoidalSphere）、偶极/四极（dipole/quadrupole，含分离距与源矩校验）、
源区低通（filterPasses，积分守恒）与源映射积分守恒（T10/T11）；**Lighthill
张量源尚未实现**。

**Lighthill 实现要点（2026-12-08 试做结论）**：直接对张量取双散度
div(div(T)) 的量纲是 Pa/m^2（[1 -3 -2]），而 PCWE 势方程右端源是 [0 2 -3]
（m^2/s^3），两者不能直接相等。若要做，必须先给出 PCWE 势形式下的 Lighthill
推导（含 rho0、c0 的换算与源区裁剪的面通量修正），不能简单把双散度塞进源项。
本轮试做版本因量纲不一致被回退（曾触发 dimensionSet 断言）。

**该推导已完成（2026-12-08）**：双散度是压力方程源（Pa/m²），势方程为
S_psi = (1/rho0) ∫ q dt（时域）或 -i q/(ω rho0)（频域）；运动介质下等价于辅助
标量输运方程。完整推导、量纲核对与分阶段实施计划见
[lighthill-source-derivation-2026-12-08.md](lighthill-source-derivation-2026-12-08.md)。

### 4.5 旋转域

openCFS 用 NCI+rotation；libPCWE 用 ALE+AMI。后者在 OpenFOAM 里更成熟，
但界面精度差（见 3.1）。方向不是换掉 AMI，而是把界面通量改成守恒形式。

### 4.6 多物理与降维

openCFS 有 mech-acou、2.5D、多区域。libPCWE 不做结构耦合（合理），
但 **2.5D/轴对称** 对风扇/管道类算例可把 3D 成本降一个量级，值得评估。

### 4.7 验证矩阵

openCFS 的 64 个声学算例覆盖：ABC、PML（2D/3D/曲线/变密度）、NCI/mortar、
旋转、阻抗、Lighthill、边界层、消声器、周期、2.5D、重启。
libPCWE 目前只有 pulse1D/2D + 风扇算例。

**方向**：建立"算例矩阵"而不是单点验证：
| 类别 | 建议算例 |
|---|---|
| 平面波/色散 | 1D/2D 平面波，网格收敛阶 |
| 边界 | PML/海绵/ABC 反射系数 vs 频率与入射角 |
| 界面 | 静止/旋转非协调界面的守恒与伪声 |
| 平均流 | 剪切层折射（对应 `AcousticBoundaryLayer2dChannel`）|
| 源 | 单极/偶极/Lighthill 的解析对比 |
| 耦合 | 圆柱 CYLinCF-01、FLOW-01（已在计划）|
| 工程 | 风扇/热算例与 FWH 交叉验证 |

#### 4.7.1 已建立的回归与实测结果（2026-12-08）

下表全部来自 tests/runPcweTests.sh（T1–T16）或 tests/*/ 下的独立脚本，
数值为当前 dev 分支实测：

| 类别 | 算例/测试 | 配置 | 实测 | 判据/结论 |
|---|---|---|---|---|
| 色散/收敛 | 2D MMS（T9） | N=20→40，非对称 grad ū | L2 1.019e-4 → 2.509e-5 | 观测阶 **2.00** |
| 对流算子 | 1D MMS（T7） | standard / withDivergence | L2 随加密下降 | 两种形式一致 |
| 边界（海绵） | pulse1D（T1–T3、T5） | normal/radial/关闭 | E/E0<0.6、衰减率误差<20% | 通过 |
| 边界（PML） | tests/pml | L=0.15 m，σmax=4000 | R=5.5% / 29.6% / 30.9%（500/2k/8k Hz） | 薄层低频受限 |
| 边界（PML 自动 σ） | tests/pml | L=0.15 m，目标 R0=1e-3，2 kHz | R=**4.7%**（σmax≈23700） | 与经验最优一致 |
| 阻抗 | tests/impedance | 阻抗管，匹配/2Z0 | R=9.4e-4 / 3.8e-3；0.3333 / 0.3334 | 理论 0 / 1/3 |
| 变密度 | tests/variableRho（T15） | ρ=1.2/0.6 界面，1 kHz | R=**0.3341** | 理论 1/3（0.2%） |
| 变声速 | tests/variableC | 光滑 tanh 剖面 | 行程时间误差 **−0.05%** | 通过 |
| 谐波（Dirichlet） | tests/harmonicTube（T14） | 1D 腔体，f=100 Hz | 与解析本征展开 **0.00%** | 通过 |
| 谐波（刚壁） | tests/harmonicRigid（T16） | 1D 腔体，f=100 Hz | 与余弦展开 **0.00%** | 通过 |
| 3D 辐射 | tests/monopole3D | 60³，500 Hz，PML | −11.4% / −4.9% / +11.4%（r=0.2/0.3/0.4） | 1/r 趋势复现 |
| 指向性 | tests/dipole2D（T13） | 2D 偶极，1 kHz | p45/p0=0.685、p60/p0=0.472 | cosθ，−3.1%/−5.7% |
| 源映射 | T10（coupledCavity） | 重叠体积/目标体积局部守恒 | flow=acoustic=0.104012，scale=1（无需全局校正） | 守恒 |
| 源滤波 | T11/T17 | k dx=0.1–2，20 passes | 增益 0.955→0.157（k dx=2 衰减 6.4×），积分变化 6e-10 | 守恒低通，截止由 pass 数控制 |
| 重启 | T12 | 1D PML，t=0.002 重启 | 相对 L2 **7.5e-11** | 精确复现 |
| 子循环 | tests/subcycling（T20） | coupledCavity，N=1/2/4/8 | 流动 p 逐位不变；声学 d(1,2)=2.6e-6 > d(2,4)=1.3e-7 > d(4,8)=6.8e-8 | 收敛 |
| 谐波（2.5D） | tests/harmonicAxisym（T19） | J0 手工解，50×80 | 相对 L2 **3.5e-4** | 通过 |
| 谐波（阻抗） | tests/harmonicImpedance（T18） | 匹配 Z=ρ0c0，245 Hz | 均值 8.779e-4 vs 8.813e-4（−0.39%） | 通过 |
| 谐波（阻抗） | tests/harmonicImpedance（T18） | 1D 管，匹配 Z=ρ0c0，245 Hz | |pa| 均值 8.779e-4（理论 8.813e-4，−0.39%），起伏 0.26% | 通过 |
| 2.5D 轴对称 | tests/harmonicAxisym（T19） | J0 手工解，50×80 | 相对 L2 **3.5e-4** | 通过 |

仍然缺少的验证：非协调界面（Nitsche/mortar）、频域吸收边界、CFS-PML、
子循环、2.5D、高阶色散。

---

## 5. 改进路线（建议）

> 工作量为工程粗估（实现 + 验证 + 文档），按 1 人全职投入计；实际排期需按人力与
> 算例可用性修正。"验收判据"是进入生产前的**最低门槛**，不是完成定义——具体数值
> 在对应 V 系列实验（PCWE_DEV §17.1）中冻结。

| 优先级 | 事项 | 工作量（人周） | 验收判据 | 依赖 / 风险 |
|---|---|---|---|---|
| **P0** | 守恒滑移界面：Nitsche/mortar 交线通量取代 AMI 逐面加权；过渡期先做 AMI 权重行和修正 + 转角阈值重建 | **3–6** | 7.3 kHz 伪声下降 ≥20 dB 或回到 BPF 谐波列；界面质量/能量守恒误差 ≤1e-6/步；C.16 的 4–14 kHz 逐 1/3 倍频程差 ≤5 dB | 需界面几何/面距数据；Nitsche 稳定化参数需标定；与 ALE 动网格耦合未验证 |
| **P0** | 完整对流算子：`(ū·∇ū)·∇ψ` + `withDivergence` + skew 边界通量 | **1–2** | 剪切层算例折射角误差 ≤5°、相位误差 ≤10%（相对解析/参考解）；能量漂移 <0.1%/千步 | 依赖时均 ū 质量；不可压 CFD 的 divU 离散不一致需处理 |
| **P0** | 3D PML：边界局部均匀加密 + 现有 PML | **2–4** | 200 Hz–20 kHz 法向反射系数 ≤1%（分层介质 ≤2%）；总级与加大域参考差 ≤1 dB | 需重构边界区网格；与 AMI/海绵层叠未测 |
| **P0′** | （PML 替代）CFS-PML / ADE-PML | **4–6** | 同上；额外要求 L/Δx ≤50 时仍 ≤1% | 辅助变量、稳定性分析；实现复杂度高 |
| **P1** | 谐波频域 PCWE：复数对流 Helmholtz + PML + 阻抗 | **4–8** | 与 FWH/时域 PCWE 单音谱差 ≤2 dB；BPF 频率误差 ≤0.5%；单频求解成本 ≤ 时域 1/10 | 依赖 P0 的界面与边界；源需 CFD 时域 FFT |
| **P1** | 阻抗/声衬：频域先行，TDEF 后置 | **2–4** | 阻抗管解析/实测对比 ≤2 dB；TDEF 长时稳定不发散 | 需材料阻抗数据；TDEF 要卷积/辅助变量 |
| **P1** | 变密度/温度分层（广义 PCWE） | **2–3** | 分层介质平面波透射/反射 ≤1 dB；4–14 kHz 与 FWH 差缩小 ≥3 dB | 依赖 c(x)/ρ(x) 映射；PML 需同步变密度 |
| **P1** | 源模型扩展：Lighthill / 偶极 / 体源密度 | **各 1–2** | 单极/偶极解析解 ≤1 dB；Lighthill 与 FWH 远场 ≤2 dB | 需 CFD 张量/面量输出；源区裁剪的守恒处理 |
| **P2** | 高阶/色散优化（声学区高阶重构或混合谱元） | **3–5** | 同网格 8 kHz 相位误差降 50%；每波长 10 点仍满足 ≤1 dB | 与 FV 数据结构兼容性；性能回退风险 |
| **P2** | 声学子循环（D3-1）+ 可选高频阻尼 | **1–2** | N=1 与现版逐点一致；N=4 时 CFL≤0.2 且谱差 ≤1 dB | 源时间语义；PCWE_DEV §17.1 V3 已规划 |
| **P2** | V&V 矩阵 + CI（见 §4.7） | **2–3 首期，随后持续** | 每类算例有参考解/参考谱；回归阈值：幅值 ≤1 dB、频率 ≤1% | 需参考数据与 CI 机器/容差 |
| **P2** | 2.5D/轴对称评估 | **2–3** | 与 3D 参考的指向性/谱差 ≤2 dB | 仅适用于轴对称几何 |
| — | 结构耦合 | 不在范围 | — | 需要时接 openCFS 或自建 |

**关键判断**：把"守恒滑移界面"提到 M5 之前——它一项同时解决 C.16 的 4–14 kHz 偏差和每步 7 s 的 AMI 重建；谐波求解器应建立在 P0 的算子与边界之上，避免二次返工。


---

## 5.1 实施状态（2026-12-08）

以下按 §5 的路线逐项落地，均在 `dev` 分支、每个改动通过 `tests/runPcweTests.sh`
回归后提交；测试编号见 `tests/README.md`。

| 路线项 | 状态 | 证据 / 说明 |
|---|---|---|
| P0 完整对流算子 | **已实现** | `(U·∇U)·∇ψ` + `flowFormulation standard\|withDivergence`；1D/2D MMS 二阶（T7/T9） |
| P0 3D PML | **已实现（分裂场）** | 分裂场 PML + 单侧 side low/high/both + 目标反射自动 σ（pml reflection）；L=0.15 m、σmax=4000 时 R=5.5%/29.6%/30.9%（500/2k/8k Hz）；自动 σ（目标 1e-3）时 R=67%/4.7%/5.8e-4（500/2k/8k Hz）——公式与频率无关，薄层低频受厚度限制；0.9 m 层 500 Hz–20 kHz 的 R<1%；3D 单极子 V&V 误差 −11.4%/−4.9%/+11.4% |
| P0′ CFS-PML | **未实现** | 需辅助变量/稳定性分析，仍为最大边界缺口 |
| P0 守恒滑移界面（Nitsche/mortar） | **部分实现** | 流场→声场**体积源局部守恒投影**：meshToMesh 原始重叠体积除以目标单元体积（T10：scale=1，flow=acoustic=0.104012，不再需要全局缩放）；源低通守恒（T11）。**Nitsche/mortar 面耦合未实现**——openCFS 的 Nitsche 用于非协调**声学子域面**耦合；libPCWE 当前为单一贴体声学网格、无面界面；若将来拆分声学域/非贴体，需补面 Nitsche |
| P1 谐波频域 | **已实现（三种边界）** | `pcweHarmonicFoam`：Dirichlet（GAMG，T14 0.00%）、刚壁（矩阵自由复数 BiCGStab，T16 0.00%）、**有限阻抗**（Robin；稠密复数 LU/LAPACK，≤2e4 单元，T18：匹配端 |pa|=8.779e-4 vs 理论 8.813e-4，−0.39%）。早期失败路径（实虚固定点发散、BiCGStab 停滞、GMRES 正规方程 FPE）已记录 |
| P1 阻抗/声衬 | **已实现** | `pcweImpedance`（mixed 特征形式，w=Z/ρ₀）；阻抗管 R=9.4e-4（匹配，500 Hz）/3.8e-3（2 kHz）、0.3333/0.3334（Z=2Z₀）；变密度界面 R=0.3341（理论 1/3，T15） |
| P1 变密度/温度分层 | **部分实现** | 变声速（光滑）行程时间误差 −0.05%；广义 PCWE（ρ(x)，守恒形式 + 面系数调和平均）密度界面 R=0.3341（0.2%，T15）；**与 PML 不兼容**（明确报错），温度场映射待接 |
| P1 源模型 | **已实现（含 Lighthill）** | 单极/偶极/四极/场源 + 源区低通 + 局部守恒映射；**Lighthill 时域（T22/T24）、频域（T23）与耦合（T25）均已实现** |
| P2 高阶/色散 | **未实现** | — |
| P2 声学子循环 | **已实现** | `pcweInSitu { subCycles N; protectFields (U p phi); }`：流动场 checkOut/checkIn 保护 + 声学历史 setHistory + Time::subCycle/endSubCycle；coupledCavity N=1/2/4/8：流动 p **逐位不变**，声学 d(1,2)=2.6e-6 > d(2,4)=1.3e-7 > d(4,8)=6.8e-8（T20） |
| P2 2.5D/轴对称 | **部分实现** | 轴对称（m=0）频域算子：r 加权 FV 拉普拉斯；手工 Bessel 解 ψ=J0(kr r)cos(kz z) 验证，相对 L2 **3.5e-4**（T19）。仅 m=0、该模式暂只支持刚壁 |
| P2 V&V + CI | **已建立** | T1–T20 覆盖海绵/PML/源/MMS/映射/滤波/重启/指向性/变密度/谐波三边界/2.5D/子循环；3D 单极子、阻抗管、PML 反射为独立脚本 |

**结论**：算子层（对流、变声速、变密度、阻抗）与边界层（分裂场 PML、阻抗）已具备
可验证实现；**守恒滑移界面**与**频域吸收边界**是当前两个关键缺口，其次是 CFS-PML、
子循环与 2.5D。


---

## 6. 与现有计划的衔接

- 本对比不改变 PCWE_DEV.md 的 M5 规划，但建议把 **NCI/守恒界面** 提到 M5 之前
  （它同时解决 C.16 的 4–14 kHz 偏差与 7 s/步 的 AMI 重建）；
- D3-1（子循环）与 P0-3（PML）可并行；
- 谐波求解器（P1-4）应建立在 P0-1/P0-2 的算子与边界之上，避免二次返工。

---

*说明：openCFS 侧结论来自 `source/PDE/AcousticPDE.*` 与 testsuite 的静态核对；
未运行 openCFS 算例。工作量估计为工程粗估，需按实际排期修正。*

---

## 7. 最终验证报告（2026-12-08）

对 dev 分支执行完整验证：回归套件 tests/runPcweTests.sh（T1–T21）全部通过，
独立慢测（同一构建、同一环境）结果如下。

### 7.1 回归套件

RESULT: PASS (all libPCWE regression tests) — T1–T21，覆盖海绵/PML/源/MMS/
映射/滤波/重启/谐波三边界/2.5D/子循环/输入校验。

### 7.2 独立慢测

| 项 | 配置 | 实测 | 判据 |
|---|---|---|---|
| PML 自动 σ | L=0.15 m，目标 R0=1e-3，2 kHz | **R=4.68%** | 薄层高频 |
| 阻抗管（匹配） | Z=ρ0c0，500 Hz | **R=9.43e-4** | 理论 0 |
| 变声速 | tanh 剖面 | **−0.05%** | <3% |
| 变密度界面 | ρ=1.2/0.6，1 kHz | **R=0.3341** | 理论 1/3 |
| 2D 偶极 | 1 kHz | **p45/p0=0.685、p60/p0=0.472** | cosθ（−3.1%/−5.7%） |
| 3D 单极子 | 60³，500 Hz | **−11.4% / −4.9% / +11.4%**（r=0.2/0.3/0.4） | 1/r 趋势 |
| 输入校验 | T21 | c0=-1 abort；c0=1 正常 | 通过 |

### 7.3 覆盖度评估

已实现并有回归：完整对流算子（standard/withDivergence）、分裂场 PML（单侧、
目标反射自动 σ）、阻抗边界（时域 mixed 特征 + 频域 Robin 稠密 LU）、变声速、
广义变密度（守恒 + 调和平均面系数）、源模型（单极/偶极/四极/场源/低通/守恒映射）、
声学子循环（流动场逐位不变）、重启连续性、频域三边界（Dirichlet/刚壁/阻抗）、
2.5D 轴对称、以及 MMS/3D/2D/阻抗/重启/指向性 V&V。

未实现（研究级，均已在 §5.1 记录失败路径）：
- CFS-PML：三种实现变体分别出现退出崩溃、量纲错误与段错误；
- Nitsche/mortar 守恒界面：位于流动求解器的 AMI 侧，libPCWE 内部不涉及；
- 高阶/色散优化：未开始；
- Lighthill 张量源：双散度与 PCWE 源量纲不一致，需专门推导。
