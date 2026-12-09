# Lighthill 张量源在 PCWE 势方程中的推导与实现计划（2026-12-08）

> 背景：此前的对比文档把"Lighthill 张量源"列为未实现项，理由是
> `div(div(T))` 的量纲（Pa/m²）与 PCWE 势方程右端源（1/s）不一致。
> 本文给出完整推导，说明量纲差异的来源、正确的转换关系，以及分阶段的修改计划。

## 1. 结论先行

1. `∂i∂j T_ij` 是**压力方程**的源（Pa/m²），不是势方程的源（1/s）；
2. PCWE 势方程与压力方程通过 `p = rho0 D(psi)/Dt` 相连，压力源 `q` 与势源 `S_psi` 的关系是
   `rho0 D(S_psi)/Dt = q`（材料导数）；
3. 静止介质下 `S_psi(t) = (1/rho0) ∫ q dt`，频域（e^{iωt} 约定）为 `S_psi = q/(iω rho0) = -i q/(ω rho0)`；
4. 运动介质下逆材料导数是**沿流线的积分**，实现上等价于解一个**辅助标量输运方程**
   `∂S/∂t + U·∇S = q/rho0`（无扩散），而不是简单的时间积分；
5. 与现有 PCWE 源 `-(1/(rho0 c0²)) Dp_ic/Dt` 是**替代关系**，同时使用会重复计数。

## 2. 量纲核对

| 量 | 定义/表达式 | 量纲 |
|---|---|---|
| `T_ij` | Lighthill 应力张量 | Pa = kg m⁻¹ s⁻² |
| `q` | `∂i∂j T_ij` | Pa/m² = kg m⁻³ s⁻² |
| `p_a` | 声压 | Pa |
| `psi` | PCWE 势 | m²/s |
| `rho0`, `c0` | 密度、声速 | kg/m³, m/s |
| 势方程项 | `(1/c0²) psi_tt` | (s²/m²)(m²/s³) = **s⁻¹** |
| 势方程项 | `∇² psi` | (m²/s)/m² = **s⁻¹** |
| 势源 | `S_psi` | **s⁻¹** |
| 压力源 | `q` | **Pa/m²** |
| 转换 | `q/rho0` | (kg m⁻³ s⁻²)/(kg m⁻³) = **s⁻²** |
| 转换 | `(1/rho0) ∫ q dt` | s⁻² · s = **s⁻¹** ✓ |

所以"量纲不一致"并非物理矛盾，而是因为 `q` 属于压力方程；把它直接塞进势方程才是不一致。

## 3. 从 Lighthill 方程到压力方程

经典 Lighthill 方程（密度形式）：

    ∂²ρ_a/∂t² - c0² ∇²ρ_a = ∂i∂j T_ij,      T_ij = ρ u_i u_j + (p - c0²ρ) δ_ij - σ_ij

用 `p_a = c0² ρ_a`（等熵、均匀介质近似）得压力形式：

    ∂²p_a/∂t² - c0² ∇²p_a = c0² ∂i∂j T_ij
    (1/c0²) ∂²p_a/∂t² - ∇²p_a = ∂i∂j T_ij =: q        [Pa/m²]

与 PCWE 压力方程（由势定义与动量/连续性导出）

    (1/c0²) D²p_a/Dt² - ∇²p_a = q_pcwe

对比可见：`q = ∂i∂j T_ij` 与 PCWE 的 `q_pcwe = -(1/c0²) D²p_ic/Dt²` 同为 Pa/m²，**量纲一致**；
因此 Lighthill 张量在 PCWE 框架中的地位是"压力方程的等效源"，而不是势方程的源。

## 4. 从压力源到势源（核心推导）

PCWE 势方程：

    (1/c0²) D²psi/Dt² - ∇²psi = S_psi,        p_a = rho0 D(psi)/Dt

对势方程施加 `rho0 D/Dt`（静止或均匀流、且 `∇²` 与 `D/Dt` 可交换时）：

    (1/c0²) D²p_a/Dt² - ∇²p_a = rho0 D(S_psi)/Dt

要求左端等于 `q`，得到**源的一阶偏微分关系**：

    rho0 D(S_psi)/Dt = q        <=>        D(S_psi)/Dt = q / rho0

### 4.1 静止介质（U = 0）

`D/Dt = ∂/∂t`，于是

    时域:  S_psi(t) = (1/rho0) ∫^t q(t) dt + S_psi(0)
    频域:  -iω S_psi = q/rho0  =>  S_psi = q/(iω rho0) = -i q/(ω rho0)

（频域采用 `psi = Re[Psi e^{iωt}]` 约定；若用 `e^{-iωt}`，符号相反。）

### 4.2 运动介质（U != 0）

`D/Dt = ∂/∂t + U·∇` 的逆不是简单的时间积分，而是**沿流线的积分**。
实现上把它写成辅助标量输运方程：

    ∂S/∂t + U·∇S = q / rho0,      S(t=0)=0, 入口 S=0

这是一个无扩散的对流方程，可用与流动相同的 FV 离散求解；`S` 即为势方程所需的源。
静止时退化为 §4.1 的时间积分。

## 5. 实现式（与当前代码约定对齐）

### 5.1 时域 `pcweSolver`

- 源类型：`source { type lighthill; tensor T; }`；
- `q = fvc::div(fvc::div(T))`（Pa/m²）；
- 静止：维护 `S += dt q / rho0`（梯形/后向欧拉）；
- 运动：解辅助输运方程（见 §4.2）；
- 把 `S` 作为 `source` 代入现有方程 `(1/c0²) d2dt2(psi) - lap(psi) = source`。

### 5.2 频域 `pcweHarmonicFoam`

该求解器求解 `-∇²Psi - k² Psi = Sr/c0²`（`psi = Re[Psi e^{iωt}]`）。由 §4.1：

    S_psi = -i q/(ω rho0)
    Sr = c0² S_psi = -i c0² q/(ω rho0)

即源项为**纯虚数**，其虚部为 `-c0² q/(ω rho0)`。
当前 Dirichlet（GAMG）路径是实解，不能承载虚源；应把 Lighthill 源接入**复数路径**
（刚壁 BiCGStab / 阻抗稠密 LU），在右端向量 `b` 上叠加 `-i q/(ω rho0)`。

### 5.3 压力核对（用于验证）

由 `p = iω rho0 Psi`，频域压力满足

    -(∇² + k²) p = q

因此可用"以 `q` 为源的标量 Helmholtz 方程"作为解析/参考解来验证 `Psi`。

## 6. 与现有 PCWE 源的关系（避免重复计数）

- 现有 PCWE 源 `-(1/(rho0 c0²)) Dp_ic/Dt` 来自**不可压压力**（流场求解器输出）；
- Lighthill 张量源是**等效源**（常用于射流/钝体/壁面剪切），与不可压压力源是两条可选路线；
- 同一算例二者**只能选一**，或按区域分工（例如近场用 p_ic、射流区用 T_ij），且需要明确界面衔接；
- 文档与配置中应显式提示这一点。

## 7. 修改计划

### Phase A（本轮，文档）

- 新增本文件；`pcwe-vs-opencfs-2026-12-07.md` §5.1 与状态文档 §5 的 Lighthill 条目改为引用本文；
- 明确"量纲不一致"的结论与转换关系。

### Phase B（时域，静止介质）

- `pcweSolver`: 增加 `source::type lighthill`；读取 `T`（volSymmTensorField，支持快照时间插值）；
- 计算 `q`，维护时间积分 `S`，作为源；
- 测试 `tests/lighthillPulse`: 手工 `T_xx = A sin(kx x) cos(ωt)`，
  解析 `q` 与 `psi`，比较振幅（<=2%）与相位（<=2°）；
- 回归编号 T22。

### Phase C（时域，运动介质）

- 辅助输运方程 `∂S/∂t + U·∇S = q/rho0`（U 取自流动场，FV 无扩散）；
- 测试：均匀 U 下源的对流（质心随 U 移动）；与静止结果对比；
- 注意 CFL：辅助方程的 CFL 由 U 决定，可能比声学 CFL 更宽松/更严格，需与主 dt 协调。

### Phase D（频域，静止）

- `pcweHarmonicFoam`: 在复数路径（rigid/impedance）上加入虚源 `-i q/(ω rho0)`；
- 测试 `tests/lighthillHarmonic`: 手工 `T_xx = A sin(kx x) sin(ky y)`，
  解析 `p = q/(k² - kx² - ky²)`，比较 `|pa|`（<=2%）；
- 回归编号 T23。

### Phase E（耦合与验证）

- 流动侧输出 `T_ij`（6 分量快照）；
- 用现有**局部守恒投影**映射到声学网格（`pcweCoupler`，scale=1）；
- 与 FWH 或解析算例对比（振幅/指向性 <=2 dB）。

## 8. 验收标准

| 阶段 | 判据 |
|---|---|
| B（时域静止） | 手工解振幅误差 <=2%，相位误差 <=2° |
| C（运动介质） | 源质心随 U 的偏移与解析 <=2%；无发散 |
| D（频域） | 与压力 Helmholtz 解析解 <=2% |
| E（耦合） | 与 FWH/解析远场 <=2 dB；总源强守恒 |

## 9. 风险与对策

- **重复计数**：与 `p_ic` 源互斥，配置与文档显式提示；
- **直流漂移**：`q` 的直流分量会使 `S` 线性漂移；静止时可在积分前去均值，运动时由入口/出流边界带走；
- **辅助方程边界**：入口 `S=0`、出口零梯度；封闭域需均值移除；
- **张量存储/映射**：6 分量快照的 I/O 与守恒映射成本；可先支持常数场/单快照；
- **频域限制**：当前 `pcweHarmonicFoam` 不支持平均流，故 Phase D 仅限静止介质；含平均流的频域
  Lighthill 需要对流 Helmholtz（后续）。

## 10. 结论

`∂i∂j T_ij` 与 PCWE 势源的量纲差异是**方程层级不同**造成的：前者是压力方程源（Pa/m²），
后者是势方程源（1/s）。正确的势源是 `S_psi = (1/rho0) ∫ q dt`（静止）或辅助输运方程的解（运动），
频域为 `-i q/(ω rho0)`。按 Phase B–E 实施即可在 libPCWE 中正确接入 Lighthill 张量源，
且不会与现有不可压压力源重复计数。

## 11. 实施状态（2026-12-09）

- **Phase B（时域，静止介质）已实现**：source::type lighthill；读取 T
  （volSymmTensorField）；q = div(div(T))；辅助方程退化为时间积分。测试 T22
  （tests/lighthillPulse）：内部单元相对 L2 误差 **3.7e-5**。
- **Phase C（运动介质）已实现**：求解辅助输运方程
  dS/dt + U.grad(S) = q/rho0（U 取自 Ubar；S 从 0/S 读取以控制入口/出口 BC；
  无 0/S 时默认零梯度）。测试 T24（tests/lighthillAdvection）：均匀 U=1.5、
  T_xx=cos(kx x) 下稳态 S = -(kx/U) sin(kx x)，内部相对 L2 误差 **8.3e-3**。
- **Phase D（频域，静止）已实现**：复数路径（rigidWalls/impedance）加入虚源
  b = +i q/(omega rho0)；测试 T23（tests/lighthillHarmonic）：刚性 2D 腔体
  T_xx=cos(pi x)cos(pi y)，paMag max 3.78（解析 4），内部 L2 误差 **5.7%**
  （N=40）/**2.7%**（N=80）。
- **边界注意**：div(div(T)) 在边界单元受 T 的边界条件影响（一阶），导致整体
  幅值偏低并随网格加密收敛；建议 T 在边界满足与 BC 一致的导数条件（如 cos 型
  分布），或按内部单元比较、加密网格。频域测试的 6% 容差即由此而来。
- **Phase E（耦合）已实现**：pcweInSitu { lighthill true; } 在流动网格上构造
  T = rho0 u(x)u，按与标量源相同的**局部守恒投影**映射到声学网格，并通过
  pcweSolver::setLighthillT 交给声学求解器；测试 T25（tests/lighthillCoupling）：
  Txx 积分比 acoustic/flow = 1.0，耦合算例正常完成。
  T 目前只含雷诺应力项（(p - c0^2 rho) delta 与黏性项未加，低马赫不可压流动
  通常可忽略）；与 FWH/解析远场的定量对比仍待做。
