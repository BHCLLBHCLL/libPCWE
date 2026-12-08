# libPCWE 与 openCFS 当前状态对照（2026-12-08）

> 本文记录 2026-12-08 时 libPCWE 与 openCFS 两个代码库的状态与能力对照。
> 更详细的算子级分析、路线与实测证据见
> [pcwe-vs-opencfs-2026-12-07.md](pcwe-vs-opencfs-2026-12-07.md)（§5.1 实施状态、§4.7.1 实测、§7 最终验证）。

## 1. 数据来源与版本

| 代码库 | 版本/分支 | 状态 |
|---|---|---|
| libPCWE | `dev` 分支，HEAD `a34b1b4`，与 `origin/dev` 同步 | 本会话提交 40 个（累计 69 个）；回归 T1–T21 + 6 项独立慢测 |
| openCFS | 本地 `cfs-2026S`，版本 **26.05（2026S）** | 发布快照（tarball，无 git 元数据）；上游 dev 分支在本机无法匿名访问，故以该快照源码为准 |

openCFS 侧结论来自 `source/PDE/AcousticPDE.cc`（约 211 KB）与 `Testsuite/TESTSUIT/` 的静态核对；
本地未构建/运行 openCFS，因此其精度列为"参考算例"而非实测。

## 2. libPCWE dev 现状

### 2.1 能力

- **时域**（`pcweFoam` / `pimplePcweFoam`）：完整对流算子（`standard|withDivergence`）、
  分裂场 PML（单侧、目标反射自动 σ）、`pcweImpedance` 阻抗边界、可选变声速（`0/c`）
  与广义变密度（`0/rho`，守恒形式 + 调和平均面系数）、源模型（场快照/单极/偶极/四极/MMS）
  与守恒映射/守恒低通、声学子循环（`subCycles` + `protectFields`）、重启连续性、输入校验；
- **频域**（`pcweHarmonicFoam`）：Dirichlet（GAMG）、刚壁（矩阵自由复数 BiCGStab）、
  有限阻抗（Robin，稠密复数 LU ≤ 2e4 单元）三种边界，以及轴对称（2.5D，m=0）算子。

### 2.2 验证（T1–T21 + 独立慢测）

| 类别 | 实测 |
|---|---|
| 1D/2D MMS（对流算子） | 观测阶 2.00（L2 1.019e-4 → 2.509e-5） |
| PML（L=0.15 m，自动 σ） | R=4.7 %（2 kHz）；0.9 m 层 R<1 % |
| 阻抗管（匹配，500 Hz） | R=9.43e-4（理论 0） |
| 变声速（tanh 剖面） | 行程时间误差 −0.05 % |
| 变密度界面（1 kHz） | R=0.3341（理论 1/3） |
| 频域 Dirichlet/刚壁/阻抗 | 0.00 % / 0.00 % / −0.39 % |
| 2.5D 轴对称（Bessel 手工解） | 相对 L2 3.5e-4 |
| 2D 偶极指向性 | −3.1 % / −5.7 % |
| 3D 单极子（60³，500 Hz） | −11.4 % / −4.9 % / +11.4 % |
| 子循环 | 流动逐位不变；声学 d(1,2)=2.6e-6 > d(2,4)=1.3e-7 > d(4,8)=6.8e-8 |
| 重启 | 相对 L2 7.5e-11 |

### 2.3 入口

- 求解器：`applications/solvers/{pcweFoam,pimplePcweFoam,pcweHarmonicFoam}`，工具 `pcweMapSources`；
- 回归：`./tests/runPcweTests.sh`（T1–T21，约 6 分钟，失败即非零退出）；
- 独立慢测：`tests/{pml,impedance,monopole3D,dipole2D,variableC,variableRho,sourceFilter}/`。

## 3. openCFS 26.05 现状（源码核对）

- **声学 PDE 类型**：`acouPressure`、`acouPotential`、`acouPressureSOSatLaplace`、
  `acouSourceDensity`、`acouNormalVelocity`；
- **边界/截断**：ABC（`ABCPDPHI` 等）、PML（classic/shifted/曲线；`PMLAUXSCALAR/VEC`、
  `PMLDampFactor`、`PMLDeterminant` 等辅助方程）、Nitsche（`NitscheABInt`、`NitscheCoupling`）、
  阻抗（`Impedance`、`ImpedanceFct`、`ImpedanceModel`）；
- **源**：`Lighthill`、体积源密度、法向速度；
- **分析类型**：瞬态与谐波；
- **PDE 变体**：`AcousticMixedPDE`、`AcousticSplitPDE`（混合/分裂形式）；
- **算例**：`Testsuite/TESTSUIT/Singlefield/Acoustics` 共 **64** 个声学算例（ABC/PML/NCI/
  阻抗/旋转/2.5D/重启/谐波/边界层等），另有 `AcousticMixed` 1 个。

## 4. 能力对照（2026-12-08）

| 能力 | libPCWE dev | openCFS 26.05 | 备注 |
|---|---|---|---|
| 二阶对流 PCWE（`(U·∇U)·∇ψ`） | ✅ T7/T9 | ✅ 弱形式 | libPCWE 提供 standard/withDivergence |
| PML | ✅ 分裂场、单侧、自动 σ | ✅ classic/shifted/曲线 + AUX 方程 | libPCWE **无 CFS-PML** |
| 阻抗/声衬 | ✅ 时域 mixed + 频域 Robin | ✅ ImpedanceFct/Model（含 TDEF） | libPCWE 无 TDEF |
| 变密度/温度分层 | ✅ 守恒 + 调和平均（T15） | ✅ | libPCWE 不支持变密度 + PML 组合 |
| 谐波频域 | ✅ 三边界 + 2.5D（T14/T16/T18/T19） | ✅ 完整（PML/阻抗/旋转） | libPCWE 稠密求解 ≤2e4 单元 |
| 声学子循环 | ✅ T20 | 未见 | openCFS 以谐波/瞬态为主 |
| Nitsche/mortar 守恒界面 | **部分**：体积源局部守恒投影（T10）；面耦合 ✗ | ✅ NitscheABInt/Coupling（非协调声学子域面） | libPCWE 为单一贴体声学网格，无面界面；见 §4.1 |
| 高阶/色散 | ✗ | ✅ 谱元/SFEM | libPCWE 为二阶 FV |
| Lighthill 张量源 | **部分**：时域/运动介质/频域已实现（T22–T24）；耦合待做 | ✅ | 见 lighthill-source-derivation-2026-12-08.md §11 |
| 2.5D/轴对称 | ✅ m=0 | ✅（`AcousticHarmonic25D` 等） | libPCWE 暂只支持刚壁 |
| 旋转域 | 依赖流动求解器 | ✅ | — |
| 重启 | ✅ T12 | ✅ | — |
| 回归/算例规模 | T1–T21 + 6 慢测 | 64 + 1 声学算例 | — |

## 4.1 关于 Nitsche/mortar 与流场-声场映射

openCFS 的 Nitsche（NitscheABInt/NitscheCoupling）用于**非协调声学子域之间
（或声学-结构）的面耦合**：在非匹配界面上用 Nitsche 惩罚弱施加势函数与法向通量的
连续性。

libPCWE 中相对应的"流场→声场映射"是**体积源投影**（pcweCoupler）：

- 旧实现：meshToMesh 的归一化体积加权平均（每个目标单元内权重和为 1），当目标
  单元只被源区部分覆盖时会**过积分**（coupledCavity 实测声学积分 = 2× 流动积分，
  需全局缩放修正）；
- 新实现（2026-12-08）：使用 meshToMesh 的**原始重叠体积**并除以**目标单元体积**：

    S_T = (1/V_T) * sum_i V_iT S_i

  从而每个目标单元满足 V_T S_T = ∫_{T∩source} S dV（**局部守恒**）；T10 实测
  scale = 1、flow = acoustic = 0.104012，不再需要全局校正。

真正的 Nitsche/mortar **面**耦合在 libPCWE 中暂不需要：声学域是单一贴体网格；
若将来把声学域拆分为非协调子域（或与流动域在面上非匹配），再补面 Nitsche。

## 5. 差距与后续方向

libPCWE 已覆盖 openCFS 声学能力的主要部分；仍缺 4 项研究级能力（均已在 §5.1 记录失败路径）：

1. **CFS-PML**：三种实现变体分别出现退出崩溃、量纲错误与段错误；
2. **Nitsche/mortar 守恒界面**：体积源局部守恒投影已实现（T10）；**面** Nitsche 未实现（libPCWE 为单一贴体声学网格、无面界面）；
3. **高阶/色散优化**：未开始（openCFS 以谱元/SFEM 取胜）；
4. **Lighthill 张量源**：推导与计划已完成（[lighthill-source-derivation-2026-12-08.md](lighthill-source-derivation-2026-12-08.md)）；双散度是压力方程源（Pa/m²），势源为 (1/rho0)∫q dt 或 -i q/(ω rho0)，待按 Phase B-D 实施。

另有 openCFS 具备而 libPCWE 未覆盖的工程能力：TDEF（时域阻抗）、曲线坐标 PML、
混合/分裂 PDE 形式、旋转域声学等，可作为后续参考。

## 6. 复现方式

libPCWE（本机）：

```sh
source /home/ubuntu/programs/OpenFOAM-v2412/etc/bashrc
cd /home/ubuntu/programs/libPCWE && ./Allwmake
./tests/runPcweTests.sh          # T1-T21
```

openCFS（本机快照，未构建）：

```sh
cd /home/ubuntu/programs/cfs-2026S
# cmake 构建后运行 Testsuite/TESTSUIT/Singlefield/Acoustics（64 个算例）
```

## 7. 结论

- libPCWE `dev` 在 2026-12-08 已把 P0–P2 路线中可工程化的条目全部落地，并建立了
  T1–T21 + 6 项独立慢测的可重复验证；
- 与 openCFS 26.05 相比，主要差距集中在 **CFS-PML、Nitsche 界面、高阶/色散、Lighthill 源**
  四项研究级能力，以及 TDEF/曲线 PML/旋转域等工程能力；
- openCFS 侧的结论基于本地 26.05 快照的源码与算例清单；若上游 dev 分支有更新，
  本文的 openCFS 列需按新版本复核。
