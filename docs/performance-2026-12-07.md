# 生产算例性能剖析与优化建议（2026-12-07）

> 对象：`openfoam_laptop_thermal_transient_noise_poly_pcwe_dm2`
> 求解器：`pimplePcweFoam`（本仓库 `applications/solvers/pimplePcweFoam` + OpenFOAM-v2412）
> 主机：2 × AMD EPYC 7R32（96 逻辑核，SMT 关闭），2 NUMA node，123 GB
> 方法：运行中非侵入采样（/proc、日志时间戳、叠加微基准），未中断生产作业
> 关联：PCWE_DEV.md §C.16（2026-12-06 的生产运行与核数标定）
>
> 同日稍后的另一次采样写成独立章节，不修改本文：
> [performance-2026-12-08.md](performance-2026-12-08.md)（PCWE_DEV.md §18）。

本文只记录**实测**与**可执行改进**。所有"预期"数字都是按实测分量外推，
必须用 15 步 A/B 标定后才能作为承诺值。

---

## 0. 结论摘要

| # | 结论 | 实测依据 |
|---|------|----------|
| 1 | 单步 26.4 s（长期均值 27.3 s）中，**线性求解 45% + AMI 重建 27% = 72%** | 5 步日志时间戳 |
| 2 | `correctPhi` 的 pcorr 每步执行（4.9 s，19%），因为动网格每步 `mesh.changing()` | 每步日志均有 pcorr GAMG |
| 3 | `mapInterval 50` 的 `meshToMesh` 重建每 50 步一次，单次 **+87 s**（112.6 s vs 25.6 s），摊销 1.7 s/步 | `ExecutionTime` 增量 |
| 4 | FWH 仅 0.3 s/步（1.1%）——**不是瓶颈**，修正 C.16.2 中"FWH 面源积分参与 96 核负加速"的推断 | FWH 前后日志间隙 |
| 5 | **DRAM 带宽不是瓶颈**：单核 12 GB/s，本算例每 rank 有效带宽 0.1–0.3 GB/s；GAMG 是延迟/同步受限 | triad 微基准 + 迭代成本反推 |
| 6 | 两个 48-rank 作业均 `--bind-to none` 跑 96 核，争抢损失 **1.78×**（单独 48 ranks 为 14.8 s/步） | C.16.2 + 当前 26.4 s |
| 7 | 24 核即饱和（15.2 s/步），96 核负加速（17.3 s/步） | C.16.2 |
| 8 | THP 关闭（AnonHugePages=0）、830 MB/rank 跨 NUMA、线程每秒迁移约 35 次 | /proc + numastat |
| 9 | Co 均值 2e-4 / 最大 17 ⇒ 网格尺度跨度约 4000:1，压力方程条件数差 | Courant 日志 |

**预期收益**：调度+字典级（零代码）≈2.3×；加 AMI/correctPhi 治理 ≈3.5×；
若再接受 12 mm 声学网格（Δt 翻倍）≈6×。剩余 10 808 步由约 82 h 降到约 11–23 h。

---

## 1. 算例与运行参数

| 项 | 值 |
|---|---|
| 流动网格 | 186 841 cells/rank × 48 = 8.97 M，920 921 faces/rank，polyhedral |
| 声学网格 | 2.1 M cells（6 mm 均匀），43 750 cells/rank |
| 每 rank 常驻内存 | 830 MB（96 ranks 合计 79 GB） |
| Δt | 6.9444445e-6 s（声学 CFL 0.4 @ 6 mm），固定步长 |
| 湍流 | laminar（无 wallDist） |
| 分解 | scotch 48 子域（流动 + 声学各 48） |
| 启动 | `mpirun -np 48 --bind-to none pimplePcweFoam -parallel` |
| 并行作业 | 另有 `..._poly_pcwe_dt2` 48 ranks，同机运行 |

---

## 2. 硬件利用率（运行中实测）

### 2.1 CPU / 调度

- 96/96 逻辑核 ≈99.5%，load 99.7；无 cgroup 限流。
- 每 rank 40 s 窗口内 CPU 39.6 s（48 个 rank 一致，min 36.4 / max 40.0）：
  **无主从失衡**，FWH/IO 没有制造单点串行。
- 非自愿上下文切换 3.3 M 次 / 26.4 h ≈ 35 次/s/rank：线程在 96 核间持续迁移。
- `--bind-to none`：每个 rank 的 cpus_allowed = 0-95。

### 2.2 内存 / NUMA / THP

- 78/123 GB used，44 GB page cache，7 GB swap（历史，当前无换出）。
- 单 rank 例：node0 710 MB + node1 120 MB ⇒ 跨两个 NUMA node。
- THP = `madvise`，**AnonHugePages = 0**；每 rank ≈212 k 页（4 KB）。
- 线程迁移 + 跨节点内存 ⇒ 相当比例的访存是远端（node 距离 32）。

### 2.3 内存带宽（triad，叠加测量）

| 配置 | 单核 | 聚合 |
|---|---|---|
| 1 线程 | 12.0–12.3 GB/s | 12 GB/s |
| 4 线程 | 8.8 GB/s | 35 GB/s |
| 8 线程（满载下） | 5.4 GB/s | **43.5 GB/s** |

机器理论峰值 ≈410 GB/s。8 个额外线程仍能拿到 43.5 GB/s，且本算例每 rank
有效带宽只有 0.1–0.3 GB/s（GAMG 单次迭代 1.2 s，对应访存远低于带宽极限），
**说明瓶颈不是 DRAM 带宽，而是延迟/间接寻址/GAMG 层次同步/AMI 重建**。

---

## 3. 单步时间分解（5 步均值）

方法：对 master 日志做 20 ms 粒度时间戳（`tools/hwprobe/log_phase_timer.py`），
用日志行界定阶段。master 的 `ExecutionTime` 与墙钟差 <5%，不是 MPI 等待主导。

| 阶段 | 时间 (s) | 占比 | 说明 |
|---|---:|---:|---|
| **AMI 重建（2 个 patch）** | **7.07** | **26.8%** | 每 patch 398 k 面 ≈3.6 s |
| 压力方程 p（1+4 次 GAMG） | 6.9 | 26.1% | 单次 GAMG 迭代 ≈1.2 s |
| correctPhi / pcorr（4 次 GAMG） | 4.93 | 18.7% | 每步执行 |
| 动量方程 U（装配 + 2 次 GS） | 4.5 | 17.0% | Ux 装配+求解 3.7 s |
| 声学（源映射 + 显式 psia + monitor） | 1.55 | 5.9% | 2.1 M cells |
| FWH ×2 + 探针 | 0.3 | 1.1% | 两个 FWH 对象合计 |
| 其他 | 1.1 | 4.2% | |
| **合计** | **26.4** | 100% | |

另有每 50 步一次的 `meshToMesh` 重建：该步 112.6 s（正常 25.6 s），
即 +87 s，摊销 1.7 s/步（6.6%），长期均值 27.3 s/步。

---

## 4. 根因

### 4.1 AMI 每步全量重建（7.1 s，27%）

OpenFOAM-v2412 的 `cyclicAMIPolyPatch::movePoints()` 在
`createAMIFaces_==false`（默认）时执行 `AMIPtr_->upToDate(false)`；
下一次 `AMI()` 访问即调用 `resetAMI()` 全量重算权重并打印
"AMI: Creating AMI ..."。

实测每个 398 k 面 patch 需 3.6 s：按全局面数折合 9 µs/面，按 rank 0 的
局部面数（27 695）折合 130 µs/面，比"按局部面并行求交"的预期高 2 个量级。
日志虽打印 "AMI: distributed"，仍可能存在全局几何 gather、单 rank 串行段
或重复求交。C.16.2 中"96 核反而更慢"与"核数增加不减少 AMI 时间"一致。

**先做判定实验**：在 `resetAMI()` 内打印每 rank 的 `size()`、
`neighbPatch().size()` 以及 `calcAddressing` / `calcWeights` 各自耗时。

### 4.2 correctPhi 每步执行（4.9 s，19%）

`pimplePcweFoam.C` 中：

```cpp
if (pimple.firstIter() || moveMeshOuterCorrectors)
{
    mesh.controlledUpdate();
    if (mesh.changing())
    {
        if (correctPhi)
        {
            phi = mesh.Sf() & Uf();
            #include "correctPhi.H"     // 每步一次 pcorr GAMG
            fvc::makeRelative(phi, U);
        }
    }
}
```

旋转网格 ⇒ `mesh.changing()` 每步为真 ⇒ pcorr 每步 4 次 GAMG。
pcorr 只用于消除网格运动引入的散度，随后两次 p 求解还会再修正，
当前 `relTol 0.1` 明显过剩。

### 4.3 GAMG 单次迭代 1.2 s 偏高

- `nCellsInCoarsestLevel 200`：9 M cells 在 48 ranks 上约 9 层，最粗层
  200 cells / 48 ranks ≈ 4 cells/rank，粗层几乎全是通信。
- 单次迭代 1.2 s 对应有效带宽仅 ~0.2 GB/s/rank ⇒ 延迟受限
  （Gauss-Seidel 依赖链 + 间接寻址 + 每层 halo/规约）。
- 每次求解重建 hierarchy（动网格 + cache 失效）。

### 4.4 网格尺度跨度 ~4000:1

`Co mean = 1.98e-4，Co max = 17.5`（Δt=6.94e-6）。按 U≈1 / 20 m/s 估算，
主体 cell ≈3.5 cm、最小 cell ≈8 µm。后果：压力泊松方程条件数差、
`limited 0.333` 非正交修正开销放大、最小 cell 处 Co=17 实际欠解析。

### 4.5 硬件层

- 两个 48-rank 作业都未绑定：单独 48 ranks 14.8 s/步，当前 26.4 s/步 ⇒ 1.78× 损失。
- 24 核 15.2 s/步、96 核 17.3 s/步：本算例 24 ranks 已饱和。
- THP 关闭 + 跨 NUMA：830 MB/rank 的场数据 TLB/远端访存成本高。

### 4.6 FWH 不是瓶颈（修正 C.16.2）

两个 FfowcsWilliamsHawkings 对象每步采样、写 force/moment 文件，合计
0.3 s/步（1.1%）。性能工作不需要从 FWH 入手（细节见 libAcoustics 仓库
`docs/performance-fwh-2026-12-07.md`）。

---

## 5. 优化建议（按 ROI）

### A. 零代码：调度与主机层（预期 1.7×）

| 编号 | 做法 | 预期 |
|---|---|---|
| A1 | 每作业 24 ranks、绑独立 socket：`numactl --cpunodebind=N --membind=N mpirun -np 24 --bind-to core --map-by ppr:24:socket` | 26.4 → ≈15.2 s/步，释放 48 核 |
| A2 | 重新 scotch 分解 24 子域（流动+声学），首次触碰即本地 | 保证 NUMA 局部性 |
| A3 | 打开 THP（`always` 或 LD_PRELOAD + `madvise(MADV_HUGEPAGE)`） | 2–6% |
| A4 | I/O 瘦身：`writeCompression on`、只写 U/p；加大 writeInterval | 每次写 13.5 GB → ~5 GB |

### B. 字典级（下次重启，零代码，预期再 1.3–1.5×）

| 编号 | 改动 | 预期节省 |
|---|---|---|
| B1 | `pcorr relTol 0.1 → 0.3`、`maxIter 20 → 4` | 4.9 → ~1.5 s |
| B2 | `pFinal relTol 0.01 → 0.05` | 1.0–1.5 s |
| B3 | `nCorrectors 2 → 1` | 2.3 s（需验证 continuity） |
| B4 | `nCellsInCoarsestLevel 200 → 2000`；`smoother DICGaussSeidel → DIC` | 1–2 s |
| B5 | `mapInterval 50 → 200` | 摊销 1.3 s（需验证声压谱） |
| B6 | 12 mm 声学网格 + Δt 1.389e-5 | 步数减半（2×） |

### C. 代码级（收益最大）

**C1. AMI 重建治理（7.1 s → 0.2–1 s）**

1. 先做 §4.1 的判定实验；
2. 若存在全局复制/单 rank 串行段：修正为真正的局部构建；
3. 若重建确有必要：增加 `amiRebuildInterval`（每 N 步失效一次）或按累积转角
   阈值失效；本算例每步 0.25°、界面 398 k 面，每步滑移 1–2 个面，节流 2–4 步
   的误差需用 patch 权重和与连续性误差验证；
4. 兜底：若界面网格相对相邻体网格过密，降低界面面数。

**C2. correctPhi 降频（省 4.9 s 的大部分）**

```cpp
const label correctPhiEvery
(
    pimple.dict().getOrDefault<label>("correctPhiEvery", 1)
);
// ...
if (correctPhi && (runTime.timeIndex() % correctPhiEvery == 0))
{
    phi = mesh.Sf() & Uf();
    #include "correctPhi.H"
    fvc::makeRelative(phi, U);
}
```

配 `PIMPLE { correctPhiEvery 4; }`；监控 continuity error（当前 cumulative 3e-6）。

**C3. 声学源映射（`pcweCoupler.C`）**

- `imCellVolumeWeight` 做精确多面体求交，构建极贵（每 50 步 +87 s）；
  声学源是光滑标量，改 `imCellPoint`（逆距离）即可，构建快 5–10×；
- 或保留 mapper，只更新 AABB，不重建权重。

**C4. 声学 subcycle（可选 2× 杠杆）**

流动 dt 与声学 dt 解耦：流动 1.389e-5，声学每步 subcycle 2 次（显式 leapfrog
仅 1.55 s/步）。流动侧（AMI/pcorr/p/U ≈24.8 s）减半，声学侧不变。
需改 `pcweCoupler::execute()` 的调用节拍与源的时间插值，并让
`maxAcousticCo` 检查按声学 dt 执行。

### D. 算法 / 网格级

| 编号 | 做法 | 收益 |
|---|---|---|
| D1 | `checkMesh` + cell 体积极值统计，清理 8 µm 级 sliver | GAMG 收敛、允许更大 Δt、精度 |
| D2 | 12 mm 声学网格 + Δt 1.389e-5 | 2×（声学带宽降到 ~5 kHz） |
| D3 | `div(phi,U) upwind → limitedLinearV 1 / linearUpwind` | 精度（Co=17 处 upwind 抹平声源） |
| D4 | 评估 MRF/frozen rotor 替代滑动界面 | 去掉 AMI 7.1 s（改变声源，需对比） |
| D5 | 若保留微米级单元：LTS | 主体可用大 Δt，但与动网格兼容性待验证 |

---

## 6. 预期收益

以剩余 10 808 步计（正常步 26.4 s、长期均值 27.3 s ≈82 h）：

| 方案 | s/步 | 剩余时长 | 加速 |
|---|---:|---:|---:|
| 现状 | 26.4 | 82 h | 1.0× |
| A | 15.2 | 46 h | 1.7× |
| A+B | ≈11.3 | 34 h | 2.3× |
| A+B+C1 | ≈7.5 | 23 h | 3.5× |
| A+B+C1+D2（5 404 步） | ≈7.5 | **11 h** | **≈7×** |

---

## 7. 复现与验证

```bash
# 单步阶段耗时（只读 tail 生产日志）
python3 tools/hwprobe/log_phase_timer.py log.pimplePcweFoam 120

# 每 rank CPU/墙钟，检测主从失衡
python3 tools/hwprobe/rank_cpu.py 40

# 硬件快照（load/THP/NUMA/RSS/上下文切换）
bash tools/hwprobe/hw_snapshot.sh

# 可用带宽（叠加测量，勿在关键窗口跑）
gcc -O2 -march=native -pthread -o membw tools/hwprobe/membw.c
taskset -c 48 ./membw 1 48 4
taskset -c 48-55 ./membw 8 48 4
```

**15 步 A/B 验收**：同一时段连续跑，取第 5–15 步边际平均；逐项叠加 B1–B4，
记录 s/步、continuity error、p 残差；最后用 `acousticData/mic_*-time.dat`
与 FWH 做 1/3 倍频程对比（C.16.4 方法），确认目标频段偏差 <2 dB。

配套的候选配置在 [`config/`](../config/README.md)：`fvSolution.opt`（B1–B4 + C2 的
`correctPhiEvery`）与 `Allrun.pinned`（A1 的 24 ranks 绑核启动）。在补丁合入前，
`correctPhiEvery` 会被忽略，等同每步 correctPhi（安全、无收益）。

---

## 8. 与既有文档的关系

- PCWE_DEV.md §C.16.2：核数标定（24 / 48 / 96）——本文沿用其结论。
- PCWE_DEV.md §C.16.2 关于"96 核负加速归因于 AMI + FWH + 压力方程全局归约"：
  本文实测 FWH 仅 0.3 s/步，**不构成负加速主因**；AMI 与线性求解才是。
- PCWE_DEV.md §C.16.5（4–14 kHz 宽带差异）：与 D2（12 mm 声学网格）的取舍相关，
  若该频段本就存疑，12 mm 是划算的 2× 杠杆。
