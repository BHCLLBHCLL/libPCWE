# 生产算例硬件利用率刷新（2026-12-08）

> 独立章节。不改写、不并入 `docs/performance-2026-12-07.md` 与 `PCWE_DEV.md` §0–§17。
> 对象：`openfoam_laptop_thermal_transient_noise_poly_pcwe_dm2`
> 求解器：`pimplePcweFoam`（本仓库）+ OpenFOAM-v2412
> 采样：2026-12-07 23:29–23:40（UTC+8），作业未中断
> 主机：2 × AMD EPYC 7R32，96 核，SMT 关闭，2 NUMA（距离 32），123 GB

本章只记录这一次采样。`perf_event_paranoid=4` 且无 sudo，读不到内存控制器计数器。带宽来自绑核 triad（每元素按读 a、读 b、写 c 共 24 字节计），流量模型按网格规模估算，文中标明。

---

## 0. 结论

| # | 结论 | 本次依据 |
|---|------|----------|
| 1 | 核约 99% user，内存带宽仍是低利用率。8 个已占用核上的 triad 还能拿到 **41.4 GB/s**；求解器自身流量估算为每 rank 约 0.05–0.1 GB/s | 绑核 triad + 网格规模估算 |
| 2 | 最近 80 步平均 **27.1 s**。`Time=0.12570139`（第 3700 步）为 **108.7 s**，对应 `mapInterval 50` | `ExecutionTime` 增量 |
| 3 | 剩余约 10650 步，按 27.1 s 计约 **80 h**（当时 `Time=0.126`） | 日志 |
| 4 | 每个 AMI 界面只落在约 12 个 rank 上，最重 **47114** 面，是 48 rank 平均值的 5.7 倍 | `processor*/constant/polyMesh/boundary` |
| 5 | 内部面里 owner/neighbour 落在同一 64 B 缓存行的只有 **15–19%**，平均距离 2000–2600 个单元 | `owner`/`neighbour` |
| 6 | 热点库按 `-O3` 编译，默认 ISA 只有 SSE2，没有 AVX | `gcc -dM` 与 `wmake/rules/linux64Gcc/c++Opt` |
| 7 | `AnonHugePages=0`，两节点页表合计约 **960 MB** | node meminfo |
| 8 | 两个 48 rank 作业都是 `--bind-to none`，本算例 rank 在 8 s 内多数换核，非自愿切换 35–101 次/秒 | `/proc` |

预期加速是分量外推，须用 15 步 A/B 再确认。调度绑核约 1.7×（24 rank 单独运行的 15 s/步来自同日较早标定，本章未复测）。叠上 `correctPhi` 降频、光滑器与 AMI 重建治理后，约 3–6×。

---

## 1. 运行状态

| 项 | 值 |
|---|---|
| 本算例 | `mpirun -np 48 --bind-to none pimplePcweFoam -parallel`，48 rank |
| 同机另一作业 | `..._poly_pcwe_dt2`，同样 48 rank、同样不绑核 |
| 负载 | load ≈ 99.6；1 秒 `vmstat` 为 98% user、2% sys、0 idle |
| 交换区 | 8 GB 已满；采样时 `si=so=0` |
| Δt | 6.9444445e-6 s |
| 转动 | `omega 628.318530717959` rad/s，每步正好 **0.25°** |
| 进度 | `Time=0.12601389`，约第 3746 / 14400 步 |
| 连续性 | `pcorr` 后 `sum local ≈ 1.5e-9`，累计 `3.14e-6` |
| Courant | 平均 `1.97e-4`，最大约 16.5 |

日志阶段序列未变：每步两次 `AMI: Creating AMI`（397619 与 398156 面，`faceAreaWeightAMI`），`pcorr` 4 次 GAMG（残差从 1 到约 0.096），`U` 各 2 次 Gauss-Seidel，`p` 为 1 次加 4 次 GAMG。

本轮用 `tools/hwprobe/log_phase_timer.py` 跟踪 50 s，只收到 23 行、跨度 27.6 s，没有盖住完整一步的 `ExecutionTime`，因此**没有重切各阶段墙钟**。阶段占比仍以 2026-12-07 较早那次时间戳为准，本章不复述。

---

## 2. 带宽与缓存

### 2.1 绑核 triad

探针把线程钉在指定核上，用 `CLOCK_THREAD_CPUTIME` 计时。这些核上同时有求解器 rank（SMT 关闭，分时共享）。

| 钉核 | 每核 | 合计 |
|---|---:|---:|
| 核 10 × 1 | 3.67 GB/s | 3.67 GB/s |
| 核 70 × 1 | 3.99 GB/s | 3.99 GB/s |
| 核 64–71 × 8 | 5.18 GB/s | **41.4 GB/s** |

双路 Rome、8 通道 DDR4-3200 的名义峰值约 410 GB/s。本机只有 123 GB，通道数可能更少。满载时 8 个核仍能拿出 41 GB/s，说明内存控制器没有被这 96 个 rank 喂满。

求解器流量是估算：每 rank 约 85 万内部面、每步约 9 次压力 V 循环，细层矩阵与场大约 1–2 GB/步。摊到 27 s 为 **0.05–0.1 GB/s/rank**，两个作业合计大约数 GB/s 到十来 GB/s。核显示忙碌，是间接寻址的读-改-写把指令流水线堵住了。

### 2.2 网格编号

三个 rank 的内部面：

| rank | 内部面 | 同一 64 B 行 | `\|owner−neighbour\|` 平均 | `\|d\|>1024` |
|---:|---:|---:|---:|---:|
| 0 | 850912 | 15.3% | 2441 | 8.4% |
| 30 | 828659 | 18.1% | 1994 | 7.8% |
| 47 | 810030 | 19.1% | 2568 | 8.2% |

Zen 2 每核 L2 为 512 KB，一个 CCX 的 16 MB L3 由 4 核共享。细层 `psi`、`bPrime`、对角元是数 MB，再叠加按面顺序流过的 `upper`/`lower`（约 14 MB），散写会落到 DRAM，且下一次地址依赖上一次结果。

### 2.3 页与调度

| 项 | 值 |
|---|---|
| THP | `madvise`；node0/node1 的 `AnonHugePages` 都是 0 |
| 页表 | node0 364 MB + node1 597 MB |
| 单 rank 示例 | RSS 约 750 MB，其中 node0 620 MB、node1 117 MB；`Cpus_allowed` 为 0–95；`AnonHugePages=0` |
| 8 s 采样 | 本算例 6 个 rank 的 CPU 为 86–98%；5 个换了核；非自愿切换 35–101 次/秒 |
| wchan | 10 次 × 48 rank 全部为 0（用户态运行，含 MPI 忙等的可能） |

仓库里的 `tools/hwprobe/membw.c` 把线程钉在 `0..nt-1`，`c0` 只打印不使用，`taskset` 会被盖掉。本次数字来自单独的绑核探针，不用那个可执行文件的打印核号。

### 2.4 指令集

`gcc -dM -E` 只有 `__SSE2__`，没有 AVX。OpenFOAM `wmake/rules/linux64Gcc/c++Opt` 为 `-O3`。求解器二进制的 `.comment` 为 GCC 15.2.0。`libOpenFOAM.so` / `libfiniteVolume.so` 里的 VEX 前缀密度很低，与“默认不发 AVX”一致。

---

## 3. AMI 面的分布

由各 rank 的 `boundary` 读出，与日志中的全局面数一致。

| patch | 总面 | 有面的 rank | 最大 | 最大 / 48 rank 平均 |
|---|---:|---:|---:|---:|
| ami_rotation1_air_domain | 397619 | 12 | 37351 | 4.5× |
| ami_air_domain_rotation1 | 397619 | 12 | 45671 | 5.5× |
| ami_rotation2_air_domain | 398156 | 12 | 35349 | 4.3× |
| ami_air_domain_rotation2 | 398156 | 11 | 47114 | 5.7× |

没有一个 rank 同时碰到两个风扇。最重的 8 个 rank 为 30、47、44、29、35、7、26、27（29002–47114 面）；rank 24 为 0，rank 36 为 66。集合操作的墙钟由最重 rank 决定。

分解是 `method scotch`、`numberOfSubdomains 48`，没有把同一角向扇区两侧的 AMI 面放在一起。`AMIMethod` 为 `faceAreaWeightAMI`，`restartUncoveredSourceFace 1`。

---

## 4. 代码位置与修改

下列改动都还没做。验收：continuity error 保持在 `1e-8` 量级，AMI 权重和的 min/max 不差于当前的约 0.97–1.03，传声器目标频段偏差小于约 2 dB。

### 4.1 刚体旋转不要每步重建 AMI

`cyclicAMIPolyPatch::initMovePoints` 在 `createAMIFaces_==false` 时无条件 `AMIPtr_->upToDate(false)`（OpenFOAM-v2412 `cyclicAMIPolyPatch.C` 约 537–540 行）。下一步 `faceAreaWeightAMI::calcAddressing` 对全部面做推进波前，面与面之间有依赖，几乎不吃带宽。

- 短期：patch 字典增加 `amiRebuildInterval`。未到间隔就保持 `upToDate(true)`。每步 0.25°，间隔 4 即 1°。
- 算法：柱坐标 `(θ, z)` 分箱，源面只与转角偏移后的相邻箱做三角裁剪，按面并行。再把每个约 15° 扇区两侧的 AMI 面分给同一 rank，避免按整个 patch 的 AABB 收集对面。

### 4.2 `correctPhi` 降频

`applications/solvers/pimplePcweFoam/pimplePcweFoam.C` 约 123–134 行：`mesh.changing()` 每步为真，于是每步 `#include "correctPhi.H"`。日志里 `pcorr` 只把残差从 1 收到约 0.1，随后的 `p` 会再投影。

增加 `correctPhiEvery`（建议 4–10），或把 `"pcorr.*"` 的 `maxIter` 改为 1、`relTol` 改为 0.3。刚体旋转区也可以用 `ω × r` 直接写 `meshPhi`，只对解析通量做轻量修正。

### 4.3 光滑器与编号

`DICGaussSeidelSmoother.C` 约 90–91 行每个扫描先 `dicSmoother_.smooth` 再 `gsSmoother_.smooth`。卡住流水线的是 `GaussSeidelSmoother.C` 约 166–169 行对 `bPrimePtr[uPtr[facei]]` 的间接读-改-写。

- 对每个 `processor*` 做 `renumberMesh`，方法 `CuthillMcKee`，把平均单元距离从约 2500 降到能放进 L2 的带宽。
- `fvSolution` 的光滑器改为 `DIC`；`nCellsInCoarsestLevel` 从 200 提到 2000–8000。
- 若还要提高存储级并行度：按面着色后写 `bPrime`，或改成 Jacobi 形态（残差写入独立数组，再 `psi += rA`）。当前压力方程 1–4 次 V 循环就收敛，多一两次迭代仍可能比依赖链快。

### 4.4 声学映射与子循环

`src/libPCWE/pcweCoupler/pcweCoupler.C` 约 185–201 行，`mapInterval` 到期时用 `imCellVolumeWeight` 重建 `meshToMesh`。本次 108.7 s 的那一步就是第 3700 步。声源是光滑标量，可改为 `imCellPoint`；刚体运动也可以按 `ωΔt` 更新已有映射，而不是重做多面体裁剪。

声学 Δt 由 6 mm 网格、CFL 0.4 决定。在 `execute()` 里对 `solver_->advance()` 做 2 次子循环，流动 Δt 加倍，则 AMI、`pcorr`、压力和动量的步数减半。最大 Courant 数会到 30 左右；那些单元现在已经欠解析。改完对比 `acousticData/mic_*-time.dat`。

### 4.5 编译与大页

把 `c++OPT` 改为 `-O3 -march=znver2`，重编 `libOpenFOAM`、`libfiniteVolume`、`libmeshTools` 和 `libPCWE`。间接寻址的 Gauss-Seidel 受益有限；编号收紧之后的流式循环（系数装配、`fvc::grad`、`fvc::laplacian`、声学 leapfrog）能用上 AVX2/FMA。

无 root 时，对大于 2 MB 的场分配调用 `madvise(MADV_HUGEPAGE)`。

### 4.6 调度

每个作业 24 rank，`numactl --cpunodebind --membind` 加 `mpirun --bind-to core`。这是运行方式，不是本库补丁。代码改动要在绑核之后的窗口里看，否则仍被两个不绑核作业的互相抢占盖住。

---

## 5. 预期（外推，未 A/B）

| 组合 | 大约步时 | 剩余墙钟 |
|---|---:|---:|
| 现状 | 27 s | ~80 h |
| 每作业 24 rank、按 socket 绑定 | ~15 s（同日较早标定，本章未复测） | ~45 h |
| 再加 `pcorr` 降频、`nCorrectors 1`、`DIC`、粗层加大 | ~10–12 s | ~30 h |
| 再加 AMI 每 4 步重建或 `(θ,z)` 分箱 | ~6–8 s | ~20 h |
| 再加声学子循环（流动步长 ×2）或 12 mm 声学网格 | 步数减半 | ~10 h |

---

## 6. 复现

```bash
# 最近步时（只读日志）
python3 - << 'PY'
# 取 log.pimplePcweFoam 末尾 ExecutionTime 差分
PY

# 绑核 triad：线程必须钉在 c0+id，不能只用 taskset
# （tools/hwprobe/membw.c 的 c0 目前不参与亲和性）

# AMI 面分布
# 解析 processor*/constant/polyMesh/boundary 中四个 ami_* 的 nFaces

# 编号局部性
# processorN/constant/polyMesh/owner 与 neighbour 为 binary labelList
# arch "LSB;label=32;scalar=64"
```

15 步 A/B：同一时段、绑核之后，逐项打开 §4，记录 s/步、continuity error、AMI 权重和，并用传声器与 FWH 做 1/3 倍频程对比。
