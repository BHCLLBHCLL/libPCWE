# config/ — dm2 生产算例的优化配置（参考副本）

来源：2026-12-07 对运行中实例的实测剖析（见 `docs/performance-2026-12-07.md`）。
这些文件是**下一次重启**的候选配置；**正在运行的作业仍使用算例目录下的
`system/fvSolution` 与 `Allrun`**，本目录不改变在跑的计算。

| 文件 | 用途 |
|---|---|
| `fvSolution.opt` | 建议的 fvSolution，改动处标 `OPT`（pcorr relTol 0.3/maxIter 4、pFinal relTol 0.05、nCorrectors 1、GAMG coarsest 2000 + DIC、correctPhiEvery 4） |
| `Allrun.pinned` | 一作业一 socket、24 ranks 绑核启动脚本（`numactl` + `--bind-to core --map-by ppr:24:socket`） |

## 用法

```bash
cd <case>
cp system/fvSolution system/fvSolution.bak
cp config/fvSolution.opt system/fvSolution
# 两个作业各 24 ranks：先改 system/decomposeParDict 与
# system/acoustic/decomposeParDict 的 numberOfSubdomains 为 24，
# 重新 decomposePar -time 0.1 -force（含 -region acoustic），再：
./config/Allrun.pinned 0     # 作业 A：node0
./config/Allrun.pinned 1     # 作业 B：node1
```

## 注意事项

- `correctPhiEvery` 需要 `pimplePcweFoam.C` 的补丁（报告 §5/C2）；
  **未打补丁时该键被忽略**，行为等同每步 correctPhi，安全但没有收益。
- `nCorrectors 1`、`pcorr relTol 0.3`、`correctPhiEvery 4` 必须做 15 步 A/B，
  监控 continuity error（当前 cumulative 3e-6）与 p 残差；任一项超一个量级就回退该项。
- `Allrun.pinned` 要求两个区域都是 `numberOfSubdomains 24`，且两个作业分别绑到
  node0 / node1；两个作业同时在 96 核上各开 48 个不绑定的 rank 会损失约 1.78×。
- 预期：单作业 24 ranks ≈15 s/步；叠加本配置 ≈11 s/步（详见报告 §6）。

> 本副本位于 libPCWE：`config/` 是该求解器（`pimplePcweFoam`）的生产参考配置，
> 与库的构建配置无关。运行时探针见 `tools/hwprobe/`。
