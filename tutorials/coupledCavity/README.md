# coupledCavity — 流场与声场同进程耦合

演示 **pimplePcweFoam**：每个流场时间步之后，用**刚刚算出的**流场（p、U）计算 PCWE 源，
映射到独立的声学网格并推进声场；不读取任何外部 CFD 结果。

## 结构

| 路径 | 内容 |
|------|------|
| `0/U`, `0/p` | 流场（cavity，2000 单元）|
| `0/acoustic/psia` | 声学区域初场 |
| `constant/acoustic/pcweProperties` | c0、观察点、监测间隔 |
| `system/acoustic/*` | 声学区域的网格/格式/求解器设置 |
| `system/controlDict` | 含 `pcweInSitu` 块（pField/uField/acousticRegion/mapInterval）|

## 运行

```sh
./Allrun
```

## 验证要点

- 日志出现 `pcweCoupler: creating acoustic region "acoustic"`；
- `postProcessing/pcweMonitor/monitor.dat` 中 `maxPa` 非零（cavity 的压力脉动驱动）；
- `acousticData/mic1-time.dat` 按步写出（波到达前为极小值，属正常）；
- 声学 Courant 数必须 ≤ `maxAcousticCo`，否则求解器会报错并提示所需时间步。

## 时间步约束

声学网格 20 mm、c0=343 → Δt ≤ 0.4·0.02/343 ≈ 2.3e-5 s。
本例用 Δt = 1e-5 s（声学 Co ≈ 0.17）。
