# fanGraded — 分级声学网格（风扇算例）

按 PCWE_DEV.md §4.9 的决策构造的**外区粗化 + 自动向外延伸**声学网格：
先用 «BT»blockMesh«BT» 生成 2.0 m 立方粗网，再用 «BT»topoSet«BT» + «BT»refineMesh«BT» 逐级 2:1 加密。

## 网格结构

| 层级 | 盒尺寸 | 单元尺寸 | 单元数（含上层） | 覆盖对象 |
|------|--------|----------|------------------|----------|
| 基网 | 2.0 m 立方 | 25 mm | 512 000 | 远场 |
| L1 | 1.5 m 立方 | 12.5 mm | +1.51 M | 主麦克风（r=0.60 m，位于 L1） |
| L2 | 0.7 m 立方 | 6.25 mm | +1.23 M | 近场 / 声学域中部 |
| L3 | 0.32 m 立方 | 3.125 mm | +0.98 M | 风扇源区 + 近场麦克风 |

实测（«BT»checkMesh«BT»）：**4 237 568 单元**，其中 4 178 912 hex + 58 656 polyhedra（过渡层），
最大长宽比 1，最大 skewness 0.33，**Mesh OK**。

## 分辨率能力矩阵（PPW = λ/Δx）

| 频率 | λ | L3 (3.125 mm) | L2 (6.25 mm) | L1 (12.5 mm) | 基网 (25 mm) |
|------|---|---------------|--------------|--------------|--------------|
| 2 kHz (BPF) | 171 mm | 55 | 27 | 13.7 | 6.9 |
| 5 kHz | 68.6 mm | 22 | 11 | 5.5 | 2.7 |
| 10 kHz | 34.3 mm | 11 | 5.5 | 2.7 | 1.4 |
| 20 kHz | 17.2 mm | **5.5** | 2.7 | 1.4 | 0.7 |

**结论（重要）**：20 kHz 只在 L3 核心区（r ≲ 0.16 m）达到 5.5 PPW；
0.60 m 的主麦克风位于 L1（12.5 mm），只能可靠支撑到 **约 5 kHz**。
若必须在 0.6 m 处采信 20 kHz，需要 3 mm 级网格铺满 r ≤ 0.6 m，单元数约 **6×10⁷**（不可行）。
因此本网格的定位是：

- «BT»mic_noise«BT»（0.60 m，L1）：2 kHz 及谐波可靠，5 kHz 参考，10 kHz 以上仅定性；
- «BT»mic_near«BT»（0.20 m，L3）：0–20 kHz 全部 ≥5.5 PPW，用于高频谱形与 7.3 kHz 伪峰判据。

## 边界与吸收

- 六个外边界：«BT»pcweAdvective«BT»（c0 + u_n 吸收）；
- 六层 «BT»pcweSponge«BT»：厚度 0.30 m、σ_max = 4000 1/s、二次型剖面。
  σ_max/2π = 637 Hz，低于 2 kHz BPF，低频不在界面反射；按 «BT»exp(-σ_max L/(3·2c))«BT» 估算约 −5 dB。
  **单层海绵无法覆盖 0–20 kHz**（见 §4.9），PML 列入批次 D。

## 使用

«BT»«BT»«BT»sh
cd tutorials/fanGraded
./Allrun                 # blockMesh + 3 级 refineMesh + checkMesh
# 之后按需：pcweMapSources <CFD case> ; decomposePar ; pcweFoam
«BT»«BT»«BT»

«BT»system/pcweMapSourcesDict«BT» 中的时间窗（0.09–0.1）需与实际 CFD 输出一致；
求解器启动时会校验 «BT»endTime ≤ 源区间«BT»（越界报错，见附录 C.6）。

## 备注

- 过渡层产生 58 656 个 polyhedra（2:1 界面），«BT»laplacianSchemes«BT» 用 «BT»corrected«BT» 即可；
- 最细单元决定 Δt：3.125 mm、CFL 0.4 → Δt ≈ 3.6 µs；
- 20 kHz 的网格成本（4.2 M 单元）已接近本项目的机时上限，再加密需先做 PML 与性能预算。
