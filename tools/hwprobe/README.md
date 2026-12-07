# hwprobe — 运行中算例的硬件/阶段耗时探针

只读工具，用于在不中断生产作业的前提下回答两个问题：
"这一步的时间花在哪" 和 "机器到底被什么占满"。

| 文件 | 用途 |
|---|---|
| `log_phase_timer.py` | 对 OpenFOAM master 日志做时间戳，按步输出 AMI / pcorr / U / p / 声学各阶段耗时 |
| `rank_cpu.py` | 每 rank CPU/墙钟（utime+stime 增量），检测主从失衡或单 rank 串行段 |
| `membw.c` | 单核/多核 triad 可用带宽（用 CLOCK_THREAD_CPUTIME 计时，抗抢占） |
| `hw_snapshot.sh` | load / THP / NUMA / 每 rank RSS / 非自愿上下文切换快照 |

```bash
python3 log_phase_timer.py /path/to/log.pimplePcweFoam 120
python3 rank_cpu.py 40
bash hw_snapshot.sh
gcc -O2 -march=native -pthread -o membw membw.c && taskset -c 48 ./membw 1 48 4
```

背景与实测结论见 [docs/performance-2026-12-07.md](../../docs/performance-2026-12-07.md)。
