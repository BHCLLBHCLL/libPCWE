#!/bin/bash
# Read-only hardware/utilisation snapshot for a running OpenFOAM job.
#   ./hw_snapshot.sh [case-substring]
SUB="${1:-openfoam_laptop_thermal}"
echo "===== date/load ====="
date; cat /proc/loadavg
echo "===== cpu ====="
nproc; grep -m1 'model name' /proc/cpuinfo
echo "===== memory ====="
free -g
echo "===== THP ====="
cat /sys/kernel/mm/transparent_hugepage/enabled
echo "===== ranks (RSS, threads, ctxt switches) ====="
for p in $(pgrep -x pimplePcweFoam); do
  cwd=$(readlink /proc/$p/cwd 2>/dev/null) || continue
  case "$cwd" in *"$SUB"*) ;; *) continue ;; esac
  echo "$p $(grep -E 'VmRSS|Threads' /proc/$p/status | tr '\n' ' ') $(grep nonvoluntary /proc/$p/status)"
done | head -6
echo "..."
echo "===== NUMA of one rank ====="
P=$(for p in $(pgrep -x pimplePcweFoam); do
      cwd=$(readlink /proc/$p/cwd 2>/dev/null) || continue
      case "$cwd" in *"$SUB"*) echo $p; break ;; esac
    done)
[ -n "$P" ] && numastat -p "$P" | tail -6
echo "===== per-rank CPU imbalance (20 s) ====="
python3 "$(dirname "$0")/rank_cpu.py" 20 "$SUB"
