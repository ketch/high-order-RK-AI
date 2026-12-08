#!/bin/bash
# stop.sh NAME : stops the job NAME by its PID in pids.txt, with its child processes
p=$(awk -v n="$1" '$2==n{print $1}' pids.txt | tail -1); [ -n "$p" ] || exit 1
grep -q rk_dirk21 <(readlink /proc/$p/cwd) || { echo "not running: $1"; exit 1; }
k() { for c in $(ps -o pid= --ppid $1); do k $c; done; kill -9 $1; }
k $p; echo "stopped $1 $p"
