#!/bin/bash
# wait.sh NAME   waits until job NAME (pids.txt) has ended, then prints the end of its log
cd "$(dirname "$0")"; pid=$(awk -v n="$1" '$2==n {p=$1} END {print p}' pids.txt)
while kill -0 "$pid" 2>/dev/null; do sleep 2; done
tail -n "${2:-40}" "logs_ws/$1.log" | cut -c1-1200
