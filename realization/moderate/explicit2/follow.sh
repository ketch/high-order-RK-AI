#!/bin/bash
# Copy the output of a running job of ours whose log file was replaced: ./follow.sh PID newlog  (PID must be in pids.txt)
cd "$(dirname "$0")" || exit 1
grep -q "^$1 " pids.txt || { echo "not our job"; exit 1; }
[ -e "$2" ] && { echo "$2 exists"; exit 1; }
nohup setsid tail -n +1 -f --pid="$1" "/proc/$1/fd/1" > "$2" 2>/dev/null < /dev/null &
echo "$! follow $1 $2" | tee -a pids.txt
