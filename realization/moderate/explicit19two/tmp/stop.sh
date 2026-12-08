#!/bin/bash
# stop.sh NAME: stop a job of launch.sh by the PID recorded in pids.txt
cd "$(dirname "$0")/.."; p=$(awk -v n="$1" '$2==n{q=$1} END{print q}' pids.txt); [ -n "$p" ] && kill "$p"; echo "stopped $1 ($p)"
