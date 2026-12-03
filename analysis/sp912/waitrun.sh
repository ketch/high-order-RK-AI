#!/bin/bash
# usage: waitrun.sh pid command...   (waits for pid to exit, then runs the command)
pid=$1; shift
while kill -0 $pid 2>/dev/null; do sleep 10; done
"$@"
