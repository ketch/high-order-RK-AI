#!/bin/bash
# Laptop build: at most 2 threads. Prints only errors/warnings from this project.
cd "$(dirname "$0")"
export PATH=$HOME/.elan/bin:$PATH
LEAN_NUM_THREADS=2 lake build 2>&1 | grep -v "module system" | grep -v "^⚠\|^✔\|^trace:" 
