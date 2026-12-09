#!/bin/bash
ulimit -v 4194304
find $HOME -xdev \( -path $HOME/envs -o -path $HOME/.juliaup -o -path $HOME/.julia -o -path $HOME/msolve_audit -o -path "*/.lake" \) -prune -o -type f \( -name "*.ms" -o -name "*.msolve" \) -print > ms_find.txt 2>ms_find.err
wc -l ms_find.txt > ms_find.count
xargs -d "\n" nice python3 scan_ms.py < ms_find.txt > scan_ws.tsv 2> scan_ws.err
echo done > scan_done
