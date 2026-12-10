#!/bin/bash
# st.sh: short state of the searches of rk_explicit32
cd ~/rk_explicit32; date +%H:%M
for f in logs/T32*.log logs/U32*.log logs/V32*.log logs/[WXY]3*.log; do [ -e $f ] || continue; l=$(grep "^pools" $f | tail -1); echo "$(basename $f .log): $(echo "$l" | grep -o "pools \[[^]]*\]") $(echo "$l" | grep -o "best [^,]*" ) $(echo "$l" | grep -o "zeros [0-9]*, [0-9]*")"; done
for f in logs/h16*.log; do [ -e $f ] || continue; echo "$(basename $f): $(tail -n 2 $f | cut -c1-200 | tr "\n" " ")"; done
wc -l data/*32*.zeros.jsonl data/f15*.jsonl 2>/dev/null; ls methods
