#!/bin/bash
# look11.sh PREFIX...: short state of the searches logs/PREFIX*.log (popu.jl, popw.jl, rsw.jl), zeros, later steps and tests
for t in "$@"; do for f in logs/${t}*.log; do l=$(grep "^pools" $f | tail -n 1 | sed -E 's/ok.tries from.*best/best/; s/, lm ok/\n     lm ok/'); [ -n "$l" ] && echo "$(basename $f .log): $l"; grep "^zero\|^degen" $f | sed -E 's/ v \[[^]]*\]//' | head -n 2 | cut -c1-220; done; done
wc -l data/*.zeros.jsonl 2>/dev/null | grep -v total; for f in logs/*.build.log logs/forest_*.log; do [ -e $f ] && echo "$(basename $f): $(tail -n 1 $f | cut -c1-60) ... $(tail -n 1 $f | tail -c 40)"; done; exit 0
