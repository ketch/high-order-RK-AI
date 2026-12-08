#!/bin/bash
# look10.sh PREFIX...: short state of the searches logs/PREFIX*.log (pools, smallest residuals, zeros), zeros found, later steps and tests (run on the workstation, in the folder)
for t in "$@"; do for f in logs/${t}*.log; do l=$(tail -n 1 $f); case "$l" in pools*) echo "$(basename $f .log): $(echo "$l" | sed -E 's/ok.tries.*best/best/; s/tries.*best/best/; s/seconds.*zeros/zeros/')";; esac; done; done
ls data/*.zeros.jsonl 2>/dev/null | while read -r z; do echo "$z $(wc -l < $z)"; done
for f in logs/*.hp?.log logs/*.build.log logs/series_*.log logs/forest_*.log; do [ -e $f ] && echo "$(basename $f): $(tail -n 1 $f | cut -c1-200)"; done; exit 0
