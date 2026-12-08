#!/bin/bash
# look9.sh TAG...: last line of the searches of piped.sh, later steps, tests (run on the workstation, in the folder)
for t in "$@"; do for f in logs/${t}*.search.log; do echo "$(basename $f .search.log): $(tail -n 1 $f | cut -c1-200)"; done; done
for t in "$@"; do grep -H "^zero\|^complex\|rror" logs/$t*.search.log | sed -E 's/^logs.//; s/x \[[^]]*\];//' | cut -c1-260; for f in logs/$t*.hp?.log logs/$t*.build.log; do [ -e $f ] && echo "$(basename $f): $(tail -n 1 $f | cut -c1-200)"; done
for f in logs/series_erk*_$t*.log; do [ -e $f ] && { m=$(basename $f .log); echo "== ${m#series_}"; python3 summ6.py ${m#series_}; }; done; done; exit 0
