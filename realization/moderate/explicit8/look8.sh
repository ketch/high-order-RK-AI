#!/bin/bash
# look8.sh PATTERN...: state of the pipelines (pipek.sh): last line of the searches, zeros, later steps, tests (run on the workstation)
for p in "$@"; do for f in logs/$p*.search.log; do echo "$(basename $f .search.log): $(tail -n 1 $f | cut -c1-260)"; done; done
for p in "$@"; do
  grep -H "^zero\|^complex" logs/$p*.search.log 2>/dev/null | sed -E 's/^logs.//; s/x \[[^]]*\];//' | cut -c1-420
  for f in logs/$p*.hp?.log logs/$p*.build.log; do [ -e $f ] && echo "$(basename $f): $(tail -n 1 $f | cut -c1-220)"; done
  for f in logs/series_erk*_$p*.log; do [ -e $f ] && { m=$(basename $f .log); echo "== ${m#series_}"; python3 summ6.py ${m#series_}; }; done
done
exit 0
