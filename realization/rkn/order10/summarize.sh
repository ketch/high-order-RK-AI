#!/bin/bash
# one line per search log: tag, starts, successes (max full residual < 1e-11 after polish), near-misses, best, time
cd ~/rk_rkn_o10
for f in "$@"; do
  head=$(/usr/bin/grep -m1 "^p=" $f | sed 's/ jacobian.*//')
  done_=$(/usr/bin/grep "^DONE" $f)
  last=$(/usr/bin/grep "^start" $f | tail -1)
  echo "$f | $head | SUCC $(/usr/bin/grep -c ^SUCCESS $f) NEAR $(/usr/bin/grep -c ^NEAR $f) cand(<1e-8) $(/usr/bin/grep -c "^NEAR.*maxres [0-9.]*e-(09|1[01])" -E $f) | ${done_:-running: $last}"
done
