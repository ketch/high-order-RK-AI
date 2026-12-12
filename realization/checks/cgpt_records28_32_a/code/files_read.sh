#!/bin/sh
# Lists the repository files read by run.sh (strace of the keep variant; both run.sh scripts). Run in WORK after make_keep.sh.
W=$PWD; export WORK=$W; . $W/code/env.sh
for d in certify-records-28-32 exact33-34; do
  rm -rf $W/keep_strace_$d
  KEEPDIR=$W/keep_strace_$d strace -f -qq -e trace=openat,execve -o $W/logs/strace_$d.txt sh $W/repo/cgpt/$d/run_keep.sh > $W/logs/strace_run_$d.log 2>&1
  echo "$d exit $?"
done
cat $W/logs/strace_*.txt | /usr/bin/grep -v ENOENT | /usr/bin/grep -o -E "openat\(AT_FDCWD, \"[^\"]*\"" | sed -e 's/^openat(AT_FDCWD, "//' -e 's/"$//' \
  | sed "s|^$W/repo/||" | /usr/bin/grep -E "^(cgpt|realization|search)/" | /usr/bin/grep -v -E "__pycache__|/$" | sort -u > $W/logs/files_read.txt
wc -l $W/logs/files_read.txt
