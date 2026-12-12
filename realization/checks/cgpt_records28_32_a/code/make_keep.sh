#!/bin/sh
# Makes keep variants of ChatGPT's two run.sh scripts: the mktemp work folder (deleted on exit) is replaced by $KEEPDIR.
# Only these lines change. Run in WORK (holding repo/).
for d in certify-records-28-32 exact33-34; do
  f=repo/cgpt/$d/run.sh
  sed -e 's|^w=$(mktemp -d)$|w=$KEEPDIR; mkdir -p "$w"|' -e "/^trap 'rm -rf \"\$w\"' EXIT$/d" \
      -e 's|^work=$(mktemp -d); trap .*|work=$KEEPDIR; mkdir -p "$work"|' $f > repo/cgpt/$d/run_keep.sh
  /usr/bin/diff $f repo/cgpt/$d/run_keep.sh
done
