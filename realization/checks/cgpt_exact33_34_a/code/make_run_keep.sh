#!/bin/sh
# Makes run_keep.sh: ChatGPT's run.sh with the work folder kept ($KEEPDIR) instead of a deleted mktemp folder, and with the
# script and repository folders given explicitly (the only two changed lines). Run in $WORK, which holds the scratch copy repo/.
sed -e "s|^work=\$(mktemp -d); trap .*|work=\$KEEPDIR; mkdir -p \"\$work\"|" \
    -e "s|^here=.*|here=$PWD/repo/cgpt/exact33-34; root=$PWD/repo|" repo/cgpt/exact33-34/run.sh > run_keep.sh
