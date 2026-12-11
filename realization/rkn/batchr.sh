#!/bin/bash
# refine selected raw solutions, then Julia searches. args: "file1 file2 ..." then jobs as in batchj.sh
files=$1; shift
python3 refine_rkn.py methods_ws $files > logs/refine_$(date +%H%M%S).log 2>&1
exec ./batchj.sh "$@"
