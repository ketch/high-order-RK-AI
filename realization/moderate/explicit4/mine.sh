#!/bin/bash
# mine.sh: Julia and Python processes whose working folder is this one
for p in $(pgrep -u $USER "julia|python"); do [ "$(readlink /proc/$p/cwd)" = "$PWD" ] && echo "$p $(taskset -cp $p | sed 's/.*: //') $(ps -o time= -p $p) $(tr '\0' ' ' < /proc/$p/cmdline | sed 's/.*jlenv_ns //' | cut -c1-110)"; done
