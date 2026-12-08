#!/bin/bash
# sync.sh HOST: copy the programs to the folder rk_order16 on the workstation
rsync -a --exclude logs --exclude __pycache__ --exclude tmp ./ "${1}:rk_order16/"
