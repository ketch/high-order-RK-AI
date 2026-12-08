#!/bin/bash
# sync.sh HOST: copy the programs to the folder rk_order16_31 on the workstation
rsync -a --exclude __pycache__ --exclude methods --exclude tmp ./ "${1}:rk_order16_31/"
