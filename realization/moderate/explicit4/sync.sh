#!/bin/bash
# sync.sh: copies programs and data to the folder rk_explicit4 of the workstation. WS = ssh address (set by the caller, not stored)
cd "$(dirname "$0")" && rsync -a --exclude tmp --exclude logs --exclude __pycache__ ./ "${WS}:rk_explicit4/"
