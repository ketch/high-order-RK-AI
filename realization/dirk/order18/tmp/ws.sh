#!/bin/bash
# helper on the laptop: sync programs to the workstation; host taken from the environment variable WS
rsync -a --exclude 'logs_ws' --exclude 'zeros_ws' "$(dirname "$0")/../" "$WS:rk_dirk18/"
