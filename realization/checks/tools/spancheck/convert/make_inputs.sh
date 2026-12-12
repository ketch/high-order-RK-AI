#!/bin/bash
# Regenerate inputs/ from the exact sources (refuses to overwrite existing files). Run from the tool folder.
# Needs mpmath (for the numerical comparisons with the decimal tableaux). About a minute on the laptop.
set -eu
R=../../../..
mkdir -p inputs
python3 convert/zhang_tower.py inputs/zhang_dirk_s11_p10_tower.txt
python3 convert/moenius_tower.py inputs/moenius_s13_p9_tower.txt
M="21904,0,-42784,0,25816,0,-5880,0,441"          # 441 theta^8 - 5880 theta^6 + 25816 theta^4 - 42784 theta^2 + 21904
TH=2.497106131498341986378449315465210517308540942346484867   # theta = sqrt(3) + sqrt((7 + 2 sqrt 7)/21)
# removed 2026-12-12 (non-record methods; see realization/cleanup/METHODS.md): the three lines below cannot be rerun: their inputs cgpt/order21/s58-p21.txt, cgpt/order21_56/s56-p21.txt, cgpt/order22/s62-p22.txt and the *-exact.json.gz archives, and their outputs inputs/cgpt_*_nf.txt, are gone
python3 convert/cgpt_json.py $R/cgpt/order21/s58-p21-exact.json.gz $M $TH $R/cgpt/order21/s58-p21.txt inputs/cgpt_s58_p21_nf.txt
python3 convert/cgpt_json.py $R/cgpt/order21_56/s56-p21-exact.json.gz $M $TH $R/cgpt/order21_56/s56-p21.txt inputs/cgpt_s56_p21_nf.txt
python3 convert/cgpt_json.py $R/cgpt/order22/s62-p22-exact.json.gz $M $TH $R/cgpt/order22/s62-p22.txt inputs/cgpt_s62_p22_nf.txt
