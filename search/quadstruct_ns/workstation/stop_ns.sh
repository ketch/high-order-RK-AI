#!/bin/bash
# stop this session's NS-vs-MINPACK calibration: the alt_worker.sh loops, then their children
pkill -f "rk_qs/alt_worker.sh"
pkill -f "qs_ns_driver.jl geo moenius13_fix34_bfreeTrue 1001"
pkill -f "qs_search.py moenius13_fix34_bfreeTrue 4000 1001"
sleep 2
echo remaining $(ps aux | grep -E "alt_worker|qs_ns_driver.jl geo moenius13_fix34_bfreeTrue 1001|qs_search.py moenius13_fix34_bfreeTrue 4000 1001" | grep -v grep | wc -l)
