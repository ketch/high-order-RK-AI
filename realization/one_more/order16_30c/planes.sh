#!/bin/bash
# planes.sh q1 q2 ...: run planes.cpp (current version: node 0 and V = <f,tf> included) for these primes, one after the other
for q in "$@"; do ./planes $q enum/planes_$q.txt; echo "exit $q $?"; done
