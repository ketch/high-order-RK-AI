#!/bin/sh
# patterns II: make and verify the 12 certificates (about 3 minutes)
for c in 0 1 2 3 4 5 6 7 8 9 10 11; do python3 search.py II$c && tmp/verify II$c cert_II$c.txt; done
