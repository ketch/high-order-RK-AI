#!/bin/bash
# route (3): reduced basis of I', then the certificate e^2 m^6 in I' on it (core 48)
cd $HOME/rk_o14branches
set -e
echo "start $(date -Is)"
/usr/bin/time -v taskset -c 48 $HOME/rk_proofcheck/sing/bin/Singular -q b1_interred.sing
test -s b1_Ip_redGB.txt
echo "interred done $(date -Is)"
/usr/bin/time -v taskset -c 48 $HOME/rk_proofcheck/sing/bin/Singular -q b1_cert_Q_red_2_6.sing
echo "end $(date -Is)"
