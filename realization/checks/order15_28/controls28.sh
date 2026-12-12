# all controls, one after the other (one core, each step < 1 minute)
M=../../../search/solutions/s28_p15_realization_first.txt
for c in shift const moment dependent; do python3 certify28.py $M control $c | sed -n '/CONTROL/,$p'; done
for c in EQ11 EQ12 EQ13 r2 x8/c x10/c thetaL EQ0 EQ1 EQ4 EQ7 EQ10 w3; do
  python3 certify28.py $M control $c | grep -E 'CONTROL|Krawczyk|distance|certified nonzero'; f=tmp/tab_$(echo $c | tr / _).pkl; python3 trees28.py $f; rm $f
done
python3 trees28.py tmp/tab_cert.pkl change 13 9
python3 trees28.py tmp/tab_cert.pkl change 28 27
