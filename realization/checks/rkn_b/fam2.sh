for pair in 1/3,1/7 1/3,2/5 1/3,3/5 1/3,2/3 1/3,5/7 1/3,9/10 1/4,1/2 1/4,3/5 1/4,3/4 1/4,4/5 1/5,4/5 1/5,1/2 2/5,3/5 1/10,9/10 3/10,7/10 1/2,3/4 1/2,7/10 1/2,1/4; do
  c2=${pair%,*}; c4=${pair#*,}; nm=$(echo f2_${c2}_${c4} | tr / _)
  taskset -c 18 python3 gen_msb.py 6 5 full 0 ms/$nm.ms fix:c1=0 fix:c5=1 fix:c2=$c2 fix:c4=$c4 rowsum bhat0 > /dev/null
  timeout 300 taskset -c 18 ~/rk_msolve/inst/bin/msolve -f ms/$nm.ms -o ms/$nm.out
  echo "c2=$c2 c4=$c4 (structure START+END, c3 free): $(head -c 30 ms/$nm.out | tr "\n" " ")"
done
