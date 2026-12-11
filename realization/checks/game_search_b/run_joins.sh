for pr in "mac14 mac16" "mac16 mac16" "w13 mac20" "mac16 mac18" "mac18 mac18" "mac18 mac20" "mac20 mac20" "mac24 mac24"; do
  set -- $pr
  f1=data/$1.json; f2=data/$2.json
  [ -f $f1 ] || f1=data/$1_B60.json
  venv/bin/python join_b.py $f1 $f2
done
