for pr in "mac20 mac18" "mac20 w13_B60" "mac18 mac16" "mac16 mac14"; do
  set -- $pr
  venv/bin/python join_b.py data/$1.json data/$2.json 1
done
