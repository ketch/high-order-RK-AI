import RKGen.Spec

/-!
# `Ngen p` agrees with `construction(p)` of `figures/stage_bounds.py` for `3 ≤ p ≤ 200`

Written by `lean/notes/gen/gen_ngen_table.py`, which imports `figures/stage_bounds.py` and calls its
`construction(p)`. Do not edit by hand.
-/

namespace RKGen

/-- `construction(p)` of `figures/stage_bounds.py` for `p = 3, ..., 200` (in this order). -/
def ngenTable : List ℕ := [
  3, 5, 7, 11, 16, 19, 22, 28, 35, 39, 43, 47, 53, 61, 70, 75, 80, 85, 90, 95,
  104, 114, 125, 131, 137, 143, 149, 155, 163, 169, 175, 187, 205, 212, 219, 226, 234, 241, 248, 255,
  262, 269, 276, 290, 309, 317, 325, 333, 347, 355, 363, 371, 380, 388, 396, 404, 413, 429, 446, 455,
  466, 475, 484, 493, 502, 511, 520, 529, 550, 559, 568, 577, 587, 605, 624, 634, 646, 656, 666, 676,
  687, 697, 707, 717, 727, 737, 747, 757, 767, 777, 787, 807, 840, 851, 862, 873, 885, 896, 907, 918,
  936, 947, 958, 969, 981, 992, 1003, 1014, 1027, 1038, 1049, 1071, 1094, 1106, 1118, 1130, 1143, 1155, 1167, 1179,
  1200, 1212, 1224, 1236, 1251, 1263, 1275, 1287, 1300, 1312, 1324, 1336, 1349, 1373, 1398, 1411, 1425, 1438, 1451, 1464,
  1490, 1503, 1516, 1529, 1542, 1555, 1568, 1581, 1595, 1608, 1621, 1634, 1657, 1670, 1683, 1696, 1712, 1738, 1765, 1779,
  1794, 1808, 1822, 1836, 1852, 1866, 1880, 1894, 1909, 1923, 1937, 1951, 1966, 1980, 1994, 2008, 2023, 2037, 2051, 2065,
  2079, 2093, 2107, 2135, 2164, 2179, 2194, 2209, 2247, 2262, 2277, 2292, 2308, 2323, 2338, 2353, 2370, 2385]

/-- Kernel evaluation of `Ngen` against the table. -/
theorem ngen_table : (List.range' 3 198).map Ngen = ngenTable := by decide +kernel

/-- `Ngen p` is entry `p - 3` of `ngenTable`, for `3 ≤ p ≤ 200`. -/
theorem Ngen_eq_table (p : ℕ) (h3 : 3 ≤ p) (h : p ≤ 200) : ngenTable[p - 3]? = some (Ngen p) := by
  rw [← ngen_table, List.getElem?_map, List.getElem?_range' (by omega)]
  simp only [Option.map_some]
  congr 2
  omega

end RKGen
