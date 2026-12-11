# Item 4: three counts by hand (rules of recipe_enum NOTES Section 1; checker B)

Rules used (Section 1, with the conventions of `count5.py` / `recipes.py` where Section 1 is silent, marked *):
- a stage of order H has p = u_H - 2u_(H-1) + u_(H-2) parameters (u: values before the stage) and lowers u_j by one for
  j <= H (not below 0);
- after a seed of order q and its endpoint: u_j = 2j-1-q for q/2 < j <= q, 0 below (E4 Sec. 1);
- * after the 15-stage openings: u_7, u_8, u_9 = 2, 5, 8 (Section 1) and u_j = j for j >= 10 (`recipes.py`, `second_parts`);
- first-part surplus = sum p - quadratic conditions - (w1(w1+1)/2 - w1 - l1(l1+1)/2), w1 = u_K, l1 = u_(K-1) before the marks;
- second-part S = sum p + 2 + I - (w2 + w2(w2+1)/2 - l2(l2+1)/2), visible = S - triples - 1; * a triple is a first stage of a
  new level H with u_(H-2) = 1 (`second_parts`, `ntr`);
- bounds: w1 <= (K-2)/2, w1 <= K - q/2, e <= K+1, w2 <= I-1, 2 w2 <= K+1, I = K - w1, p = K + e + 3, total = X1 + K + R0.

## Second part TEPt (open15, e = 14), used by 115 and 122

| level | stages | p of each stage | triples | u after the level (u_(H-2), u_(H-1), u_H) |
|---|---|---|---|---|
| 8 | 1 | 1 | | (-, 1, 4) |
| 9 | 3 | 1, 1, 2 | 1 (u_7 = 1) | (0, 1, 5) |
| 10 | 4 | 1, 1, 2, 3 | 1 (u_8 = 1) | (0, 1, 6) |
| 11 | 4 | 0, 0, 1, 2 (T) | 1 (u_9 = 1) | (0, 2, 7) |
| 12 | 5 | 0, 0, 0, 1, 2 (E: u_10 = 2, 12 <= 12 < 14) | | (0, 2, 7) |
| 13 | 6 | 1, 1, 1, 2, 3, 4 (P) | | (0, 1, 7) |
| 14 | 7 | 1, 1, 2, 3, 4, 5, 6 (t) | 1 (u_12 = 1) | (0, 0, 7) |

R0 = 15 + 30 = 45; parameters 1+4+7+3+3+12+22 = 52; 4 triples; w2 = u_14 = 7, l2 = u_13 = 0; end conditions u_12 = 0, l2 <= 1 hold.
With I = 9: S = 52 + 2 + 9 - (7 + 28) = 28, visible 28 - 4 - 1 = **23** (Section 3 table: 23; `enum2_all.log` gives 22 for I = 8). Word: TEPt.

## Order 32 with 115 = 55 + 15 + 45 (K = 15, e = 14, I = 9)

(a) First part from s39_p18 (q = 18, 39 stages; v = 9, so no quadratic conditions below order 18): start u_10..u_15 = 1, 3, 5, 7, 9, 11.
Levels 11 (1 stage), 12 (2), 13 (3), 14 (4), 15 (5): p = 1 | 1, 2 | 1, 2, 3 | 1, 2, 3, 4 | 1, 2, 3, 4, 5, total 35; at the end u_14 = 0,
u_15 = 6. X1 = 39 + 1 + 15 = 55, w1 = 6, l1 = 0, surplus 35 - (21 - 6) = **20** (`enum2_all.log`: 20). Bounds: 2w1 = 12 <= 13 and
w1 = 6 <= K - q/2 = 6 (equality).
(b) First part from s32_p16 (q = 16, v = 7, a = 1, b = 3; 1 condition per row of order 14, 1 + 3 = 4 per row of order 15): start
u_9..u_15 = 1, 3, ..., 13; levels 10 (1), 11 (2), 12 (3), 13 (4), 14 (5), 15 (7): p sums 1, 3, 6, 10, 15, 1+...+7 = 28, total 63;
quadratic conditions 5*1 + 7*4 = **33**; w1 = 6, l1 = 0; surplus 63 - 33 - 15 = **15**; X1 = 32 + 1 + 22 = 55 (Section 3: 15 and 33).
Total 55 + 15 + 45 = 115, p = 15 + 14 + 3 = 32; w2 = 7 <= I-1 = 8, 2w2 = 14 <= 16, e = 14 <= 16. **Holds.**

## Order 33 with 122 = 61 + 16 + 45 (K = 16, e = 14, I = 9)

First part from s39_p18: start u_10..u_16 = 1, 3, ..., 13; levels 11..15 as in (a) (35 parameters), then six stages of order 16 with
p = 1, 2, 3, 4, 5, 6 (21), ending with u_15 = 0, u_16 = 7. X1 = 40 + 21 = 61, w1 = 7, surplus 56 - (28 - 7) = **35**
(`enum2_all.log`, 127 = 61+16+50 line: 35). Bounds: 2w1 = 14 <= K-2 = 14 and w1 = 7 <= K - q/2 = 7 (both equalities).
I = 16 - 7 = 9; TEPt as above, visible 23; w2 = 7 <= 8, 14 <= 17, e = 14 <= 17. Total 61 + 16 + 45 = 122, p = 16 + 14 + 3 = 33. **Holds.**

## Order 40 with 174 = 75 + 18 + 81 (K = 18, e = 19, I = 10)

First part from s43_p19 (q = 19; profiles 1, 3, 1 from h^9 on; rule 9.2: a row of order 18 has 1 condition (t1 t1), order 19 has
1 + 3 = 4): start u_11..u_18 = 2, 4, ..., 16 (u_10 = 0).

| level | stages | p | u_(H-1), u_H after |
|---|---|---|---|
| 11 | 1 | 2 | 0, 1 |
| 12 | 2 | 2, 3 | 0, 2 |
| 13 | 2 | 2, 3 | 0, 4 |
| 14 | 3 | 0 (pencil: u_13 = 4, u_12 = 0), 1, 2 | 1, 5 |
| 15 | 4 | 1, 1, 2, 3 | 1, 6 |
| 16 | 5 | 1, 1, 2, 3, 4 | 1, 7 |
| 17 | 6 | 1, 1, 2, 3, 4, 5 | 1, 8 |
| 18 | 8 | 1, 1, 2, 3, 4, 5, 6, 7 | 0, 8 |

Parameters 2 + 5 + 5 + 3 + 7 + 11 + 16 + 29 = 78; quadratic conditions 8 rows of order 18 x 1 = **8**; w1 = u_18 = 8, l1 = u_17 = 0;
surplus 78 - 8 - (36 - 8) = **42**. X1 = 43 + 1 + 31 = 75. Bounds: 2w1 = 16 <= 16, 2w1 = 16 <= 2K - q = 17.

Second part TEPEPEPEp (open15, e = 19), orders 8^1 9^3 10^4 11^4 12^5 13^5 14^6 15^6 16^7 17^7 18^8 19^10 (66 stages, R0 = 81):
parameters by level 1, 4, 7, 3, 3 (levels 8-12 as in TEPt), then 13: 1,1,1,2,3 (8); 14: 0,0,0,1,2,3 (6, E); 15: 1,1,1,2,3,4 (12, P);
16: 0,0,0,1,2,3,4 (10, E); 17: 1,1,1,2,3,4,5 (17, P); 18: 0,0,0,1,2,3,4,5 (15, E); 19: 1,1,1,2,...,8 (38, p); total **124**;
triples 3 (levels 9, 10, 11); end u_17 = 0, u_18 = 0 (l2 = 0), w2 = u_19 = 9.
S = 124 + 2 + 10 - (9 + 45) = 82, visible 82 - 3 - 1 = **78** (log: 78). Bounds: w2 = 9 <= I-1 = 9, 2w2 = 18 <= 19, e = 19 <= 19
(three equalities). Total 75 + 18 + 81 = 174, p = 18 + 19 + 3 = 40. **Holds** (the first part needs a pencil stage at level 14).
