# Methods cleanup: one copy of each record method (phase 1: plan only)

**Phase 2 was carried out on 2026-12-12: see Section 8 for what was done.** Sections 0-7 are the plan as written in phase 1.

Date: 2026-12-12. Agent for the realization supervisor, task: the user's instruction of 2026-12-12, "Keep only one copy of each method, and only if it has the fewest stages among known methods of a given order (this applies to our general search for ERK methods, not to parallel methods)." This is the plan: **nothing has been deleted, moved or edited.** The tree was scanned at 08:04 on 2026-12-12 (after commits `1986eb4`, which removed `tmp/` folders, and `f80dcca`); files written later are not covered. Before phase 2, rerun the scan (Section 0.3), because another session deleted files in the scanned folders while this plan was being made.

Labels: [X] exact computation; [N] numerical; [Q] quoted from a file of the project (path given); [H] my judgment.

## 0. What was done

### 0.1 Rules (from the brief)

- Records (fewest known stages at classical order p, `README.md`, `stage_bounds.md`, FINDINGS 221, 224) [Q]: p = 9..38: 13, 15, 17, 19, 22, 25, 28, 31, 35, 39, 43, 47, 52, 56, 60, 65, 71, 76, 83, 88, 94, 100, 107, 115, 122, 131, 140, 148, 157, 166; orders 39 and 40 (172, 180 stages) are being checked and are kept.
- (a) Delete every in-scope tableau with more stages than the record at its order. (b) Among files with the record number of stages, keep one copy per method, the most accurate one (exact export > higher-precision numerical > lower; the same order as the new rule in `CLAUDE.md`, "Storing new methods"), in `search/solutions/`; distinct methods are all kept, once each. (c) Do not touch files that a running check needs.
- In scope: tableaux of explicit methods of classical order in `search/solutions/`, `realization/` (`one_more/`, `moderate/`, `explicit*/`, `diag32/`, `certify28`-`30/data/`, `nonlinear/build/`, method copies in `checks/`), `analysis/`, `cgpt/`, `data/`. Out of scope and not touched: parallel methods (`realization/parallel/`, `*parpipe*`, extrapolation methods), DIRK, RKN, effective order, methods of linear order only (caterpillar conditions), modular tableaux, nonnegative-coefficient methods (`realization/nonneg/`, see F10), perturbed tableaux and controls, test inputs of tools, partial constructions, `*.json` data, orders below 9, and the protected folders `realization/checks/cgpt_orders39_40_a/`, `_b/`, `realization/effective_order/seff7_repeated/`, `realization/pair_bound/`, `realization/one_more/order14_24_round5_runs/`.

### 0.2 How files were found and compared

1. Every `.txt`, `.dat`, `.tab` and extension-less file (outside `.git/`, `literature/`, `lean/`, `external/`, `private_backup/`) was read; a file counts as a tableau if its data lines are `a i j value` / `b i value` (or the number-field variant with several numbers per entry), or if it has s(s+1)/2 numbers (rkjit layout). 1003 files matched; classification by path and header left 606 candidate explicit tableaux of classical order; of these 76 have order below 9.
2. The order p is taken from the file name (`s{s}_p{p}`, `s{s}-p{p}`) or from the header; files without either got their order from the files they are identical to, from their folder, or are listed as out of scope (Section 5). Explicitness was checked (no nonzero `a i j` with j >= i).
3. Same method: for files with the same s, six quantities that do not depend on the order of the stages (sum b_i^2, sum a_ij^2, sum |b_i||c_i|^3, sum b_i^2 c_i^2, sum a_ij^2 c_i^2, sum |a_ij|, with c = A 1) and the sorted nodes c agree to a relative tolerance min(1e-7, 10^-(d-8)), at least 1e-30, where d is the smaller of the two files' median numbers of significant digits [N]. Entrywise differences were computed at 350 digits for the cases where the kept copy differs from the deleted one in digits: for example, `s35_first_300.txt` vs `order17c/methods/s35_p17_first.txt` 1.3e-107, `orders20_23_exact/tmp/s47_310.txt` vs `explicit34_b/methods/s20_47_a_110d.txt` 2.1e-97 and vs `cgpt/certify-17-20-23/s47-p20.txt` 4.4e-85, `small240.txt` vs `search/solutions/s25_p14_realization_small.txt` 4.8e-110, `cert_s19_p12_first.txt` vs `search/solutions/s19_p12_realization_first.txt` 4.1e-100, `diag32/methods/erk32_115_Z32s_120d.txt` vs `search/solutions/s115_p32_exactZ32s_120.txt` 2.0e-59 (60-digit arithmetic) [N]. A positive control for the separation: `certify29/data/out29/tableau.txt` and `out29s/tableau.txt` (two different certified methods, `realization/certify29/NOTES.md` Section 0 item 2 [Q]) differ by 2e-9 in sum b_i^2 and are put in different groups; `out29s` agrees with `moderate/explicit12/methods/erk29_94_a.txt` as that NOTES.md says.
4. Files in `tmp/` folders whose order was not clear were checked with `search/rkfast.py` (float64, or 40-digit mpmath for s = 35) [N]: `one_more/order12/tmp/hp0.txt`, `hp1.txt` (max residual through order 12: 4.8 and 5e4), `one_more/order15/tmp/t28a.txt`, `t28c.txt` (through order 15: 3e17, 1.2e2) are not methods of those orders; `one_more/order12_opt/tmp/try1.txt` has max residual 1.9e-12 through order 12 in float64 (control `search/solutions/s19_p12_realization_first.txt`: 9.1e-9), so it is a further 19-stage method of order 12; `one_more/order12_nonlinear/tmp/cand_double.txt` 5.4e-8 (a double-precision point 2.6e-4 away from `s19_p12_first`); `one_more/order14_nonlinear2/tmp/m_13510.txt` 1.1e-6 through order 14 (control 1.5e-9); `one_more/order17c/tmp/fail1.txt`, `s35_a.txt`: through order 12 only (5e-31, 1e-29 at 40 digits; order 17 would take several minutes per file, not done on the laptop).
5. Citations: Section 7.

### 0.3 Reproducing the scan

The scripts are in the session scratch folder, not in the repository: scan, classify, parse (invariants), group, decide, cite. If the supervisor wants them kept, they can be copied to `realization/cleanup/` in phase 2. Phase 2 should first rerun them on the current tree and stop if the lists differ from this file.

## 1. Summary

| action | files | size | tracked | untracked |
|---|---|---|---|---|
| delete now | 347 | 110.9 MB | 231 (61.4 MB) | 116 (49.6 MB) |
| - of these, not records (more stages than the record) | 215 | 90.7 MB | 157 | 58 |
| - copies of a kept method (62 byte-identical, the rest the same method with fewer digits or another layout) | 126 | 19.8 MB | 74 | 52 |
| - scratch points in `tmp/` (F5) | 6 | 0.4 MB | 0 | 6 |
| move to `search/solutions/` now | 31 | 5.9 MB | 24 | 7 |
| hold until the order-39/40 checks finish (F7): 1 move, 1 delete | 2 | 0.2 MB | 2 | 0 |
| keep in place (all in `search/solutions/`; the 2 untracked are the order-39/40 files under check) | 94 | 24.4 MB | 92 | 2 |
| looked at, out of scope, not touched (Section 5) | 31 | 0.7 MB | 20 | 11 |

The three largest deletions are untracked number-field conversions of non-record ChatGPT methods (`realization/checks/tools/spancheck/inputs/cgpt_s56_p21_nf.txt`, `cgpt_s62_p22_nf.txt`, `cgpt_s58_p21_nf.txt`, 45 MB together).

After the cleanup, `search/solutions/` holds one file per method for every order 9 to 40: 126 files at the record number of stages, listed in Section 3 (orders 9 and 10: 31 and 43 float64 search results, unchanged).

Citations to edit: 813 lines in 135 `.md` files and 613 lines in 160 scripts (Section 7.1), plus 58 citations of folders that become empty (Section 7.2); 389 lines in 27 log, job-list and generated `.txt` files are listed but no edit is proposed (Section 7.3). Most script lines are in finished check scripts and build configurations; Section 6 lists the ones that reproduce the record methods.

## 2. Decisions for the supervisor

- **F1. Distinct record methods stored only in scratch folders; proposed: keep (move).** `realization/one_more/order12_opt/tmp/try1.txt` (19 stages, order 12, 110 digits, header "decimals within 1e-109 of the exact method (refine.py)"; [N] residual 1.9e-12 in float64) is a further point of the order-12 family, not identical to any stored method. `realization/moderate/explicit20to22/tmp/methods_ws/s22_56_d1_1.txt` (56 stages, order 22, 80 digits, numerical) is not identical to `s22_56_a` or to ChatGPT's `s56-p22`. Rule (b) keeps distinct methods; the alternative is to delete both as scratch.
- **F2. Order 14, `s25_p14_small`: the 240-digit file in a check's scratch folder replaces the 110-digit file.** `realization/checks/order14_nonlinear/tmp/small240.txt` (header: "within 1e-239 of an exact explicit Runge-Kutta method with 25 stages and order 14 (certify.py)") would become `search/solutions/s25_p14_realization_small.txt`. But the record constructions at orders 33 to 38 read `realization/checks/order14_nonlinear/cert_s25_p14_small.txt` (110 digits) as input of `certify.py` (F8); if byte-for-byte reproduction of those runs matters, keep the 110-digit file's bytes instead, or rerun `cgpt/order33/run.sh` once with the new input.
- **F3. Order 17: the 300-digit rebuilds become the stored copies.** `realization/checks/order17_exact/tmp/s35_{first,a,b,c}_300.txt` were written by `b17.py` of the order-17 existence check (`realization/checks/order17_exact/CHECK.md`, Section 10, which also says "`tmp/` is scratch, not to be committed") [Q]. They have no `#` header; on the move add: "# explicit Runge-Kutta method, 35 stages, order 17; 300 digits, rebuilt by realization/checks/order17_exact/b17.py from realization/one_more/order17c/methods/s35_p17_NAME.txt; max difference to that file 1.3e-107" (difference for `first`; compute for the others). Alternative: keep the committed 111-digit `order17c/methods/` files (then the check scripts `a17.py`, `b17.py` keep their input).
- **F4. Order 20: ChatGPT's exact export is the stored copy (moved later, F7).** `cgpt/certify-17-20-23/s47-p20.txt` (85 digits, "Decimal approximations of real algebraic coefficients") is preferred to the 110-digit numerical file `realization/checks/explicit34_b/methods/s20_47_a_110d.txt` by the rule "exact export first". Two longer files exist only in a deleted scratch folder's leftovers, `realization/checks/orders20_23_exact/tmp/s47_310.txt` and `s60_310.txt` (310 digits, no header; no note says how they were made); they are proposed for deletion. If they are accepted as exact exports (they agree with the 85-digit exports to 4.4e-85 and 1.5e-141 [N]), they could replace the 85-digit files instead.
- **F5. Scratch points deleted.** `one_more/order12_nonlinear/tmp/cand_double.txt`, `one_more/order14_nonlinear2/tmp/m_13510.txt`, `one_more/order17c/tmp/fail1.txt`, `one_more/order17c/tmp/s35_a.txt` and the two copies of the last two in `checks/order17_exact/tmp/copy/`: points of the same families as stored methods, at lower or unverified accuracy (Section 0.2 item 4). Not cited anywhere.
- **F6. Large untracked conversions.** The three `spancheck/inputs/cgpt_s5x_p2x_nf.txt` files (45 MB) are inputs of the test jobs `realization/checks/tools/spancheck/tests/ws_job2_cgpt21.sh`, `ws_job6_cgpt_more.sh`, `ws_rerun_corrections.sh`; their sources (the `*-exact.json.gz` archives) were already deleted today (`realization/cleanup/DELETED.md`, item 1), so they cannot be regenerated. They are non-record methods; proposed: delete, and mark those three test jobs as not rerunnable.
- **F7. Running check (rule c).** `cgpt/exact33-34/seed20.py` line 8 reads `cgpt/certify-17-20-23/s47-p20.txt` and `realization/moderate/explicit20b/methods/s20_47_a.txt`; it is run by `realization/checks/cgpt_orders39_40_a/code/seed_export.sh` (order-39/40 check, running) and by `cgpt/order39-40/run.sh` through the order-20 seed. Both files stay until those checks finish. Afterwards: move `s47-p20.txt` to `search/solutions/s47_p20_cgpt.txt`, delete `s20_47_a.txt`, and change `seed20.py` (and `cgpt/certify-17-20-23/export20.py`, `realization/checks/orders20_23_exact/second20.py`, `run.sh`), which pass the two files as two arguments; whether `second20.py` gives the same output when both arguments are the same file was not checked [H: rerun `seed_export.sh` once after the change].
- **F8. Reproducibility of the record constructions.** Several construction and certification scripts read numerical predecessors that are copies of kept methods (Section 6). Under rule (b) they are deleted and the scripts must be pointed to the kept copy, which has other digits than the file the run used; byte-for-byte comparisons in those scripts (`cmp`) may then fail. Options: (i) as proposed here, delete and repoint, and rerun each affected script once; (ii) keep the inputs of the scripts that reproduce records (about 50 files: the 110-digit `explicit33/34/methods/*d.txt`, `diag32/methods/*d.txt`, `moderate/explicit7,8,9,12,13/methods/erk*_a.txt` at record counts, `checks/order14_nonlinear/cert_s25_p14_small.txt`, the `s31_p16_first.txt` and `s19_p12_smallcoef.txt`, `s25_p14_minerr.txt` copies in `moderate/explicit*/data/`, the `seeds9/` folders), which goes against "one copy".
- **F9. Notable deletions of non-record methods** (all have more stages than the record; listed so that nothing surprising is lost): the exact 18-stage method of order 11 (`analysis/certify18/s18_p11_exact_lob18_k156A.txt`, cited in `README.md` "including an exact 18-stage method of order 11", and `search/solutions/s18_p11_exact_lob18_k156A.txt`); all other order-11 methods of the project (18 to 23 stages; the record 17 is D. K. Zhang's); the certified 30-stage method of order 15 (`realization/moderate/cert15/`, `search/solutions/s30_p15_realization_cert.txt`); the certified 89-stage method of order 28 (`realization/certify28/data/out28/tableau.txt`, FINDINGS 174); ChatGPT's earlier exact methods (`cgpt/exact-stage-gaps/`, `cgpt/order21*`, `order22*`, `order23`, `order24`, `order27`, `order31`, `cgpt/s29-p15-rational-opening.txt`, `cgpt/endpoint-order10.txt`, `endpoint-order11.txt`); the methods of `realization/nonlinear/build/methods/` of orders 10 to 14 (the BUILD construction; each header gives the command that rebuilds it), all non-record files in `search/solutions/` at orders 33 to 38 (reduced and dense variants, regenerated by `cgpt/reduced33-38/run.sh` and `cgpt/order33`-`38/run.sh`); `data/zhang16_order10_A1.txt`, `A2.txt` (untracked; `data/README.md` lists the scripts that use them as test cases).
- **F10. Seen but out of scope (not touched).** `search/solutions/s32_p9_nonneg_certified.txt` is byte-identical to `realization/nonneg/construct/methods/s32_p9_certified.txt` (nonnegative-coefficient class: one of the two could go if that class follows the same rule). The parallel methods in `search/solutions/` (`*_parpipe_*`, `*_parallel_*`) and the DIRK controls `s10_p9_dirklowc1_*` stay. `realization/moderate/explicit20b/data/s20_47_e2_B.seed` is a distinct 13-stage method of order 9 used as a construction seed (left in place). Junk that is not a method of its order, left in place: `one_more/order12/tmp/hp0.txt`, `hp1.txt`, `one_more/order15/tmp/t28a.txt`, `t28b.txt`, `t28c.txt`, `one_more/order17c/tmp/pert_t1.txt`, `pert_t2.txt` and their copies.
- **F11. Headers.** The files moved into `search/solutions/` without a `#` header need one (CLAUDE.md): the four `s35_*_300.txt` (F3) and ChatGPT's `cgpt/certify-24/s65-p24.txt`, `s71-p25.txt`, `cgpt/certify-26-27/s76-p26.txt`, `s83-p27.txt` (source: the folder's `README.md`; existence proofs `realization/checks/orders24_25_exact/`, `orders26_27_exact/`).
- **F12. Files moved out of check folders.** `checks/one_more_order12_nonlinear/cert_s19_p12_first.txt`, `cert_s19_p12_small.txt`, `checks/order15_28/cert_s28_p15.txt` (cited in `README.md` as the order-15 method) and the order-17 files become the stored copies; the CHECK.md files of those checks cite them (Section 7.1).

## 3. Record per order and the copies kept

Digits: median number of significant digits of the entries ("150" = ChatGPT's or this project's exact export printed to 150 digits). One file per distinct method.

| p | record s | methods kept | kept files (after the moves) |
|---|---|---|---|
| 9 | 13 | 31 | 31 files `search/solutions/s13_p9_*.txt`, unchanged (float64 search results, 16-17 digits; higher precision: `s13_p9_hpproj_khashin_j1.txt` (75), `s13_p9_hpproj_khashin_j3.txt` (75), `s13_p9_hpproj_khashin_j9.txt` (75), `s13_p9_hpproj_moenius0_j11.txt` (75), `s13_p9_hpproj_moenius0_j4.txt` (75), `s13_p9_hpproj_moenius10_j11.txt` (75), `s13_p9_hpproj_moenius10_j4.txt` (75), `s13_p9_hpproj_moenius10_j7.txt` (75), `s13_p9_hpproj_moenius10_j9.txt` (75), `s13_p9_hpproj_moenius15_j10.txt` (75), `s13_p9_hpproj_moenius15_j9.txt` (75), `s13_p9_hpproj_moenius3_j9.txt` (75), `s13_p9_reduced_seed2_57_mp150.txt` (140), `s13_p9_typeA_fixed_mp1500.txt` (1490)) |
| 10 | 15 | 43 | 43 files `search/solutions/s15_p10_*.txt`, unchanged (float64 search results, 16-17 digits) |
| 11 | 17 | 1 | `search/solutions/s17_p11_zhang_rkresearch.txt` (35 digits) |
| 12 | 19 | 6 | `search/solutions/s19_p12_realization_balanced.txt` (110 digits); `search/solutions/s19_p12_realization_first.txt` (110 digits, moved); `search/solutions/s19_p12_realization_minerr.txt` (110 digits); `search/solutions/s19_p12_realization_opt_try1.txt` (110 digits, moved); `search/solutions/s19_p12_realization_small.txt` (109 digits, moved); `search/solutions/s19_p12_realization_smallcoef.txt` (110 digits) |
| 13 | 22 | 1 | `search/solutions/s22_p13_realization_first.txt` (110 digits) |
| 14 | 25 | 6 | `search/solutions/s25_p14_realization_first.txt` (110 digits, moved); `search/solutions/s25_p14_realization_medium.txt` (110 digits, moved); `search/solutions/s25_p14_realization_minerr.txt` (110 digits, moved); `search/solutions/s25_p14_realization_small.txt` (240 digits, moved); `search/solutions/s25_p14_realization_smallcoef.txt` (110 digits, moved); `search/solutions/s25_p14_realization_smaller.txt` (110 digits, moved) |
| 15 | 28 | 1 | `search/solutions/s28_p15_realization_first.txt` (130 digits, moved) |
| 16 | 31 | 1 | `search/solutions/s31_p16_realization_first.txt` (116 digits, moved) |
| 17 | 35 | 4 | `search/solutions/s35_p17_realization_a.txt` (301 digits, moved); `search/solutions/s35_p17_realization_b.txt` (301 digits, moved); `search/solutions/s35_p17_realization_c.txt` (301 digits, moved); `search/solutions/s35_p17_realization_first.txt` (301 digits, moved) |
| 18 | 39 | 1 | `search/solutions/s39_p18_realization_first.txt` (111 digits, moved) |
| 19 | 43 | 1 | `search/solutions/s43_p19_realization_first.txt` (111 digits, moved) |
| 20 | 47 | 1 | `search/solutions/s47_p20_cgpt.txt` (85 digits, moved) |
| 21 | 52 | 3 | `search/solutions/s52_p21_cgpt.txt` (85 digits, moved); `search/solutions/s52_p21_realization_a.txt` (80 digits, moved); `search/solutions/s52_p21_realization_b.txt` (80 digits, moved) |
| 22 | 56 | 3 | `search/solutions/s56_p22_cgpt.txt` (85 digits, moved); `search/solutions/s56_p22_realization_a.txt` (80 digits, moved); `search/solutions/s56_p22_realization_d1_1.txt` (80 digits, moved) |
| 23 | 60 | 1 | `search/solutions/s60_p23_cgpt.txt` (85 digits, moved) |
| 24 | 65 | 1 | `search/solutions/s65_p24_cgpt.txt` (125 digits, moved) |
| 25 | 71 | 1 | `search/solutions/s71_p25_cgpt.txt` (125 digits, moved) |
| 26 | 76 | 1 | `search/solutions/s76_p26_cgpt.txt` (125 digits, moved) |
| 27 | 83 | 1 | `search/solutions/s83_p27_cgpt.txt` (125 digits, moved) |
| 28 | 88 | 1 | `search/solutions/s88_p28_exactb28w_1.txt` (150 digits) |
| 29 | 94 | 2 | `search/solutions/s94_p29_certify29_c29.txt` (150 digits, moved); `search/solutions/s94_p29_certify29_c29s.txt` (150 digits, moved) |
| 30 | 100 | 1 | `search/solutions/s100_p30_certify30.txt` (150 digits, moved) |
| 31 | 107 | 1 | `search/solutions/s107_p31_exactj31P_94.txt` (150 digits) |
| 32 | 115 | 2 | `search/solutions/s115_p32_exactZ32s_120.txt` (150 digits); `search/solutions/s115_p32_exactZ32s_231.txt` (150 digits) |
| 33 | 122 | 3 | `search/solutions/s122_p33_exactA33t_1.txt` (150 digits); `search/solutions/s122_p33_exactA33t_2.txt` (150 digits); `search/solutions/s122_p33_exactA33u_1.txt` (150 digits) |
| 34 | 131 | 2 | `search/solutions/s131_p34_exactB34a_1.txt` (150 digits); `search/solutions/s131_p34_exactB34a_59.txt` (150 digits) |
| 35 | 140 | 1 | `search/solutions/s140_p35_reduced_1.txt` (150 digits) |
| 36 | 148 | 1 | `search/solutions/s148_p36_reduced_1.txt` (150 digits) |
| 37 | 157 | 1 | `search/solutions/s157_p37_reduced_1.txt` (225 digits) |
| 38 | 166 | 1 | `search/solutions/s166_p38_reduced_1.txt` (225 digits) |
| 39 | 172 | 1 | `search/solutions/s172_p39_exact_1.txt` (225 digits) |
| 40 | 180 | 1 | `search/solutions/s180_p40_exact_1.txt` (225 digits) |

## 4. Every in-scope file

Columns: order p (from the file name or header; `~` = from its group), stages s, T = tracked by git / U = untracked, size, group (files in one group are the same method; groups are given for files at the record and for copies), action, and the kept copy or the reason. "byte-identical" = same bytes as the kept copy; otherwise the copy differs in digits or layout (largest difference checked, Section 2). Kept files that stay where they are: action `keep`.

| p | s | T/U | size | group | path | action | kept copy / target / reason |
|---|---|---|---|---|---|---|---|
| - | 6 | T | 2 KB |  | `realization/checks/points/cat5_6_0.txt` | out of scope | order below 9 or not a classical-order method |
| - | 6 | T | 2 KB |  | `realization/checks/points/cat5_6_1.txt` | out of scope | order below 9 or not a classical-order method |
| - | 6 | T | 2 KB |  | `realization/checks/points/cat5_6_2.txt` | out of scope | order below 9 or not a classical-order method |
| - | 6 | T | 2 KB |  | `realization/checks/points/cat5_6_3.txt` | out of scope | order below 9 or not a classical-order method |
| - | 7 | T | 3 KB |  | `realization/checks/points/cat6_7_0.txt` | out of scope | order below 9 or not a classical-order method |
| - | 7 | T | 3 KB |  | `realization/checks/points/cat6_7_1.txt` | out of scope | order below 9 or not a classical-order method |
| - | 7 | T | 3 KB |  | `realization/checks/points/cat6_7_2.txt` | out of scope | order below 9 or not a classical-order method |
| - | 9 | T | 4 KB |  | `realization/checks/points/cat7_9_0.txt` | out of scope | order below 9 or not a classical-order method |
| - | 9 | T | 4 KB |  | `realization/checks/points/cat7_9_1.txt` | out of scope | order below 9 or not a classical-order method |
| - | 9 | T | 4 KB |  | `realization/checks/points/cat7_9_2.txt` | out of scope | order below 9 or not a classical-order method |
| - | 9 | T | 4 KB |  | `realization/checks/points/cat7_9_3.txt` | out of scope | order below 9 or not a classical-order method |
| - | 10 | U | 0 KB |  | `realization/one_more/order15_27c/logs/pids.txt` | out of scope | not a tableau |
| - | 11 | U | 4 KB |  | `realization/one_more/pattern/tmp/cv.txt` | out of scope | order below 9 or not a classical-order method |
| - | 19 | T | 17 KB |  | `realization/checks/one_more_order12/own_zero0.txt` | out of scope | linear problems only (out of scope) |
| - | 19 | T | 17 KB |  | `realization/checks/one_more_order12/own_zero1.txt` | out of scope | linear problems only (out of scope) |
| - | 19 | T | 13 KB |  | `realization/one_more/order12/methods/cat_s19_p12.txt` | out of scope | linear-order (caterpillar) method only, header says not order 12 for nonlinear problems; out of scope |
| - | 19 | U | 36 KB |  | `realization/one_more/order12/tmp/hp0.txt` | out of scope | tmp, not an order-12 method [N: max order-12 residual 4.8 in float64]; out of scope |
| - | 19 | U | 21 KB |  | `realization/one_more/order12/tmp/hp1.txt` | out of scope | tmp, not an order-12 method [N: max order-12 residual 5e4]; out of scope |
| - | 22 | T | 23 KB |  | `realization/checks/one_more_pattern/cert13_s22.txt` | out of scope | linear-order method (order 13 for linear problems); out of scope |
| - | 22 | T | 18 KB |  | `realization/one_more/pattern/methods/cat13_s22.txt` | out of scope | linear-order (caterpillar) method; out of scope |
| - | 25 | T | 30 KB |  | `realization/checks/one_more_pattern/cert14_s25.txt` | out of scope | linear-order method (order 14 for linear problems); out of scope |
| - | 25 | T | 25 KB |  | `realization/one_more/pattern/methods/cat14_s25.txt` | out of scope | linear-order (caterpillar) method; out of scope |
| - | 28 | U | 24 KB |  | `realization/one_more/order15/tmp/t28a.txt` | out of scope | tmp test, not an order-15 method [N: residual 3e17]; out of scope |
| - | 28 | U | 24 KB |  | `realization/one_more/order15/tmp/t28b.txt` | out of scope | tmp test (same as t28a to 3e-27), not an order-15 method; out of scope |
| - | 28 | U | 24 KB |  | `realization/one_more/order15/tmp/t28c.txt` | out of scope | tmp "linear solution", not an order-15 method [N: residual 1.2e2]; out of scope |
| - | 30 | T | 5 KB |  | `realization/checks/o14_round5_b/data/recon_num_2013265921.txt` | out of scope | modular reconstruction data; out of scope |
| - | 30 | T | 5 KB |  | `realization/checks/o14_round5_b/data/recon_num_998244353.txt` | out of scope | modular reconstruction data; out of scope |
| - | 35 | U | 0.1 MB |  | `realization/checks/order17_exact/tmp/copy/realization/one_more/order17c/tmp/pert_t1.txt` | out of scope | perturbed control (copy), not a method; out of scope |
| - | 35 | U | 0.1 MB |  | `realization/checks/order17_exact/tmp/copy/realization/one_more/order17c/tmp/pert_t2.txt` | out of scope | perturbed control (copy), not a method; out of scope |
| - | 35 | U | 0.1 MB |  | `realization/one_more/order17c/tmp/pert_t1.txt` | out of scope | perturbed control, not a method; out of scope |
| - | 35 | U | 0.1 MB |  | `realization/one_more/order17c/tmp/pert_t2.txt` | out of scope | perturbed control, not a method; out of scope |
| 9 | 13 | T | 8 KB | G1 | `search/solutions/s13_p9_hpproj_khashin_j1.txt` | keep |  |
| 9 | 13 | T | 8 KB | G10 | `search/solutions/s13_p9_hpproj_moenius15_j10.txt` | keep |  |
| 9 | 13 | T | 8 KB | G11 | `search/solutions/s13_p9_hpproj_moenius15_j9.txt` | keep |  |
| 9 | 13 | T | 8 KB | G12 | `search/solutions/s13_p9_hpproj_moenius3_j9.txt` | keep |  |
| 9 | 13 | T | 2 KB | G13 | `search/solutions/s13_p9_quadstruct_m13fix34_seed100_56.txt` | keep |  |
| 9 | 13 | U | 2 KB | G13 | `realization/moderate/explicit20b/data/seeds9/s13_p9_quadstruct_m13fix34_seed100_56.txt` | delete | copy of `search/solutions/s13_p9_quadstruct_m13fix34_seed100_56.txt` (byte-identical) |
| 9 | 13 | T | 2 KB | G13 | `realization/moderate/explicit20to22/data/seeds9/s13_p9_quadstruct_m13fix34_seed100_56.txt` | delete | copy of `search/solutions/s13_p9_quadstruct_m13fix34_seed100_56.txt` (byte-identical) |
| 9 | 13 | T | 2 KB | G14 | `search/solutions/s13_p9_quadstruct_m13fix34_seed101_32.txt` | keep |  |
| 9 | 13 | U | 2 KB | G14 | `realization/moderate/explicit20b/data/seeds9/s13_p9_quadstruct_m13fix34_seed101_32.txt` | delete | copy of `search/solutions/s13_p9_quadstruct_m13fix34_seed101_32.txt` (byte-identical) |
| 9 | 13 | T | 2 KB | G14 | `realization/moderate/explicit20to22/data/seeds9/s13_p9_quadstruct_m13fix34_seed101_32.txt` | delete | copy of `search/solutions/s13_p9_quadstruct_m13fix34_seed101_32.txt` (byte-identical) |
| 9 | 13 | T | 2 KB | G15 | `search/solutions/s13_p9_quadstruct_m13fix34_seed200_10.txt` | keep |  |
| 9 | 13 | T | 2 KB | G16 | `search/solutions/s13_p9_quadstruct_m13fix34_seed52_27.txt` | keep |  |
| 9 | 13 | T | 2 KB | G17 | `search/solutions/s13_p9_quadstruct_minpack_seed1001_1101.txt` | keep |  |
| 9 | 13 | U | 2 KB | G17 | `realization/moderate/explicit20b/data/seeds9/s13_p9_quadstruct_minpack_seed1001_1101.txt` | delete | copy of `search/solutions/s13_p9_quadstruct_minpack_seed1001_1101.txt` (byte-identical) |
| 9 | 13 | T | 2 KB | G17 | `realization/moderate/explicit20to22/data/seeds9/s13_p9_quadstruct_minpack_seed1001_1101.txt` | delete | copy of `search/solutions/s13_p9_quadstruct_minpack_seed1001_1101.txt` (byte-identical) |
| 9 | 13 | T | 2 KB | G18 | `search/solutions/s13_p9_quadstruct_nsgeo_seed1001_1115.txt` | keep |  |
| 9 | 13 | T | 2 KB | G19 | `search/solutions/s13_p9_quadstruct_nsgeo_seed1001_402.txt` | keep |  |
| 9 | 13 | U | 2 KB | G19 | `realization/moderate/explicit20b/data/seeds9/s13_p9_quadstruct_nsgeo_seed1001_402.txt` | delete | copy of `search/solutions/s13_p9_quadstruct_nsgeo_seed1001_402.txt` (byte-identical) |
| 9 | 13 | T | 2 KB | G19 | `realization/moderate/explicit20to22/data/seeds9/s13_p9_quadstruct_nsgeo_seed1001_402.txt` | delete | copy of `search/solutions/s13_p9_quadstruct_nsgeo_seed1001_402.txt` (byte-identical) |
| 9 | 13 | T | 8 KB | G2 | `search/solutions/s13_p9_hpproj_khashin_j3.txt` | keep |  |
| 9 | 13 | T | 2 KB | G20 | `search/solutions/s13_p9_quadstruct_nsgeo_seed1001_720.txt` | keep |  |
| 9 | 13 | U | 2 KB | G20 | `realization/moderate/explicit20b/data/seeds9/s13_p9_quadstruct_nsgeo_seed1001_720.txt` | delete | copy of `search/solutions/s13_p9_quadstruct_nsgeo_seed1001_720.txt` (byte-identical) |
| 9 | 13 | T | 2 KB | G20 | `realization/moderate/explicit20to22/data/seeds9/s13_p9_quadstruct_nsgeo_seed1001_720.txt` | delete | copy of `search/solutions/s13_p9_quadstruct_nsgeo_seed1001_720.txt` (byte-identical) |
| 9 | 13 | T | 3 KB | G21 | `search/solutions/s13_p9_reduced_minpack_seed211_71.txt` | keep |  |
| 9 | 13 | T | 14 KB | G22 | `search/solutions/s13_p9_reduced_seed2_57_mp150.txt` | keep |  |
| 9 | 13 | T | 3 KB | G22 | `search/solutions/s13_p9_reduced_seed2_57.txt` | delete | copy of `search/solutions/s13_p9_reduced_seed2_57_mp150.txt` (same method, 16 digits here) |
| 9 | 13 | T | 3 KB | G23 | `search/solutions/s13_p9_reduced_seed6_93.txt` | keep |  |
| 9 | 13 | T | 2 KB | G24 | `search/solutions/s13_p9_reducedgeo_seed913_1634.txt` | keep |  |
| 9 | 13 | T | 2 KB | G24 | `analysis/optlib_code/followup/out/s13_p9_reduced/rsol_geo_s13_p9_k1634.txt` | delete | copy of `search/solutions/s13_p9_reducedgeo_seed913_1634.txt` (same method, 16 digits here) |
| 9 | 13 | T | 2 KB | G25 | `search/solutions/s13_p9_reducedgeo_seed913_2100.txt` | keep |  |
| 9 | 13 | T | 2 KB | G25 | `analysis/optlib_code/followup/out/s13_p9_reduced/rsol_geo_s13_p9_k2100.txt` | delete | copy of `search/solutions/s13_p9_reducedgeo_seed913_2100.txt` (same method, 16 digits here) |
| 9 | 13 | U | 3 KB | G25 | `realization/moderate/explicit20b/data/seeds9/s13_p9_reducedgeo_seed913_2100.txt` | delete | copy of `search/solutions/s13_p9_reducedgeo_seed913_2100.txt` (same method, 17 digits here) |
| 9 | 13 | T | 2 KB | G26 | `search/solutions/s13_p9_reducedgeo_seed913_2715.txt` | keep |  |
| 9 | 13 | T | 2 KB | G26 | `analysis/optlib_code/followup/out/s13_p9_reduced/rsol_geo_s13_p9_k2715.txt` | delete | copy of `search/solutions/s13_p9_reducedgeo_seed913_2715.txt` (same method, 16 digits here) |
| 9 | 13 | T | 2 KB | G27 | `search/solutions/s13_p9_reducedgeo_seed913_859.txt` | keep |  |
| 9 | 13 | T | 2 KB | G27 | `analysis/optlib_code/followup/out/s13_p9_reduced/rsol_geo_s13_p9_k859.txt` | delete | copy of `search/solutions/s13_p9_reducedgeo_seed913_859.txt` (same method, 16 digits here) |
| 9 | 13 | T | 2 KB | G28 | `search/solutions/s13_p9_reducedgeo_seed913_905.txt` | keep |  |
| 9 | 13 | T | 2 KB | G28 | `analysis/optlib_code/followup/out/s13_p9_reduced/rsol_geo_s13_p9_k905.txt` | delete | copy of `search/solutions/s13_p9_reducedgeo_seed913_905.txt` (same method, 16 digits here) |
| 9 | 13 | T | 2 KB | G29 | `search/solutions/s13_p9_reducedminpack_seed913_2433.txt` | keep |  |
| 9 | 13 | T | 2 KB | G29 | `analysis/optlib_code/followup/out/s13_p9_reduced/rsol_minpack_s13_p9_k2433.txt` | delete | copy of `search/solutions/s13_p9_reducedminpack_seed913_2433.txt` (same method, 18 digits here) |
| 9 | 13 | U | 3 KB | G29 | `realization/moderate/explicit20b/data/seeds9/s13_p9_reducedminpack_seed913_2433.txt` | delete | copy of `search/solutions/s13_p9_reducedminpack_seed913_2433.txt` (same method, 17 digits here) |
| 9 | 13 | T | 8 KB | G3 | `search/solutions/s13_p9_hpproj_khashin_j9.txt` | keep |  |
| 9 | 13 | U | 8 KB | G3 | `realization/moderate/explicit20b/data/seeds9/s13_p9_hpproj_khashin_j9.txt` | delete | copy of `search/solutions/s13_p9_hpproj_khashin_j9.txt` (byte-identical) |
| 9 | 13 | T | 2 KB | G30 | `search/solutions/s13_p9_reducedminpack_seed913_2504.txt` | keep |  |
| 9 | 13 | T | 2 KB | G30 | `analysis/optlib_code/followup/out/s13_p9_reduced/rsol_minpack_s13_p9_k2504.txt` | delete | copy of `search/solutions/s13_p9_reducedminpack_seed913_2504.txt` (same method, 18 digits here) |
| 9 | 13 | T | 0.1 MB | G31 | `search/solutions/s13_p9_typeA_fixed_mp1500.txt` | keep |  |
| 9 | 13 | T | 8 KB | G4 | `search/solutions/s13_p9_hpproj_moenius0_j11.txt` | keep |  |
| 9 | 13 | T | 8 KB | G5 | `search/solutions/s13_p9_hpproj_moenius0_j4.txt` | keep |  |
| 9 | 13 | T | 8 KB | G6 | `search/solutions/s13_p9_hpproj_moenius10_j11.txt` | keep |  |
| 9 | 13 | T | 8 KB | G7 | `search/solutions/s13_p9_hpproj_moenius10_j4.txt` | keep |  |
| 9 | 13 | U | 8 KB | G7 | `realization/moderate/explicit20b/data/seeds9/s13_p9_hpproj_moenius10_j4.txt` | delete | copy of `search/solutions/s13_p9_hpproj_moenius10_j4.txt` (byte-identical) |
| 9 | 13 | T | 8 KB | G8 | `search/solutions/s13_p9_hpproj_moenius10_j7.txt` | keep |  |
| 9 | 13 | T | 8 KB | G9 | `search/solutions/s13_p9_hpproj_moenius10_j9.txt` | keep |  |
| 10 | 15 | T | 3 KB | G32 | `search/solutions/s15_p10_structgeo_k0.txt` | keep |  |
| 10 | 15 | T | 3 KB | G33 | `search/solutions/s15_p10_structgeo_k1014.txt` | keep |  |
| 10 | 15 | T | 3 KB | G34 | `search/solutions/s15_p10_structgeo_k1031.txt` | keep |  |
| 10 | 15 | T | 3 KB | G35 | `search/solutions/s15_p10_structgeo_k1046.txt` | keep |  |
| 10 | 15 | T | 3 KB | G36 | `search/solutions/s15_p10_structgeo_k1050.txt` | keep |  |
| 10 | 15 | T | 3 KB | G37 | `search/solutions/s15_p10_structgeo_k1133.txt` | keep |  |
| 10 | 15 | T | 3 KB | G38 | `search/solutions/s15_p10_structgeo_k1184.txt` | keep |  |
| 10 | 15 | T | 3 KB | G39 | `search/solutions/s15_p10_structgeo_k1190.txt` | keep |  |
| 10 | 15 | T | 3 KB | G40 | `search/solutions/s15_p10_structgeo_k122.txt` | keep |  |
| 10 | 15 | T | 3 KB | G41 | `search/solutions/s15_p10_structgeo_k1226.txt` | keep |  |
| 10 | 15 | T | 3 KB | G42 | `search/solutions/s15_p10_structgeo_k1233.txt` | keep |  |
| 10 | 15 | T | 3 KB | G43 | `search/solutions/s15_p10_structgeo_k1266.txt` | keep |  |
| 10 | 15 | T | 3 KB | G44 | `search/solutions/s15_p10_structgeo_k1303.txt` | keep |  |
| 10 | 15 | T | 3 KB | G45 | `search/solutions/s15_p10_structgeo_k1563.txt` | keep |  |
| 10 | 15 | T | 3 KB | G46 | `search/solutions/s15_p10_structgeo_k1694.txt` | keep |  |
| 10 | 15 | T | 3 KB | G47 | `search/solutions/s15_p10_structgeo_k1698.txt` | keep |  |
| 10 | 15 | T | 3 KB | G48 | `search/solutions/s15_p10_structgeo_k1723.txt` | keep |  |
| 10 | 15 | T | 3 KB | G49 | `search/solutions/s15_p10_structgeo_k1835.txt` | keep |  |
| 10 | 15 | T | 3 KB | G50 | `search/solutions/s15_p10_structgeo_k196.txt` | keep |  |
| 10 | 15 | T | 3 KB | G51 | `search/solutions/s15_p10_structgeo_k2060.txt` | keep |  |
| 10 | 15 | T | 3 KB | G52 | `search/solutions/s15_p10_structgeo_k2076.txt` | keep |  |
| 10 | 15 | T | 3 KB | G53 | `search/solutions/s15_p10_structgeo_k2112.txt` | keep |  |
| 10 | 15 | T | 3 KB | G54 | `search/solutions/s15_p10_structgeo_k2120.txt` | keep |  |
| 10 | 15 | T | 3 KB | G55 | `search/solutions/s15_p10_structgeo_k2169.txt` | keep |  |
| 10 | 15 | T | 3 KB | G56 | `search/solutions/s15_p10_structgeo_k2187.txt` | keep |  |
| 10 | 15 | T | 3 KB | G57 | `search/solutions/s15_p10_structgeo_k2221.txt` | keep |  |
| 10 | 15 | T | 3 KB | G58 | `search/solutions/s15_p10_structgeo_k2252.txt` | keep |  |
| 10 | 15 | T | 3 KB | G59 | `search/solutions/s15_p10_structgeo_k2270.txt` | keep |  |
| 10 | 15 | T | 3 KB | G60 | `search/solutions/s15_p10_structgeo_k236.txt` | keep |  |
| 10 | 15 | T | 3 KB | G61 | `search/solutions/s15_p10_structgeo_k417.txt` | keep |  |
| 10 | 15 | T | 3 KB | G62 | `search/solutions/s15_p10_structgeo_k525.txt` | keep |  |
| 10 | 15 | T | 3 KB | G63 | `search/solutions/s15_p10_structgeo_k540.txt` | keep |  |
| 10 | 15 | T | 3 KB | G64 | `search/solutions/s15_p10_structgeo_k582.txt` | keep |  |
| 10 | 15 | T | 3 KB | G65 | `search/solutions/s15_p10_structgeo_k623.txt` | keep |  |
| 10 | 15 | T | 3 KB | G66 | `search/solutions/s15_p10_structgeo_k978.txt` | keep |  |
| 10 | 15 | T | 3 KB | G67 | `search/solutions/s15_p10_structgeo_k989.txt` | keep |  |
| 10 | 15 | T | 3 KB | G68 | `search/solutions/s15_p10_structperf_k1275.txt` | keep |  |
| 10 | 15 | T | 3 KB | G69 | `search/solutions/s15_p10_structperf_k1504.txt` | keep |  |
| 10 | 15 | T | 3 KB | G70 | `search/solutions/s15_p10_structperf_k2367.txt` | keep |  |
| 10 | 15 | T | 3 KB | G71 | `search/solutions/s15_p10_structperf_k790.txt` | keep |  |
| 10 | 15 | T | 3 KB | G72 | `search/solutions/s15_p10_structscipy_k100.txt` | keep |  |
| 10 | 15 | T | 3 KB | G73 | `search/solutions/s15_p10_structscipy_k27.txt` | keep |  |
| 10 | 15 | T | 3 KB | G74 | `search/solutions/s15_p10_structscipy_k32.txt` | keep |  |
| 10 | 16 | T | 6 KB | G75 | `cgpt/endpoint-order10.txt` | delete | not a record: 16 > 15 stages |
| 10 | 16 | T | 6 KB | G75 | `realization/nonlinear/build/methods/order10_s16.txt` | delete | not a record: 16 > 15 stages |
| 10 | 16 | U | 11 KB | G76 | `data/zhang16_order10_A1.txt` | delete | not a record: 16 > 15 stages |
| 10 | 16 | U | 11 KB | G77 | `data/zhang16_order10_A2.txt` | delete | not a record: 16 > 15 stages |
| 10 | 17 | T | 4 KB | G78 | `realization/nonlinear/build/methods/order10.txt` | delete | not a record: 17 > 15 stages |
| 11 | 17 | T | 8 KB | G79 | `search/solutions/s17_p11_zhang_rkresearch.txt` | keep |  |
| 11 | 18 | T | 4 KB | G80 | `search/solutions/s18_p11_nsgeo_lob18o123333_k3460.txt` | delete | not a record: 18 > 17 stages |
| 11 | 18 | T | 4 KB | G81 | `search/solutions/s18_p11_nsgeo_lob18o123333_k4251.txt` | delete | not a record: 18 > 17 stages |
| 11 | 18 | T | 19 KB | G82 | `analysis/certify18/points/lob18o123333_k6978_struct110.txt` | delete | not a record: 18 > 17 stages |
| 11 | 18 | T | 4 KB | G82 | `search/solutions/s18_p11_nsgeo_lob18o123333_k6978.txt` | delete | not a record: 18 > 17 stages |
| 11 | 18 | T | 4 KB | G83 | `search/solutions/s18_p11_nsgeo_lob18o123333_k8477.txt` | delete | not a record: 18 > 17 stages |
| 11 | 18 | T | 9 KB | G84 | `search/solutions/s18_p11_exact_lob18_k156A.txt` | delete | not a record: 18 > 17 stages |
| 11 | 18 | T | 19 KB | G85 | `analysis/certify18/points/lob18_k156_struct110.txt` | delete | not a record: 18 > 17 stages |
| 11 | 18 | T | 4 KB | G85 | `search/solutions/s18_p11_nsgeo_lob18_k156.txt` | delete | not a record: 18 > 17 stages |
| 11 | 18 | T | 4 KB | G86 | `search/solutions/s18_p11_nsgeo_lob18_k24598.txt` | delete | not a record: 18 > 17 stages |
| 11 | 18 | T | 19 KB | G87 | `analysis/certify18/points/lob18_k3658_struct110.txt` | delete | not a record: 18 > 17 stages |
| 11 | 18 | T | 4 KB | G87 | `search/solutions/s18_p11_nsgeo_lob18_k3658.txt` | delete | not a record: 18 > 17 stages |
| 11 | 18 | T | 19 KB | G88 | `analysis/certify18/points/lob18_k5673_struct110.txt` | delete | not a record: 18 > 17 stages |
| 11 | 18 | T | 4 KB | G88 | `search/solutions/s18_p11_nsgeo_lob18_k5673.txt` | delete | not a record: 18 > 17 stages |
| 11 | 18 | T | 19 KB | G89 | `analysis/certify18/points/lob18_k7321_struct110.txt` | delete | not a record: 18 > 17 stages |
| 11 | 18 | T | 4 KB | G89 | `search/solutions/s18_p11_nsgeo_lob18_k7321.txt` | delete | not a record: 18 > 17 stages |
| 11 | 18 | T | 19 KB | G90 | `analysis/certify18/points/lob18o123333_k1790_struct110.txt` | delete | not a record: 18 > 17 stages |
| 11 | 18 | T | 4 KB | G90 | `search/solutions/s18_p11_nsgeo_lob18o123333_k1790.txt` | delete | not a record: 18 > 17 stages |
| 11 | 18 | T | 19 KB | G91 | `analysis/certify18/points/lob18o123333_k203_struct110.txt` | delete | not a record: 18 > 17 stages |
| 11 | 18 | T | 4 KB | G91 | `search/solutions/s18_p11_nsgeo_lob18o123333_k203.txt` | delete | not a record: 18 > 17 stages |
| 11 | 18 | T | 0.3 MB |  | `analysis/certify18/s18_p11_exact_lob18_k156A.txt` | delete | not a record: 18 > 17 stages |
| 11 | 18 | U | 0 KB |  | `search/solutions/s18_p11_nsgeo_lob18_k.txt` | delete | not a record: 18 > 17 stages; header only, no coefficients (broken copy) |
| 11 | 19 | T | 21 KB | G100 | `analysis/certify19/points/lob19_k7947_struct110.txt` | delete | not a record: 19 > 17 stages |
| 11 | 19 | T | 13 KB | G100 | `analysis/certify19/points/sol_nsgeo_lob19_p11_o1233344_q5_seq3451122345_u012_k7947_mp70.txt` | delete | not a record: 19 > 17 stages |
| 11 | 19 | T | 5 KB | G100 | `search/solutions/s19_p11_nsgeo_lob19_k7947.txt` | delete | not a record: 19 > 17 stages |
| 11 | 19 | T | 21 KB | G101 | `analysis/certify19/points/lob19_k8941_struct110.txt` | delete | not a record: 19 > 17 stages |
| 11 | 19 | T | 5 KB | G101 | `search/solutions/s19_p11_nsgeo_lob19_k8941.txt` | delete | not a record: 19 > 17 stages |
| 11 | 19 | T | 13 KB | G102 | `analysis/certify19/points/sol_nsgeo_rad19_p11_o12333444_q5_seq345112345_u012_k11241_mp70.txt` | delete | not a record: 19 > 17 stages |
| 11 | 19 | T | 5 KB | G102 | `search/solutions/s19_p11_nsgeo_rad19_k11241.txt` | delete | not a record: 19 > 17 stages |
| 11 | 19 | T | 5 KB | G103 | `search/solutions/s19_p11_nsgeo_rad19_k4529.txt` | delete | not a record: 19 > 17 stages |
| 11 | 19 | T | 13 KB | G104 | `analysis/certify19/points/sol_nsgeo_rad19_p11_o12333444_q5_seq345112345_u012_k7482_mp70.txt` | delete | not a record: 19 > 17 stages |
| 11 | 19 | T | 5 KB | G104 | `search/solutions/s19_p11_nsgeo_rad19_k7482.txt` | delete | not a record: 19 > 17 stages |
| 11 | 19 | T | 6 KB | G92 | `cgpt/endpoint-order11.txt` | delete | not a record: 19 > 17 stages |
| 11 | 19 | T | 7 KB | G92 | `realization/nonlinear/build/methods/order11_s19.txt` | delete | not a record: 19 > 17 stages |
| 11 | 19 | T | 21 KB | G93 | `analysis/certify19/points/lob19_k13786_struct110.txt` | delete | not a record: 19 > 17 stages |
| 11 | 19 | T | 5 KB | G93 | `search/solutions/s19_p11_nsgeo_lob19_k13786.txt` | delete | not a record: 19 > 17 stages |
| 11 | 19 | T | 21 KB | G94 | `analysis/certify19/points/lob19_k15557_struct110.txt` | delete | not a record: 19 > 17 stages |
| 11 | 19 | T | 5 KB | G94 | `search/solutions/s19_p11_nsgeo_lob19_k15557.txt` | delete | not a record: 19 > 17 stages |
| 11 | 19 | T | 21 KB | G95 | `analysis/certify19/points/lob19_k15570_struct110.txt` | delete | not a record: 19 > 17 stages |
| 11 | 19 | T | 5 KB | G95 | `search/solutions/s19_p11_nsgeo_lob19_k15570.txt` | delete | not a record: 19 > 17 stages |
| 11 | 19 | T | 21 KB | G96 | `analysis/certify19/points/lob19_k2909_struct110.txt` | delete | not a record: 19 > 17 stages |
| 11 | 19 | T | 5 KB | G96 | `search/solutions/s19_p11_nsgeo_lob19_k2909.txt` | delete | not a record: 19 > 17 stages |
| 11 | 19 | T | 21 KB | G97 | `analysis/certify19/points/lob19_k5369_struct110.txt` | delete | not a record: 19 > 17 stages |
| 11 | 19 | T | 13 KB | G97 | `analysis/certify19/points/sol_nsgeo_lob19_p11_o1233344_q5_seq3451122345_u012_k5369_mp70.txt` | delete | not a record: 19 > 17 stages |
| 11 | 19 | T | 5 KB | G97 | `search/solutions/s19_p11_nsgeo_lob19_k5369.txt` | delete | not a record: 19 > 17 stages |
| 11 | 19 | T | 21 KB | G98 | `analysis/certify19/points/lob19_k5603_struct110.txt` | delete | not a record: 19 > 17 stages |
| 11 | 19 | T | 5 KB | G98 | `search/solutions/s19_p11_nsgeo_lob19_k5603.txt` | delete | not a record: 19 > 17 stages |
| 11 | 19 | T | 21 KB | G99 | `analysis/certify19/points/lob19_k7050_struct110.txt` | delete | not a record: 19 > 17 stages |
| 11 | 19 | T | 5 KB | G99 | `search/solutions/s19_p11_nsgeo_lob19_k7050.txt` | delete | not a record: 19 > 17 stages |
| 11 | 20 | T | 6 KB | G105 | `realization/nonlinear/build/methods/order11.txt` | delete | not a record: 20 > 17 stages |
| 11 | 20 | T | 5 KB | G106 | `search/solutions/s20_p11_nsgeo_rad20_k321.txt` | delete | not a record: 20 > 17 stages |
| 11 | 20 | T | 5 KB | G107 | `search/solutions/s20_p11_nsgeo_rad20s1_k121.txt` | delete | not a record: 20 > 17 stages |
| 11 | 20 | T | 5 KB | G108 | `search/solutions/s20_p11_nsgeo_rad20_k10.txt` | delete | not a record: 20 > 17 stages |
| 11 | 20 | T | 22 KB | G108 | `search/solutions/s20_p11_rad20_k10_hp130.txt` | delete | not a record: 20 > 17 stages |
| 11 | 21 | T | 5 KB | G109 | `search/solutions/s21_p11_nsgeo_lob21_k125.txt` | delete | not a record: 21 > 17 stages |
| 11 | 21 | T | 5 KB | G110 | `search/solutions/s21_p11_nsgeo_lob21_k92.txt` | delete | not a record: 21 > 17 stages |
| 11 | 21 | T | 6 KB | G111 | `search/solutions/s21_p11_nsgeo_rad21_k140.txt` | delete | not a record: 21 > 17 stages |
| 11 | 21 | T | 5 KB | G112 | `search/solutions/s21_p11_nsgeo_rad21_k81.txt` | delete | not a record: 21 > 17 stages |
| 11 | 21 | T | 5 KB | G113 | `search/solutions/s21_p11_nsgeo_rad21_k23.txt` | delete | not a record: 21 > 17 stages |
| 11 | 21 | T | 24 KB | G113 | `search/solutions/s21_p11_rad21_k23_hp130.txt` | delete | not a record: 21 > 17 stages |
| 11 | 23 | T | 6 KB | G114 | `search/solutions/s23_p11_nsgeo_lob23_k54.txt` | delete | not a record: 23 > 17 stages |
| 11 | 23 | T | 6 KB | G115 | `search/solutions/s23_p11_nsgeo_lob23_k8.txt` | delete | not a record: 23 > 17 stages |
| 12 | 19 | U | 5 KB | G116 | `realization/one_more/order12_nonlinear/tmp/cand_double.txt` | delete | scratch: double-precision start, 2.6e-4 from s19_p12_first; valid only to float64 [N: max order-12 residual 5.4e-8] |
| 12 | 19 | U | 23 KB | G117 | `realization/one_more/order12_opt/tmp/try1.txt` | move | to `search/solutions/s19_p12_realization_opt_try1.txt` |
| 12 | 19 | T | 23 KB | G118 | `search/solutions/s19_p12_realization_balanced.txt` | keep |  |
| 12 | 19 | T | 23 KB | G118 | `realization/moderate/explicit3/data/s19_p12_balanced.txt` | delete | copy of `search/solutions/s19_p12_realization_balanced.txt` (byte-identical) |
| 12 | 19 | T | 23 KB | G118 | `realization/moderate/explicit4/data/s19_p12_balanced.txt` | delete | copy of `search/solutions/s19_p12_realization_balanced.txt` (byte-identical) |
| 12 | 19 | U | 23 KB | G118 | `realization/moderate/explicit5/data/s19_p12_balanced.txt` | delete | copy of `search/solutions/s19_p12_realization_balanced.txt` (byte-identical) |
| 12 | 19 | U | 23 KB | G118 | `realization/moderate/explicit6/data/s19_p12_balanced.txt` | delete | copy of `search/solutions/s19_p12_realization_balanced.txt` (byte-identical) |
| 12 | 19 | U | 23 KB | G118 | `realization/moderate/explicit7/data/s19_p12_balanced.txt` | delete | copy of `search/solutions/s19_p12_realization_balanced.txt` (byte-identical) |
| 12 | 19 | T | 23 KB | G118 | `realization/one_more/order12_opt/methods/s19_p12_balanced.txt` | delete | copy of `search/solutions/s19_p12_realization_balanced.txt` (byte-identical) |
| 12 | 19 | T | 23 KB | G119 | `realization/checks/one_more_order12_nonlinear/cert_s19_p12_first.txt` | move | to `search/solutions/s19_p12_realization_first.txt` (replaces the lower-precision file of that name) |
| 12 | 19 | T | 20 KB | G119 | `realization/moderate/explicit3/data/s19_p12_first.txt` | delete | copy of `search/solutions/s19_p12_realization_first.txt` (same method, 100 digits here) |
| 12 | 19 | T | 20 KB | G119 | `realization/moderate/explicit4/data/s19_p12_first.txt` | delete | copy of `search/solutions/s19_p12_realization_first.txt` (same method, 100 digits here) |
| 12 | 19 | U | 20 KB | G119 | `realization/moderate/explicit5/data/s19_p12_first.txt` | delete | copy of `search/solutions/s19_p12_realization_first.txt` (same method, 100 digits here) |
| 12 | 19 | U | 20 KB | G119 | `realization/moderate/explicit6/data/s19_p12_first.txt` | delete | copy of `search/solutions/s19_p12_realization_first.txt` (same method, 100 digits here) |
| 12 | 19 | U | 20 KB | G119 | `realization/moderate/explicit7/data/s19_p12_first.txt` | delete | copy of `search/solutions/s19_p12_realization_first.txt` (same method, 100 digits here) |
| 12 | 19 | T | 20 KB | G119 | `realization/one_more/order12_nonlinear/methods/s19_p12_first.txt` | delete | copy of `search/solutions/s19_p12_realization_first.txt` (same method, 100 digits here) |
| 12 | 19 | T | 20 KB | G119 | `search/solutions/s19_p12_realization_first.txt` | delete | content replaced by the more accurate copy (path kept) |
| 12 | 19 | T | 23 KB | G120 | `search/solutions/s19_p12_realization_minerr.txt` | keep |  |
| 12 | 19 | T | 23 KB | G120 | `realization/moderate/explicit3/data/s19_p12_minerr.txt` | delete | copy of `search/solutions/s19_p12_realization_minerr.txt` (byte-identical) |
| 12 | 19 | T | 23 KB | G120 | `realization/moderate/explicit4/data/s19_p12_minerr.txt` | delete | copy of `search/solutions/s19_p12_realization_minerr.txt` (byte-identical) |
| 12 | 19 | U | 23 KB | G120 | `realization/moderate/explicit5/data/s19_p12_minerr.txt` | delete | copy of `search/solutions/s19_p12_realization_minerr.txt` (byte-identical) |
| 12 | 19 | U | 23 KB | G120 | `realization/moderate/explicit6/data/s19_p12_minerr.txt` | delete | copy of `search/solutions/s19_p12_realization_minerr.txt` (byte-identical) |
| 12 | 19 | U | 23 KB | G120 | `realization/moderate/explicit7/data/s19_p12_minerr.txt` | delete | copy of `search/solutions/s19_p12_realization_minerr.txt` (byte-identical) |
| 12 | 19 | T | 23 KB | G120 | `realization/one_more/order12_opt/methods/s19_p12_minerr.txt` | delete | copy of `search/solutions/s19_p12_realization_minerr.txt` (byte-identical) |
| 12 | 19 | T | 23 KB | G121 | `realization/checks/one_more_order12_nonlinear/cert_s19_p12_small.txt` | move | to `search/solutions/s19_p12_realization_small.txt` (replaces the lower-precision file of that name) |
| 12 | 19 | T | 20 KB | G121 | `realization/moderate/explicit3/data/s19_p12_small.txt` | delete | copy of `search/solutions/s19_p12_realization_small.txt` (same method, 100 digits here) |
| 12 | 19 | T | 20 KB | G121 | `realization/moderate/explicit4/data/s19_p12_small.txt` | delete | copy of `search/solutions/s19_p12_realization_small.txt` (same method, 100 digits here) |
| 12 | 19 | U | 20 KB | G121 | `realization/moderate/explicit5/data/s19_p12_small.txt` | delete | copy of `search/solutions/s19_p12_realization_small.txt` (same method, 100 digits here) |
| 12 | 19 | U | 20 KB | G121 | `realization/moderate/explicit6/data/s19_p12_small.txt` | delete | copy of `search/solutions/s19_p12_realization_small.txt` (same method, 100 digits here) |
| 12 | 19 | U | 20 KB | G121 | `realization/moderate/explicit7/data/s19_p12_small.txt` | delete | copy of `search/solutions/s19_p12_realization_small.txt` (same method, 100 digits here) |
| 12 | 19 | T | 20 KB | G121 | `realization/one_more/order12_nonlinear/methods/s19_p12_small.txt` | delete | copy of `search/solutions/s19_p12_realization_small.txt` (same method, 100 digits here) |
| 12 | 19 | T | 20 KB | G121 | `search/solutions/s19_p12_realization_small.txt` | delete | content replaced by the more accurate copy (path kept) |
| 12 | 19 | T | 23 KB | G122 | `search/solutions/s19_p12_realization_smallcoef.txt` | keep |  |
| 12 | 19 | U | 23 KB | G122 | `realization/moderate/explicit17to21/data/s19_p12_smallcoef.txt` | delete | copy of `search/solutions/s19_p12_realization_smallcoef.txt` (byte-identical) |
| 12 | 19 | U | 23 KB | G122 | `realization/moderate/explicit20b/data/s19_p12_smallcoef.txt` | delete | copy of `search/solutions/s19_p12_realization_smallcoef.txt` (byte-identical) |
| 12 | 19 | U | 23 KB | G122 | `realization/moderate/explicit20to22/data/s19_p12_smallcoef.txt` | delete | copy of `search/solutions/s19_p12_realization_smallcoef.txt` (byte-identical) |
| 12 | 19 | T | 23 KB | G122 | `realization/moderate/explicit3/data/s19_p12_smallcoef.txt` | delete | copy of `search/solutions/s19_p12_realization_smallcoef.txt` (byte-identical) |
| 12 | 19 | T | 23 KB | G122 | `realization/moderate/explicit4/data/s19_p12_smallcoef.txt` | delete | copy of `search/solutions/s19_p12_realization_smallcoef.txt` (byte-identical) |
| 12 | 19 | U | 23 KB | G122 | `realization/moderate/explicit5/data/s19_p12_smallcoef.txt` | delete | copy of `search/solutions/s19_p12_realization_smallcoef.txt` (byte-identical) |
| 12 | 19 | U | 23 KB | G122 | `realization/moderate/explicit6/data/s19_p12_smallcoef.txt` | delete | copy of `search/solutions/s19_p12_realization_smallcoef.txt` (byte-identical) |
| 12 | 19 | U | 23 KB | G122 | `realization/moderate/explicit7/data/s19_p12_smallcoef.txt` | delete | copy of `search/solutions/s19_p12_realization_smallcoef.txt` (byte-identical) |
| 12 | 19 | T | 23 KB | G122 | `realization/one_more/order12_opt/methods/s19_p12_smallcoef.txt` | delete | copy of `search/solutions/s19_p12_realization_smallcoef.txt` (byte-identical) |
| 12 | 22 | U | 15 KB | G123 | `realization/nonlinear/build/tmp/o12_1000.txt` | delete | not a record: 22 > 19 stages |
| 12 | 22 | U | 14 KB | G124 | `realization/nonlinear/build/tmp/o12_1200.txt` | delete | not a record: 22 > 19 stages |
| 12 | 22 | U | 13 KB | G125 | `realization/nonlinear/build/tmp/o12_200.txt` | delete | not a record: 22 > 19 stages |
| 12 | 22 | U | 12 KB | G126 | `realization/nonlinear/build/tmp/o12_2000.txt` | delete | not a record: 22 > 19 stages |
| 12 | 22 | U | 13 KB | G127 | `realization/nonlinear/build/tmp/o12_2150.txt` | delete | not a record: 22 > 19 stages |
| 12 | 22 | U | 13 KB | G128 | `realization/nonlinear/build/tmp/o12_2300.txt` | delete | not a record: 22 > 19 stages |
| 12 | 22 | U | 14 KB | G129 | `realization/nonlinear/build/tmp/o12_2450.txt` | delete | not a record: 22 > 19 stages |
| 12 | 22 | U | 11 KB | G130 | `realization/nonlinear/build/tmp/o12_2600.txt` | delete | not a record: 22 > 19 stages |
| 12 | 22 | U | 9 KB | G131 | `realization/nonlinear/build/tmp/o12_2750.txt` | delete | not a record: 22 > 19 stages |
| 12 | 22 | U | 12 KB | G132 | `realization/nonlinear/build/tmp/o12_2900.txt` | delete | not a record: 22 > 19 stages |
| 12 | 22 | U | 11 KB | G133 | `realization/nonlinear/build/tmp/o12_3200.txt` | delete | not a record: 22 > 19 stages |
| 12 | 22 | U | 12 KB | G134 | `realization/nonlinear/build/tmp/o12_3350.txt` | delete | not a record: 22 > 19 stages |
| 12 | 22 | U | 14 KB | G135 | `realization/nonlinear/build/tmp/o12_3650.txt` | delete | not a record: 22 > 19 stages |
| 12 | 22 | U | 10 KB | G136 | `realization/nonlinear/build/tmp/o12_3800.txt` | delete | not a record: 22 > 19 stages |
| 12 | 22 | U | 14 KB | G137 | `realization/nonlinear/build/tmp/o12_400.txt` | delete | not a record: 22 > 19 stages |
| 12 | 22 | U | 15 KB | G138 | `realization/nonlinear/build/tmp/o12_4100.txt` | delete | not a record: 22 > 19 stages |
| 12 | 22 | U | 13 KB | G139 | `realization/nonlinear/build/tmp/o12_4250.txt` | delete | not a record: 22 > 19 stages |
| 12 | 22 | U | 12 KB | G140 | `realization/nonlinear/build/tmp/o12_4400.txt` | delete | not a record: 22 > 19 stages |
| 12 | 22 | U | 13 KB | G141 | `realization/nonlinear/build/tmp/o12_4550.txt` | delete | not a record: 22 > 19 stages |
| 12 | 22 | U | 11 KB | G142 | `realization/nonlinear/build/tmp/o12_4700.txt` | delete | not a record: 22 > 19 stages |
| 12 | 22 | U | 12 KB | G143 | `realization/nonlinear/build/tmp/o12_4850.txt` | delete | not a record: 22 > 19 stages |
| 12 | 22 | U | 14 KB | G144 | `realization/nonlinear/build/tmp/o12_5000.txt` | delete | not a record: 22 > 19 stages |
| 12 | 22 | U | 11 KB | G145 | `realization/nonlinear/build/tmp/o12_5150.txt` | delete | not a record: 22 > 19 stages |
| 12 | 22 | U | 11 KB | G146 | `realization/nonlinear/build/tmp/o12_5300.txt` | delete | not a record: 22 > 19 stages |
| 12 | 22 | U | 12 KB | G147 | `realization/nonlinear/build/tmp/o12_5450.txt` | delete | not a record: 22 > 19 stages |
| 12 | 22 | U | 14 KB | G148 | `realization/nonlinear/build/tmp/o12_5750.txt` | delete | not a record: 22 > 19 stages |
| 12 | 22 | U | 12 KB | G149 | `realization/nonlinear/build/tmp/o12_5900.txt` | delete | not a record: 22 > 19 stages |
| 12 | 22 | U | 13 KB | G150 | `realization/nonlinear/build/tmp/o12_600.txt` | delete | not a record: 22 > 19 stages |
| 12 | 22 | U | 14 KB | G151 | `realization/nonlinear/build/tmp/o12_6050.txt` | delete | not a record: 22 > 19 stages |
| 12 | 22 | U | 14 KB | G152 | `realization/nonlinear/build/tmp/o12_6200.txt` | delete | not a record: 22 > 19 stages |
| 12 | 22 | U | 13 KB | G153 | `realization/nonlinear/build/tmp/o12_6350.txt` | delete | not a record: 22 > 19 stages |
| 12 | 22 | U | 15 KB | G154 | `realization/nonlinear/build/tmp/o12_6500.txt` | delete | not a record: 22 > 19 stages |
| 12 | 22 | U | 15 KB | G155 | `realization/nonlinear/build/tmp/o12_800.txt` | delete | not a record: 22 > 19 stages |
| 12 | 22 | T | 11 KB | G156 | `realization/nonlinear/build/methods/order12.txt` | delete | not a record: 22 > 19 stages |
| 12 | 22 | U | 11 KB | G156 | `realization/nonlinear/build/tmp/o12_5600.txt` | delete | not a record: 22 > 19 stages |
| 12 | 22 | U | 11 KB | G156 | `realization/nonlinear/build/tmp/o12chk.txt` | delete | not a record: 22 > 19 stages |
| 12 | 23 | U | 11 KB | G157 | `realization/nonlinear/build/tmp/o12_3050.txt` | delete | not a record: 23 > 19 stages |
| 12 | 23 | U | 11 KB | G158 | `realization/nonlinear/build/tmp/o12_3500.txt` | delete | not a record: 23 > 19 stages |
| 12 | 23 | U | 14 KB | G159 | `realization/nonlinear/build/tmp/o12_3950.txt` | delete | not a record: 23 > 19 stages |
| 12 | 25 | U | 23 KB | G160 | `realization/one_more/order12_opt/tmp/feagin12.txt` | delete | not a record: 25 > 19 stages |
| 12 | 29 | U | 22 KB | G161 | `realization/one_more/order12_opt/tmp/ono12.txt` | delete | not a record: 29 > 19 stages |
| 13 | 22 | T | 29 KB | G162 | `search/solutions/s22_p13_realization_first.txt` | keep |  |
| 13 | 22 | T | 31 KB | G162 | `realization/checks/order13_nonlinear/cert_s22_p13_first.txt` | delete | copy of `search/solutions/s22_p13_realization_first.txt` (same method, 110 digits here) |
| 13 | 22 | U | 29 KB | G162 | `realization/moderate/explicit5/data/s22_p13_first.txt` | delete | copy of `search/solutions/s22_p13_realization_first.txt` (byte-identical) |
| 13 | 22 | U | 29 KB | G162 | `realization/moderate/explicit6/data/s22_p13_first.txt` | delete | copy of `search/solutions/s22_p13_realization_first.txt` (byte-identical) |
| 13 | 22 | U | 29 KB | G162 | `realization/moderate/explicit7/data/s22_p13_first.txt` | delete | copy of `search/solutions/s22_p13_realization_first.txt` (byte-identical) |
| 13 | 22 | T | 29 KB | G162 | `realization/one_more/order13_nonlinear/methods/s22_p13_first.txt` | delete | copy of `search/solutions/s22_p13_realization_first.txt` (byte-identical) |
| 13 | 26 | T | 40 KB | G163 | `realization/nonlinear/build/methods/order13.txt` | delete | not a record: 26 > 22 stages |
| 14 | 25 | T | 39 KB | G164 | `realization/one_more/order13_14_opt/methods/s25_p14_medium.txt` | move | to `search/solutions/s25_p14_realization_medium.txt` |
| 14 | 25 | T | 39 KB | G164 | `realization/moderate/explicit4/data/s25_p14_medium.txt` | delete | copy of `search/solutions/s25_p14_realization_medium.txt` (byte-identical) |
| 14 | 25 | U | 39 KB | G164 | `realization/moderate/explicit5/data/s25_p14_medium.txt` | delete | copy of `search/solutions/s25_p14_realization_medium.txt` (byte-identical) |
| 14 | 25 | U | 39 KB | G164 | `realization/moderate/explicit6/data/s25_p14_medium.txt` | delete | copy of `search/solutions/s25_p14_realization_medium.txt` (byte-identical) |
| 14 | 25 | U | 39 KB | G164 | `realization/moderate/explicit7/data/s25_p14_medium.txt` | delete | copy of `search/solutions/s25_p14_realization_medium.txt` (byte-identical) |
| 14 | 25 | T | 39 KB | G165 | `realization/one_more/order13_14_opt/methods/s25_p14_minerr.txt` | move | to `search/solutions/s25_p14_realization_minerr.txt` |
| 14 | 25 | T | 39 KB | G165 | `realization/moderate/explicit4/data/s25_p14_minerr.txt` | delete | copy of `search/solutions/s25_p14_realization_minerr.txt` (byte-identical) |
| 14 | 25 | U | 39 KB | G165 | `realization/moderate/explicit5/data/s25_p14_minerr.txt` | delete | copy of `search/solutions/s25_p14_realization_minerr.txt` (byte-identical) |
| 14 | 25 | U | 39 KB | G165 | `realization/moderate/explicit6/data/s25_p14_minerr.txt` | delete | copy of `search/solutions/s25_p14_realization_minerr.txt` (byte-identical) |
| 14 | 25 | T | 39 KB | G165 | `realization/moderate/explicit7/data/s25_p14_minerr.txt` | delete | copy of `search/solutions/s25_p14_realization_minerr.txt` (byte-identical) |
| 14 | 25 | T | 39 KB | G166 | `realization/one_more/order13_14_opt/methods/s25_p14_smallcoef.txt` | move | to `search/solutions/s25_p14_realization_smallcoef.txt` |
| 14 | 25 | U | 39 KB | G166 | `realization/moderate/explicit17to21/data/s25_p14_smallcoef.txt` | delete | copy of `search/solutions/s25_p14_realization_smallcoef.txt` (byte-identical) |
| 14 | 25 | T | 39 KB | G166 | `realization/moderate/explicit3/data/s25_p14_smallcoef.txt` | delete | copy of `search/solutions/s25_p14_realization_smallcoef.txt` (byte-identical) |
| 14 | 25 | T | 39 KB | G166 | `realization/moderate/explicit4/data/s25_p14_smallcoef.txt` | delete | copy of `search/solutions/s25_p14_realization_smallcoef.txt` (byte-identical) |
| 14 | 25 | U | 39 KB | G166 | `realization/moderate/explicit5/data/s25_p14_smallcoef.txt` | delete | copy of `search/solutions/s25_p14_realization_smallcoef.txt` (byte-identical) |
| 14 | 25 | U | 39 KB | G166 | `realization/moderate/explicit6/data/s25_p14_smallcoef.txt` | delete | copy of `search/solutions/s25_p14_realization_smallcoef.txt` (byte-identical) |
| 14 | 25 | U | 39 KB | G166 | `realization/moderate/explicit7/data/s25_p14_smallcoef.txt` | delete | copy of `search/solutions/s25_p14_realization_smallcoef.txt` (byte-identical) |
| 14 | 25 | T | 39 KB | G167 | `realization/one_more/order14_nonlinear2/methods/s25_p14_smaller.txt` | move | to `search/solutions/s25_p14_realization_smaller.txt` |
| 14 | 25 | T | 39 KB | G167 | `realization/checks/order14_nonlinear/cert_s25_p14_smaller.txt` | delete | copy of `search/solutions/s25_p14_realization_smaller.txt` (same method, 110 digits here) |
| 14 | 25 | U | 39 KB | G168 | `realization/one_more/order14_nonlinear2/tmp/m_13510.txt` | delete | scratch: tmp point (other parameters than s25_p14_first) [N: max order-14 residual 1.1e-6 in float64, control 1.5e-9] |
| 14 | 25 | T | 39 KB | G169 | `realization/one_more/order14_nonlinear2/methods/s25_p14_first.txt` | move | to `search/solutions/s25_p14_realization_first.txt` |
| 14 | 25 | T | 39 KB | G169 | `realization/checks/order14_nonlinear/cert_s25_p14_first.txt` | delete | copy of `search/solutions/s25_p14_realization_first.txt` (same method, 111 digits here) |
| 14 | 25 | U | 39 KB | G169 | `realization/one_more/order14_nonlinear2/tmp/m_1728.txt` | delete | copy of `search/solutions/s25_p14_realization_first.txt` (same method, 110 digits here) |
| 14 | 25 | U | 82 KB | G170 | `realization/checks/order14_nonlinear/tmp/small240.txt` | move | to `search/solutions/s25_p14_realization_small.txt` (replaces the lower-precision file of that name) |
| 14 | 25 | T | 39 KB | G170 | `realization/checks/order14_nonlinear/cert_s25_p14_small.txt` | delete | copy of `search/solutions/s25_p14_realization_small.txt` (same method, 110 digits here) |
| 14 | 25 | T | 39 KB | G170 | `realization/one_more/order14_nonlinear2/methods/s25_p14_small.txt` | delete | copy of `search/solutions/s25_p14_realization_small.txt` (same method, 110 digits here) |
| 14 | 25 | U | 39 KB | G170 | `realization/one_more/order14_nonlinear2/tmp/ctl.txt` | delete | copy of `search/solutions/s25_p14_realization_small.txt` (same method, 110 digits here) |
| 14 | 25 | T | 39 KB | G170 | `search/solutions/s25_p14_realization_small.txt` | delete | content replaced by the more accurate copy (path kept) |
| 14 | 29 | T | 0.1 MB | G171 | `realization/nonlinear/build/methods/order14.txt` | delete | not a record: 29 > 25 stages |
| 14 | 35 | U | 43 KB | G172 | `realization/one_more/order13_14_opt/tmp/feagin14.txt` | delete | not a record: 35 > 25 stages |
| 15 | 28 | T | 57 KB | G173 | `realization/checks/order15_28/cert_s28_p15.txt` | move | to `search/solutions/s28_p15_realization_first.txt` |
| 15 | 28 | T | 57 KB | G173 | `realization/moderate/explicit4/data/cert_s28_p15.txt` | delete | copy of `search/solutions/s28_p15_realization_first.txt` (byte-identical) |
| 15 | 28 | U | 57 KB | G173 | `realization/moderate/explicit5/data/cert_s28_p15.txt` | delete | copy of `search/solutions/s28_p15_realization_first.txt` (byte-identical) |
| 15 | 28 | T | 51 KB | G173 | `realization/one_more/order15/methods/s28_p15_first.txt` | delete | copy of `search/solutions/s28_p15_realization_first.txt` (same method, 115 digits here) |
| 15 | 28 | U | 50 KB | G173 | `realization/one_more/order15/tmp/control.txt` | delete | copy of `search/solutions/s28_p15_realization_first.txt` (same method, 115 digits here) |
| 15 | 28 | U | 45 KB | G173 | `realization/one_more/order15/tmp/m28a.txt` | delete | copy of `search/solutions/s28_p15_realization_first.txt` (same method, 100 digits here) |
| 15 | 29 | T | 51 KB | G174 | `cgpt/s29-p15-rational-opening.txt` | delete | not a record: 29 > 28 stages |
| 15 | 29 | T | 53 KB | G175 | `realization/one_more/order15/methods/s29_p15_first.txt` | delete | not a record: 29 > 28 stages |
| 15 | 29 | U | 26 KB | G176 | `realization/one_more/order15/tmp/t1.txt` | delete | not a record: 29 > 28 stages |
| 15 | 29 | U | 26 KB | G177 | `realization/one_more/order15/tmp/t2a.txt` | delete | not a record: 29 > 28 stages |
| 15 | 30 | T | 32 KB | G178 | `realization/moderate/explicit2/methods/erk15_30_a.txt` | delete | not a record: 30 > 28 stages |
| 15 | 30 | T | 31 KB | G179 | `realization/moderate/explicit2/methods/erk15_30_b.txt` | delete | not a record: 30 > 28 stages |
| 15 | 30 | T | 38 KB | G180 | `realization/moderate/cert15/erk15_30_cert.txt` | delete | not a record: 30 > 28 stages |
| 15 | 30 | T | 38 KB | G180 | `search/solutions/s30_p15_realization_cert.txt` | delete | not a record: 30 > 28 stages |
| 15 | 30 | T | 43 KB |  | `realization/moderate/cert15/enclosures.txt` | delete | not a record: 30 > 28 stages |
| 15 | 30 | U | 43 KB |  | `realization/moderate/cert15/tmp/n5.txt` | delete | not a record: 30 > 28 stages |
| 15 | 30 | U | 44 KB |  | `realization/moderate/cert15/tmp/o3.txt` | delete | not a record: 30 > 28 stages |
| 15 | 30 | U | 44 KB |  | `realization/moderate/cert15/tmp/o5.txt` | delete | not a record: 30 > 28 stages |
| 16 | 31 | T | 67 KB | G181 | `realization/one_more/order16_31/methods/s31_p16_first.txt` | move | to `search/solutions/s31_p16_realization_first.txt` |
| 16 | 31 | U | 67 KB | G181 | `realization/checks/order17_exact/tmp/copy/realization/one_more/order16_31/tmp/control.txt` | delete | copy of `search/solutions/s31_p16_realization_first.txt` (same method, 116 digits here) |
| 16 | 31 | T | 67 KB | G181 | `realization/moderate/explicit4/data/s31_p16_first.txt` | delete | copy of `search/solutions/s31_p16_realization_first.txt` (byte-identical) |
| 16 | 31 | U | 67 KB | G181 | `realization/moderate/explicit5/data/s31_p16_first.txt` | delete | copy of `search/solutions/s31_p16_realization_first.txt` (byte-identical) |
| 16 | 31 | U | 67 KB | G181 | `realization/moderate/explicit6/data/s31_p16_first.txt` | delete | copy of `search/solutions/s31_p16_realization_first.txt` (byte-identical) |
| 16 | 31 | U | 67 KB | G181 | `realization/moderate/explicit7/data/s31_p16_first.txt` | delete | copy of `search/solutions/s31_p16_realization_first.txt` (byte-identical) |
| 16 | 31 | U | 67 KB | G181 | `realization/one_more/order16_31/tmp/control.txt` | delete | copy of `search/solutions/s31_p16_realization_first.txt` (same method, 116 digits here) |
| 16 | 32 | T | 68 KB | G182 | `realization/moderate/explicit4/data/s32_p16_first.txt` | delete | not a record: 32 > 31 stages |
| 16 | 32 | U | 68 KB | G182 | `realization/moderate/explicit6/data/s32_p16_first.txt` | delete | not a record: 32 > 31 stages |
| 16 | 32 | U | 68 KB | G182 | `realization/moderate/explicit7/data/s32_p16_first.txt` | delete | not a record: 32 > 31 stages |
| 16 | 32 | T | 68 KB | G182 | `realization/one_more/order16/methods/s32_p16_first.txt` | delete | not a record: 32 > 31 stages |
| 17 | 35 | U | 0.2 MB | G183 | `realization/checks/order17_exact/tmp/s35_a_300.txt` | move | to `search/solutions/s35_p17_realization_a.txt` |
| 17 | 35 | T | 81 KB | G183 | `realization/one_more/order17c/methods/s35_p17_a.txt` | delete | copy of `search/solutions/s35_p17_realization_a.txt` (same method, 111 digits here) |
| 17 | 35 | U | 0.2 MB | G184 | `realization/checks/order17_exact/tmp/s35_b_300.txt` | move | to `search/solutions/s35_p17_realization_b.txt` |
| 17 | 35 | T | 81 KB | G184 | `realization/one_more/order17c/methods/s35_p17_b.txt` | delete | copy of `search/solutions/s35_p17_realization_b.txt` (same method, 111 digits here) |
| 17 | 35 | U | 0.2 MB | G185 | `realization/checks/order17_exact/tmp/s35_c_300.txt` | move | to `search/solutions/s35_p17_realization_c.txt` |
| 17 | 35 | T | 81 KB | G185 | `realization/one_more/order17c/methods/s35_p17_c.txt` | delete | copy of `search/solutions/s35_p17_realization_c.txt` (same method, 111 digits here) |
| 17 | 35 | U | 0.2 MB | G186 | `realization/checks/order17_exact/tmp/s35_first_300.txt` | move | to `search/solutions/s35_p17_realization_first.txt` |
| 17 | 35 | T | 81 KB | G186 | `realization/one_more/order17c/methods/s35_p17_first.txt` | delete | copy of `search/solutions/s35_p17_realization_first.txt` (same method, 111 digits here) |
| 17 | 35 | U | 81 KB | G187 | `realization/checks/order17_exact/tmp/copy/realization/one_more/order17c/tmp/fail1.txt` | delete | scratch: copy of order17c/tmp/fail1.txt |
| 17 | 35 | U | 81 KB | G187 | `realization/one_more/order17c/tmp/fail1.txt` | delete | scratch: tmp point of the order17c family; order 17 not verified here [N: order <= 12 residual 5e-31 at 40 digits] |
| 17 | 35 | U | 81 KB | G188 | `realization/checks/order17_exact/tmp/copy/realization/one_more/order17c/tmp/s35_a.txt` | delete | scratch: copy of order17c/tmp/s35_a.txt |
| 17 | 35 | U | 81 KB | G188 | `realization/one_more/order17c/tmp/s35_a.txt` | delete | scratch: tmp point of the order17c family (not s35_p17_a); order 17 not verified [N: order <= 12 residual 1e-29] |
| 17 | 36 | T | 87 KB | G189 | `realization/one_more/order17b/methods/s36_p17_a.txt` | delete | not a record: 36 > 35 stages |
| 17 | 36 | T | 87 KB | G190 | `realization/one_more/order17b/methods/s36_p17_b.txt` | delete | not a record: 36 > 35 stages |
| 17 | 36 | T | 87 KB | G191 | `realization/one_more/order17b/methods/s36_p17_first.txt` | delete | not a record: 36 > 35 stages |
| 17 | 37 | T | 49 KB | G192 | `realization/moderate/explicit2/methods/erk17_37_a.txt` | delete | not a record: 37 > 35 stages |
| 18 | 39 | T | 99 KB | G193 | `realization/moderate/explicit18two/methods/s39_p18_first.txt` | move | to `search/solutions/s39_p18_realization_first.txt` |
| 18 | 40 | T | 61 KB | G194 | `cgpt/exact-stage-gaps/s40-p18.txt` | delete | not a record: 40 > 39 stages |
| 18 | 40 | T | 57 KB | G195 | `realization/moderate/explicit17to21/methods/s18_40_a.txt` | delete | not a record: 40 > 39 stages |
| 18 | 41 | U | 61 KB | G196 | `realization/moderate/explicit17to21/methods/t18_41.txt` | delete | not a record: 41 > 39 stages |
| 18 | 41 | T | 61 KB | G197 | `realization/moderate/explicit2/methods/erk18_41_a.txt` | delete | not a record: 41 > 39 stages |
| 19 | 43 | T | 0.1 MB | G198 | `realization/moderate/explicit19two/methods/s43_p19_first.txt` | move | to `search/solutions/s43_p19_realization_first.txt` |
| 19 | 44 | T | 74 KB | G199 | `cgpt/exact-stage-gaps/s44-p19.txt` | delete | not a record: 44 > 43 stages |
| 19 | 44 | T | 70 KB | G200 | `realization/moderate/explicit17to21/methods/s19_44_a.txt` | delete | not a record: 44 > 43 stages |
| 19 | 45 | T | 74 KB | G201 | `realization/moderate/explicit2/methods/erk19_45_a.txt` | delete | not a record: 45 > 43 stages |
| 20 | 47 | T | 99 KB | G202 | `cgpt/certify-17-20-23/s47-p20.txt` | move later (HOLD) | to `search/solutions/s47_p20_cgpt.txt` |
| 20 | 47 | T | 0.1 MB | G202 | `realization/checks/explicit34_b/methods/s20_47_a_110d.txt` | delete | copy of `search/solutions/s47_p20_cgpt.txt` (same method, 110 digits here) |
| 20 | 47 | U | 0.3 MB | G202 | `realization/checks/orders20_23_exact/tmp/s47_310.txt` | delete | copy of `search/solutions/s47_p20_cgpt.txt` (same method, 310 digits here) |
| 20 | 47 | T | 94 KB | G202 | `realization/moderate/explicit20b/methods/s20_47_a.txt` | delete later (HOLD) | copy of `search/solutions/s47_p20_cgpt.txt` (same method, 80 digits here) |
| 20 | 48 | T | 84 KB | G203 | `realization/moderate/explicit17to21/methods/s20_48_a.txt` | delete | not a record: 48 > 47 stages |
| 20 | 49 | T | 93 KB | G204 | `cgpt/exact-stage-gaps/s49-p20.txt` | delete | not a record: 49 > 47 stages |
| 20 | 49 | T | 90 KB | G205 | `realization/moderate/explicit2/methods/erk20_49_a.txt` | delete | not a record: 49 > 47 stages |
| 20 | 50 | T | 93 KB | G206 | `realization/moderate/explicit2/methods/erk20_50_a.txt` | delete | not a record: 50 > 47 stages |
| 21 | 52 | T | 0.1 MB | G207 | `cgpt/priority-work/s52-p21.txt` | move | to `search/solutions/s52_p21_cgpt.txt` |
| 21 | 52 | T | 0.1 MB | G208 | `realization/moderate/explicit20to22/methods/s21_52_a.txt` | move | to `search/solutions/s52_p21_realization_a.txt` |
| 21 | 52 | T | 100 KB | G209 | `realization/moderate/explicit20to22/methods/s21_52_b.txt` | move | to `search/solutions/s52_p21_realization_b.txt` |
| 21 | 53 | T | 0.1 MB | G210 | `realization/moderate/explicit17to21/methods/s21_53_a.txt` | delete | not a record: 53 > 52 stages |
| 21 | 54 | T | 0.1 MB | G211 | `realization/moderate/explicit3/methods/erk21_54_a.txt` | delete | not a record: 54 > 52 stages |
| 21 | 54 | U | 0.1 MB | G211 | `realization/moderate/explicit3/tmp/rebuild21.txt` | delete | not a record: 54 > 52 stages |
| 21 | 56 | T | 0.2 MB | G212 | `cgpt/order21_56/s56-p21.txt` | delete | not a record: 56 > 52 stages |
| 21 | 56 | U | 19.6 MB |  | `realization/checks/tools/spancheck/inputs/cgpt_s56_p21_nf.txt` | delete | not a record: 56 > 52 stages; number-field conversion of cgpt/order21_56/s56-p21-exact.json (spancheck input) |
| 21 | 58 | T | 0.2 MB | G213 | `cgpt/order21/s58-p21.txt` | delete | not a record: 58 > 52 stages |
| 21 | 58 | U | 7.2 MB |  | `realization/checks/tools/spancheck/inputs/cgpt_s58_p21_nf.txt` | delete | not a record: 58 > 52 stages; number-field conversion of cgpt/order21/s58-p21-exact.json (spancheck input) |
| 22 | 56 | T | 0.1 MB | G214 | `cgpt/priority-work/s56-p22.txt` | move | to `search/solutions/s56_p22_cgpt.txt` |
| 22 | 56 | T | 0.1 MB | G215 | `realization/moderate/explicit20to22/methods/s22_56_a.txt` | move | to `search/solutions/s56_p22_realization_a.txt` |
| 22 | 56 | U | 0.1 MB | G216 | `realization/moderate/explicit20to22/tmp/methods_ws/s22_56_d1_1.txt` | move | to `search/solutions/s56_p22_realization_d1_1.txt` |
| 22 | 56 | U | 0.1 MB | G216 | `realization/checks/order17_exact/tmp/copy/realization/moderate/explicit20to22/tmp/methods_ws/s22_56_d1_1.txt` | delete | copy of `search/solutions/s56_p22_realization_d1_1.txt` (byte-identical) |
| 22 | 57 | T | 0.1 MB | G217 | `realization/moderate/explicit17to21/methods/s22_57_a.txt` | delete | not a record: 57 > 56 stages |
| 22 | 58 | T | 0.1 MB | G218 | `realization/moderate/explicit3/methods/erk22_58_a.txt` | delete | not a record: 58 > 56 stages |
| 22 | 60 | T | 0.2 MB | G219 | `cgpt/order22_60/s60-p22.txt` | delete | not a record: 60 > 56 stages |
| 22 | 62 | T | 0.2 MB | G220 | `cgpt/order22/s62-p22.txt` | delete | not a record: 62 > 56 stages |
| 22 | 62 | U | 18.5 MB |  | `realization/checks/tools/spancheck/inputs/cgpt_s62_p22_nf.txt` | delete | not a record: 62 > 56 stages; number-field conversion of cgpt/order22/s62-p22-exact.json (spancheck input) |
| 23 | 60 | T | 0.2 MB | G221 | `cgpt/certify-17-20-23/s60-p23.txt` | move | to `search/solutions/s60_p23_cgpt.txt` |
| 23 | 60 | U | 0.5 MB | G221 | `realization/checks/orders20_23_exact/tmp/s60_310.txt` | delete | copy of `search/solutions/s60_p23_cgpt.txt` (same method, 310 digits here) |
| 23 | 60 | T | 0.2 MB | G221 | `realization/moderate/explicit9/methods/erk23_60_a.txt` | delete | copy of `search/solutions/s60_p23_cgpt.txt` (same method, 80 digits here) |
| 23 | 61 | T | 0.2 MB | G222 | `realization/moderate/explicit6/methods/erk23_61_a.txt` | delete | not a record: 61 > 60 stages |
| 23 | 62 | T | 0.2 MB | G223 | `realization/moderate/explicit3/methods/erk23_62_a.txt` | delete | not a record: 62 > 60 stages |
| 23 | 62 | T | 0.2 MB | G224 | `realization/moderate/explicit3/methods/erk23_62_b.txt` | delete | not a record: 62 > 60 stages |
| 23 | 68 | T | 0.3 MB | G225 | `cgpt/order23/s68-p23.txt` | delete | not a record: 68 > 60 stages |
| 24 | 65 | T | 0.3 MB | G226 | `cgpt/certify-24/s65-p24.txt` | move | to `search/solutions/s65_p24_cgpt.txt` |
| 24 | 65 | T | 0.2 MB | G226 | `realization/moderate/explicit7/methods/erk24_65_a.txt` | delete | copy of `search/solutions/s65_p24_cgpt.txt` (same method, 80 digits here) |
| 24 | 66 | T | 0.2 MB | G227 | `realization/moderate/explicit5/methods/erk24_66_a.txt` | delete | not a record: 66 > 65 stages |
| 24 | 67 | T | 0.2 MB | G228 | `realization/moderate/explicit3/methods/erk24_67_a.txt` | delete | not a record: 67 > 65 stages |
| 24 | 73 | T | 0.2 MB | G229 | `cgpt/exact-stage-gaps/s73-p24.txt` | delete | not a record: 73 > 65 stages |
| 24 | 74 | T | 0.3 MB | G230 | `cgpt/order24/s74-p24.txt` | delete | not a record: 74 > 65 stages |
| 25 | 71 | T | 0.3 MB | G231 | `cgpt/certify-24/s71-p25.txt` | move | to `search/solutions/s71_p25_cgpt.txt` |
| 25 | 71 | T | 0.2 MB | G231 | `realization/moderate/explicit8/methods/erk25_71_a.txt` | delete | copy of `search/solutions/s71_p25_cgpt.txt` (same method, 80 digits here) |
| 25 | 72 | T | 0.2 MB | G232 | `realization/moderate/explicit6/methods/erk25_72_a.txt` | delete | not a record: 72 > 71 stages |
| 25 | 73 | T | 0.2 MB | G233 | `realization/moderate/explicit5/methods/erk25_73_a.txt` | delete | not a record: 73 > 71 stages |
| 25 | 74 | T | 0.2 MB | G234 | `realization/moderate/explicit3/methods/erk25_74_a.txt` | delete | not a record: 74 > 71 stages |
| 25 | 74 | U | 0.2 MB | G234 | `realization/moderate/explicit3/tmp/pert25.txt` | delete | not a record: 74 > 71 stages |
| 25 | 74 | U | 0.2 MB | G235 | `realization/moderate/explicit4/tmp/ctrl25_74.txt` | delete | not a record: 74 > 71 stages |
| 25 | 76 | T | 0.3 MB | G236 | `cgpt/exact-stage-gaps/s76-p25.txt` | delete | not a record: 76 > 71 stages |
| 26 | 76 | T | 0.4 MB | G237 | `cgpt/certify-26-27/s76-p26.txt` | move | to `search/solutions/s76_p26_cgpt.txt` |
| 26 | 76 | T | 0.2 MB | G237 | `realization/moderate/explicit8/methods/erk26_76_a.txt` | delete | copy of `search/solutions/s76_p26_cgpt.txt` (same method, 80 digits here) |
| 26 | 77 | T | 0.3 MB | G238 | `realization/moderate/explicit6/methods/erk26_77_a.txt` | delete | not a record: 77 > 76 stages |
| 26 | 78 | T | 0.2 MB | G239 | `realization/moderate/explicit5/methods/erk26_78_a.txt` | delete | not a record: 78 > 76 stages |
| 26 | 79 | T | 0.3 MB | G240 | `realization/moderate/explicit3/methods/erk26_79_a.txt` | delete | not a record: 79 > 76 stages |
| 26 | 81 | T | 0.3 MB | G241 | `cgpt/exact-stage-gaps/s81-p26.txt` | delete | not a record: 81 > 76 stages |
| 27 | 83 | T | 0.4 MB | G242 | `cgpt/certify-26-27/s83-p27.txt` | move | to `search/solutions/s83_p27_cgpt.txt` |
| 27 | 83 | T | 0.3 MB | G242 | `realization/moderate/explicit8/methods/erk27_83_a.txt` | delete | copy of `search/solutions/s83_p27_cgpt.txt` (same method, 80 digits here) |
| 27 | 84 | T | 0.3 MB | G243 | `realization/moderate/explicit6/methods/erk27_84_a.txt` | delete | not a record: 84 > 83 stages |
| 27 | 85 | T | 0.3 MB | G244 | `realization/moderate/explicit5/methods/erk27_85_a.txt` | delete | not a record: 85 > 83 stages |
| 27 | 86 | T | 0.3 MB | G245 | `realization/moderate/explicit4/methods/erk27_86_a.txt` | delete | not a record: 86 > 83 stages |
| 27 | 88 | T | 0.3 MB | G246 | `cgpt/order27/s88-p27.txt` | delete | not a record: 88 > 83 stages |
| 28 | 88 | T | 0.6 MB | G247 | `search/solutions/s88_p28_exactb28w_1.txt` | keep |  |
| 28 | 88 | T | 0.6 MB | G247 | `cgpt/certify-records-28-32/tableaux/s88_p28_exactb28w_1.txt` | delete | copy of `search/solutions/s88_p28_exactb28w_1.txt` (byte-identical) |
| 28 | 88 | T | 0.3 MB | G247 | `realization/moderate/explicit13/methods/erk28_88_a.txt` | delete | copy of `search/solutions/s88_p28_exactb28w_1.txt` (same method, 80 digits here) |
| 28 | 89 | T | 0.6 MB | G248 | `realization/certify28/data/out28/tableau.txt` | delete | not a record: 89 > 88 stages |
| 28 | 89 | T | 0.3 MB | G248 | `realization/moderate/explicit8/methods/erk28_89_a.txt` | delete | not a record: 89 > 88 stages |
| 28 | 90 | T | 0.3 MB | G249 | `realization/moderate/explicit6/methods/erk28_90_a.txt` | delete | not a record: 90 > 88 stages |
| 28 | 91 | T | 0.3 MB | G250 | `realization/moderate/explicit4/methods/erk28_91_a.txt` | delete | not a record: 91 > 88 stages |
| 28 | 94 | T | 0.4 MB | G251 | `cgpt/exact-stage-gaps/s94-p28.txt` | delete | not a record: 94 > 88 stages |
| 29 | 94 | T | 0.7 MB | G252 | `realization/certify29/data/out29/tableau.txt` | move | to `search/solutions/s94_p29_certify29_c29.txt` |
| 29 | 94 | T | 0.7 MB | G253 | `realization/certify29/data/out29s/tableau.txt` | move | to `search/solutions/s94_p29_certify29_c29s.txt` |
| 29 | 94 | T | 0.4 MB | G253 | `realization/moderate/explicit12/methods/erk29_94_a.txt` | delete | copy of `search/solutions/s94_p29_certify29_c29s.txt` (same method, 80 digits here) |
| 29 | 95 | T | 0.4 MB | G254 | `realization/moderate/explicit12/methods/erk29_95_a.txt` | delete | not a record: 95 > 94 stages |
| 29 | 96 | T | 0.4 MB | G255 | `realization/moderate/explicit6/methods/erk29_96_a.txt` | delete | not a record: 96 > 94 stages |
| 29 | 97 | T | 0.4 MB | G256 | `realization/moderate/explicit4/methods/erk29_97_a.txt` | delete | not a record: 97 > 94 stages |
| 29 | 98 | T | 0.4 MB | G257 | `realization/moderate/explicit4/methods/erk29_98_a.txt` | delete | not a record: 98 > 94 stages |
| 29 | 100 | T | 0.4 MB | G258 | `cgpt/exact-stage-gaps/s100-p29.txt` | delete | not a record: 100 > 94 stages |
| 30 | 100 | T | 0.8 MB | G259 | `realization/certify30/data/out30/tableau.txt` | move | to `search/solutions/s100_p30_certify30.txt` |
| 30 | 100 | T | 0.4 MB | G259 | `realization/moderate/explicit12/methods/erk30_100_a.txt` | delete | copy of `search/solutions/s100_p30_certify30.txt` (same method, 80 digits here) |
| 30 | 101 | T | 0.4 MB | G260 | `realization/moderate/explicit12/methods/erk30_101_a.txt` | delete | not a record: 101 > 100 stages |
| 30 | 102 | T | 0.4 MB | G261 | `realization/moderate/explicit6/methods/erk30_102_a.txt` | delete | not a record: 102 > 100 stages |
| 30 | 103 | T | 0.4 MB | G262 | `realization/moderate/explicit4/methods/erk30_103_a.txt` | delete | not a record: 103 > 100 stages |
| 30 | 106 | T | 0.5 MB | G263 | `cgpt/exact-stage-gaps/s106-p30.txt` | delete | not a record: 106 > 100 stages |
| 31 | 107 | T | 0.8 MB | G264 | `search/solutions/s107_p31_exactj31P_94.txt` | keep |  |
| 31 | 107 | T | 0.8 MB | G264 | `cgpt/certify-records-28-32/tableaux/s107_p31_exactj31P_94.txt` | delete | copy of `search/solutions/s107_p31_exactj31P_94.txt` (byte-identical) |
| 31 | 107 | T | 0.6 MB | G264 | `realization/moderate/explicit13/methods/erk31_107_a.txt` | delete | copy of `search/solutions/s107_p31_exactj31P_94.txt` (same method, 110 digits here) |
| 31 | 109 | T | 0.5 MB | G265 | `realization/moderate/explicit7/methods/erk31_109_a.txt` | delete | not a record: 109 > 107 stages |
| 31 | 110 | T | 0.5 MB | G266 | `realization/moderate/explicit7/methods/erk31_110_a.txt` | delete | not a record: 110 > 107 stages |
| 31 | 113 | T | 0.7 MB | G267 | `cgpt/order31/s113-p31.txt` | delete | not a record: 113 > 107 stages |
| 31 | 116 | T | 0.5 MB | G268 | `cgpt/order31/s116-p31-exact.txt` | delete | not a record: 116 > 107 stages |
| 32 | 115 | T | 0.9 MB | G269 | `search/solutions/s115_p32_exactZ32s_120.txt` | keep |  |
| 32 | 115 | T | 0.9 MB | G269 | `cgpt/certify-records-28-32/tableaux/s115_p32_exactZ32s_120.txt` | delete | copy of `search/solutions/s115_p32_exactZ32s_120.txt` (byte-identical) |
| 32 | 115 | T | 0.7 MB | G269 | `realization/diag32/methods/erk32_115_Z32s_120d.txt` | delete | copy of `search/solutions/s115_p32_exactZ32s_120.txt` (same method, 110 digits here) |
| 32 | 115 | T | 0.9 MB | G270 | `search/solutions/s115_p32_exactZ32s_231.txt` | keep |  |
| 32 | 115 | T | 0.9 MB | G270 | `cgpt/certify-records-28-32/tableaux/s115_p32_exactZ32s_231.txt` | delete | copy of `search/solutions/s115_p32_exactZ32s_231.txt` (byte-identical) |
| 32 | 115 | T | 0.7 MB | G270 | `realization/diag32/methods/erk32_115_Z32s_231d.txt` | delete | copy of `search/solutions/s115_p32_exactZ32s_231.txt` (same method, 110 digits here) |
| 32 | 118 | T | 0.8 MB | G271 | `realization/moderate/explicit32/methods/erk32_118_a.txt` | delete | not a record: 118 > 115 stages |
| 32 | 118 | T | 0.8 MB | G272 | `realization/moderate/explicit32/methods/erk32_118_b.txt` | delete | not a record: 118 > 115 stages |
| 33 | 122 | T | 1.1 MB | G273 | `search/solutions/s122_p33_exactA33t_1.txt` | keep |  |
| 33 | 122 | T | 0.8 MB | G273 | `realization/explicit33/methods/erk33_122_A33t_1d.txt` | delete | copy of `search/solutions/s122_p33_exactA33t_1.txt` (same method, 110 digits here) |
| 33 | 122 | T | 1.1 MB | G274 | `search/solutions/s122_p33_exactA33t_2.txt` | keep |  |
| 33 | 122 | T | 0.8 MB | G274 | `realization/explicit33/methods/erk33_122_A33t_2d.txt` | delete | copy of `search/solutions/s122_p33_exactA33t_2.txt` (same method, 110 digits here) |
| 33 | 122 | T | 1.1 MB | G275 | `search/solutions/s122_p33_exactA33u_1.txt` | keep |  |
| 33 | 122 | T | 0.8 MB | G275 | `realization/explicit33/methods/erk33_122_A33u_1d.txt` | delete | copy of `search/solutions/s122_p33_exactA33u_1.txt` (same method, 110 digits here) |
| 33 | 123 | T | 0.8 MB | G276 | `realization/explicit33/methods/erk33_123_A33a_35d.txt` | delete | not a record: 123 > 122 stages |
| 33 | 123 | T | 0.8 MB | G277 | `realization/explicit33/methods/erk33_123_A33a_70d.txt` | delete | not a record: 123 > 122 stages |
| 33 | 126 | T | 1.2 MB | G278 | `search/solutions/s126_p33_reduced_1.txt` | delete | not a record: 126 > 122 stages |
| 33 | 127 | T | 1.2 MB | G279 | `search/solutions/s127_p33_dense17_1.txt` | delete | not a record: 127 > 122 stages |
| 33 | 128 | T | 1.2 MB | G280 | `search/solutions/s128_p33_dense17_1.txt` | delete | not a record: 128 > 122 stages |
| 34 | 131 | T | 1.2 MB | G281 | `search/solutions/s131_p34_exactB34a_1.txt` | keep |  |
| 34 | 131 | T | 1.0 MB | G281 | `realization/checks/explicit34_b/methods/erk34_131_B34a_1d_seed110.txt` | delete | copy of `search/solutions/s131_p34_exactB34a_1.txt` (same method, 110 digits here) |
| 34 | 131 | T | 1.0 MB | G281 | `realization/explicit34/methods/erk34_131_B34a_1d.txt` | delete | copy of `search/solutions/s131_p34_exactB34a_1.txt` (same method, 110 digits here) |
| 34 | 131 | T | 1.0 MB | G281 | `search/solutions/s131_p34_B34a_1.txt` | delete | copy of `search/solutions/s131_p34_exactB34a_1.txt` (same method, 110 digits here) |
| 34 | 131 | T | 1.2 MB | G282 | `search/solutions/s131_p34_exactB34a_59.txt` | keep |  |
| 34 | 131 | T | 1.0 MB | G282 | `realization/checks/explicit34_b/methods/erk34_131_B34a_59d_seed110.txt` | delete | copy of `search/solutions/s131_p34_exactB34a_59.txt` (same method, 110 digits here) |
| 34 | 131 | T | 1.0 MB | G282 | `realization/explicit34/methods/erk34_131_B34a_59d.txt` | delete | copy of `search/solutions/s131_p34_exactB34a_59.txt` (same method, 110 digits here) |
| 34 | 131 | T | 1.0 MB | G282 | `search/solutions/s131_p34_B34a_59.txt` | delete | copy of `search/solutions/s131_p34_exactB34a_59.txt` (same method, 110 digits here) |
| 34 | 134 | T | 1.3 MB | G283 | `search/solutions/s134_p34_reduced_1.txt` | delete | not a record: 134 > 131 stages |
| 34 | 136 | T | 1.3 MB | G284 | `search/solutions/s136_p34_reduced_1.txt` | delete | not a record: 136 > 131 stages |
| 34 | 143 | T | 1.2 MB | G285 | `search/solutions/s143_p34_dense18_1.txt` | delete | not a record: 143 > 131 stages |
| 35 | 140 | T | 1.4 MB | G286 | `search/solutions/s140_p35_reduced_1.txt` | keep |  |
| 35 | 142 | T | 1.5 MB | G287 | `search/solutions/s142_p35_reduced_1.txt` | delete | not a record: 142 > 140 stages |
| 35 | 158 | T | 1.1 MB | G288 | `search/solutions/s158_p35_dense19_1.txt` | delete | not a record: 158 > 140 stages |
| 36 | 148 | T | 1.6 MB | G289 | `search/solutions/s148_p36_reduced_1.txt` | keep |  |
| 36 | 149 | T | 1.6 MB | G290 | `search/solutions/s149_p36_reduced_1.txt` | delete | not a record: 149 > 148 stages |
| 36 | 158 | T | 1.5 MB | G291 | `search/solutions/s158_p36_reduced_1.txt` | delete | not a record: 158 > 148 stages |
| 36 | 174 | T | 1.1 MB | G292 | `search/solutions/s174_p36_dense20_1.txt` | delete | not a record: 174 > 148 stages |
| 37 | 157 | T | 2.7 MB | G293 | `search/solutions/s157_p37_reduced_1.txt` | keep |  |
| 37 | 158 | T | 1.8 MB | G294 | `search/solutions/s158_p37_reduced_1.txt` | delete | not a record: 158 > 157 stages |
| 37 | 165 | T | 1.7 MB | G295 | `search/solutions/s165_p37_reduced_1.txt` | delete | not a record: 165 > 157 stages |
| 37 | 173 | T | 1.3 MB | G296 | `search/solutions/s173_p37_reduced_1.txt` | delete | not a record: 173 > 157 stages |
| 37 | 191 | T | 1.2 MB | G297 | `search/solutions/s191_p37_dense21_1.txt` | delete | not a record: 191 > 157 stages |
| 38 | 166 | T | 3.0 MB | G298 | `search/solutions/s166_p38_reduced_1.txt` | keep |  |
| 38 | 180 | T | 1.4 MB | G299 | `search/solutions/s180_p38_reduced_1.txt` | delete | not a record: 180 > 166 stages |
| 38 | 189 | T | 1.4 MB | G300 | `search/solutions/s189_p38_reduced_1.txt` | delete | not a record: 189 > 166 stages |
| 38 | 209 | T | 1.3 MB | G301 | `search/solutions/s209_p38_dense22_1.txt` | delete | not a record: 209 > 166 stages |
| 39 | 172 | U | 3.0 MB | G302 | `search/solutions/s172_p39_exact_1.txt` | keep |  |
| 40 | 180 | U | 3.3 MB | G303 | `search/solutions/s180_p40_exact_1.txt` | keep |  |
## 5. Files looked at and left alone

- Excluded by path or header before parsing: parallel and extrapolation methods 171, DIRK 114, tool test inputs 92 (`realization/checks/tools/spancheck/`, `realization/checks/spancheck_tool_*`; among them `inputs/moenius_s13_p9_tower.txt`, an exact number-field transcription of `data/moenius13_order9_tower.json`, kept as a test input), nonnegative-coefficient methods 14, linear order or modular 4, effective order 1, RKN 1; controls (RK4, Cash-Karp, Fehlberg, perturbed RK4, midpoint-extrapolation copies in `checks/zhang_review_b/`).
- Classical tableaux of order below 9: 76 (kept as they are).
- Parsed but out of scope (31 files, column "out of scope" in Section 4): methods of linear order only (`one_more/order12/methods/cat_s19_p12.txt`, `one_more/pattern/methods/cat13_s22.txt`, `cat14_s25.txt`, `checks/one_more_pattern/cert13_s22.txt`, `cert14_s25.txt`, `checks/one_more_order12/own_zero0.txt`, `own_zero1.txt`), points of `Cat(p,s)` with p < 9 (`checks/points/`), modular reconstruction data, perturbed controls, and the tmp files that are not methods (F10).
- Other formats, not tableau files: `data/khashin13_order9_refined_S1.txt` and `data/stepanov15_order10.txt` (published 13/9 and 15/10 methods by other authors, record counts, only copies: kept); `*.json`, `*.npy`, `*.npz`, `*.pkl` search data and certificates (not touched).

## 6. Scripts that reproduce record methods and read files to be deleted or moved

Found by the citation scan and by reading the run scripts (paths built at run time are included here). All lines are also in Section 7.1. [Q] for the file names; whether each script still gives the same output after repointing was not tested.

| script | reads | proposed |
|---|---|---|
| `cgpt/exact33-34/seed20.py` (run by the running order-39/40 check) | `cgpt/certify-17-20-23/s47-p20.txt`, `realization/moderate/explicit20b/methods/s20_47_a.txt` | HOLD (F7) |
| `cgpt/order33`-`38/run.sh`, `cgpt/reduced33-38/run.sh` | `realization/checks/order14_nonlinear/cert_s25_p14_small.txt` (input of `certify.py`, seed of orders 33-38); `cmp` with `search/solutions/s127_p33_dense17_1.txt`, `s128_...`, `s143_p34_dense18_1.txt`, `s158_p35_dense19_1.txt`, `s174_p36_dense20_1.txt`, `s191_p37_dense21_1.txt`, `s209_p38_dense22_1.txt`, `s126_p33_reduced_1.txt`, `s134_p34_reduced_1.txt` (non-record) | repoint the seed (F2); drop the `cmp` of the deleted non-record files or keep these scripts as their regeneration recipe |
| `cgpt/exact33-34/run.sh`, `correct.py` | `realization/explicit33/methods/*d.txt`, `realization/explicit34/methods/*d.txt`, `realization/diag32/methods/*d.txt`, `realization/moderate/explicit12`/`13/methods/erk*_a.txt` (archived decimals of the exact records 28-34) | F8 |
| `cgpt/certify-24/build.py`, `cgpt/certify-26-27/build.py`, `cgpt/certify-17-20-23/export20.py`, `export23.py`, `cgpt/certify-26-27/seed27.py` | `moderate/explicit7`,`8`,`9/methods/erk2x_*_a.txt`, `explicit20b/methods/s20_47_a.txt`, `explicit7/data/s25_p14_minerr.txt` | F8 |
| `cgpt/certify-28-30/predict.py`, `cgpt/priority-work/join16.py`, `tableau16.py`, `seed22.py`, `cgpt/order27/construct.py`, `cgpt/order31/construct.py`, `cgpt/construct-order15-29.py` | `one_more/order16_31/methods/s31_p16_first.txt`, `one_more/order12_opt/methods/s19_p12_smallcoef.txt`, the `cert_*` files of `checks/one_more_order12_nonlinear`, `order14_nonlinear`, `order15_28`, `moderate/explicit*/data/s25_p14_smallcoef.txt` | repoint to `search/solutions/` |
| `realization/certify28`/`29`/`30/run.sh`, `pred28.py`, `numbuild.py`, `cert2.py` | `moderate/explicit4`-`6/data/s31_p16_first.txt`, `moderate/explicit12/methods/erk29_94_a.txt`, `erk30_100_a.txt`; they write `data/out28`/`29`/`29s`/`30/tableau.txt` | repoint inputs; the outputs are the files moved (29, 29s, 30) or deleted (28) |
| `realization/moderate/explicit*/auto.cfg`, `runsk3.sh`, `post*.sh`, `run*.sh`, `first14.sh`, `second14.sh`, `tquad.py`, `post8j.sh` | `data/s19_p12_smallcoef.txt`, `data/s31_p16_first.txt`, `data/s25_p14_minerr.txt`, `data/seeds9/*.txt` (glob) | repoint to `search/solutions/`; for the `seeds9` glob, a list of the nine (`explicit20b`) or five (`explicit20to22`) files in `search/solutions/` |
| `figures/structure/rkstruct.py`, `figures/structure/final/common.py` | 20 method files each, including non-record ones | update the lists; the figures change if non-record panels are dropped |
| 100+ scripts of finished checks in `realization/checks/` | various | repoint only if the check is rerun |

## 7. Citations of files to be deleted or moved

Found by scanning every `.md`, `.py`, `.sh`, `.jl`, `.cfg`, `.tex` and `.txt` file outside `literature/`, `lean/`, `external/`, `private_backup/`, `.git/` and `realization/cleanup/` for the names of the files above (a bare file name is resolved relative to the citing file, then to the only file of that name; where several copies of one method share a name, the replacement is the same for all). Not checked: paths built at run time from pieces (for example `f'methods/erk{order}_{size}_a.txt'`); those found by reading are in Section 6. "(deleted ...)" means: remove the path or replace it by that note.

### 7.1 `.md` files and scripts (813 lines in 135 `.md` files, 613 lines in 160 scripts)

**`FINDINGS.md`**

| line | cited | proposed replacement |
|---|---|---|
| 270 | `s18_p11_nsgeo_lob18_k156.txt` | (deleted 2026-12-12; 18 stages, more than the 17 of the record at order 11; source: `search/designs_hi.py`) |
| 416 | `search/solutions/s18_p11_exact_lob18_k156A.txt` | (deleted 2026-12-12; 18 stages, more than the 17 of the record at order 11; source: `analysis/certify18/verify18.py`) |
| 666 | `s19_p12_small.txt` | `search/solutions/s19_p12_realization_small.txt` |
| 666 | `s19_p12_first.txt` | `search/solutions/s19_p12_realization_first.txt` |
| 670 | `realization/moderate/cert15/erk15_30_cert.txt` | (deleted 2026-12-12; 30 stages, more than the 28 of the record at order 15; construction described in `realization/moderate/cert15/NOTES.md`) |
| 680 | `realization/one_more/order13_nonlinear/methods/s22_p13_first.txt` | `search/solutions/s22_p13_realization_first.txt` |
| 684 | `s19_p12_balanced.txt` | `search/solutions/s19_p12_realization_balanced.txt` |
| 684 | `s19_p12_minerr.txt` | `search/solutions/s19_p12_realization_minerr.txt` |
| 684 | `s19_p12_smallcoef.txt` | `search/solutions/s19_p12_realization_smallcoef.txt` |
| 691 | `s25_p14_small.txt` | `search/solutions/s25_p14_realization_small.txt` |
| 700 | `realization/one_more/order15/methods/s29_p15_first.txt` | (deleted 2026-12-12; 29 stages, more than the 28 of the record at order 15; construction described in `realization/one_more/order15/NOTES.md`) |
| 703 | `realization/one_more/order15/methods/s28_p15_first.txt` | `search/solutions/s28_p15_realization_first.txt` |
| 707 | `s25_p14_minerr.txt` | `search/solutions/s25_p14_realization_minerr.txt` |
| 707 | `s25_p14_smallcoef.txt` | `search/solutions/s25_p14_realization_smallcoef.txt` |
| 707 | `s25_p14_medium.txt` | `search/solutions/s25_p14_realization_medium.txt` |
| 716 | `s58-p21.txt` | (deleted 2026-12-12; 58 stages, more than the 52 of the record at order 21; construction described in `cgpt/order21/README.md`) |
| 719 | `s62-p22.txt` | (deleted 2026-12-12; 62 stages, more than the 56 of the record at order 22; construction described in `cgpt/order22/README.md`) |
| 722 | `s56-p21.txt` | (deleted 2026-12-12; 56 stages, more than the 52 of the record at order 21; construction described in `cgpt/order21_56/README.md`) |
| 725 | `methods/s32_p16_first.txt` | (deleted 2026-12-12; 32 stages, more than the 31 of the record at order 16; construction described in `realization/one_more/order16/NOTES.md`) |
| 728 | `s60-p22.txt` | (deleted 2026-12-12; 60 stages, more than the 56 of the record at order 22; construction described in `cgpt/order22_60/README.md`) |
| 734 | `s68-p23.txt` | (deleted 2026-12-12; 68 stages, more than the 60 of the record at order 23; construction described in `cgpt/order23/README.md`) |
| 737 | `erk21_54_a.txt` | (deleted 2026-12-12; 54 stages, more than the 52 of the record at order 21; construction described in `realization/moderate/explicit3/NOTES.md`) |
| 737 | `erk22_58_a.txt` | (deleted 2026-12-12; 58 stages, more than the 56 of the record at order 22; construction described in `realization/moderate/explicit3/NOTES.md`) |
| 737 | `erk23_62_a.txt` | (deleted 2026-12-12; 62 stages, more than the 60 of the record at order 23; construction described in `realization/moderate/explicit3/NOTES.md`) |
| 737 | `erk23_62_b.txt` | (deleted 2026-12-12; 62 stages, more than the 60 of the record at order 23; construction described in `realization/moderate/explicit3/NOTES.md`) |
| 737 | `erk24_67_a.txt` | (deleted 2026-12-12; 67 stages, more than the 65 of the record at order 24; construction described in `realization/moderate/explicit3/NOTES.md`) |
| 740 | `erk25_74_a.txt` | (deleted 2026-12-12; 74 stages, more than the 71 of the record at order 25; construction described in `realization/moderate/explicit3/NOTES.md`) |
| 740 | `erk26_79_a.txt` | (deleted 2026-12-12; 79 stages, more than the 76 of the record at order 26; construction described in `realization/moderate/explicit3/NOTES.md`) |
| 743 | `s88-p27.txt` | (deleted 2026-12-12; 88 stages, more than the 83 of the record at order 27; construction described in `cgpt/order27/README.md`) |
| 752 | `realization/one_more/order16_31/methods/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 755 | `s74-p24.txt` | (deleted 2026-12-12; 74 stages, more than the 65 of the record at order 24; construction described in `cgpt/order24/README.md`) |
| 758 | `realization/moderate/explicit17to21/methods/s18_40_a.txt` | (deleted 2026-12-12; 40 stages, more than the 39 of the record at order 18; construction described in `realization/moderate/explicit17to21/NOTES.md`) |
| 761 | `realization/moderate/explicit4/methods/erk29_98_a.txt` | (deleted 2026-12-12; 98 stages, more than the 94 of the record at order 29; construction described in `realization/moderate/explicit4/NOTES.md`) |
| 764 | `realization/moderate/explicit17to21/methods/s19_44_a.txt` | (deleted 2026-12-12; 44 stages, more than the 43 of the record at order 19; construction described in `realization/moderate/explicit17to21/NOTES.md`) |
| 767 | `realization/moderate/explicit17to21/methods/s21_53_a.txt` | (deleted 2026-12-12; 53 stages, more than the 52 of the record at order 21; construction described in `realization/moderate/explicit17to21/NOTES.md`) |
| 770 | `erk29_97_a.txt` | (deleted 2026-12-12; 97 stages, more than the 94 of the record at order 29; construction described in `realization/moderate/explicit4/NOTES.md`) |
| 770 | `erk30_103_a.txt` | (deleted 2026-12-12; 103 stages, more than the 100 of the record at order 30; construction described in `realization/moderate/explicit4/NOTES.md`) |
| 773 | `realization/moderate/explicit4/methods/erk28_91_a.txt` | (deleted 2026-12-12; 91 stages, more than the 88 of the record at order 28; construction described in `realization/moderate/explicit4/NOTES.md`) |
| 776 | `realization/moderate/explicit4/methods/erk27_86_a.txt` | (deleted 2026-12-12; 86 stages, more than the 83 of the record at order 27; construction described in `realization/moderate/explicit4/NOTES.md`) |
| 782 | `realization/moderate/explicit5/methods/erk24_66_a.txt` | (deleted 2026-12-12; 66 stages, more than the 65 of the record at order 24; construction described in `realization/moderate/explicit5/NOTES.md`) |
| 785 | `realization/moderate/explicit5/methods/erk25_73_a.txt` | (deleted 2026-12-12; 73 stages, more than the 71 of the record at order 25; construction described in `realization/moderate/explicit5/NOTES.md`) |
| 788 | `realization/moderate/explicit5/methods/erk27_85_a.txt` | (deleted 2026-12-12; 85 stages, more than the 83 of the record at order 27; construction described in `realization/moderate/explicit5/NOTES.md`) |
| 791 | `realization/moderate/explicit17to21/methods/s20_48_a.txt` | (deleted 2026-12-12; 48 stages, more than the 47 of the record at order 20; construction described in `realization/moderate/explicit17to21/NOTES.md`) |
| 794 | `realization/moderate/explicit17to21/methods/s22_57_a.txt` | (deleted 2026-12-12; 57 stages, more than the 56 of the record at order 22; construction described in `realization/moderate/explicit17to21/NOTES.md`) |
| 797 | `realization/moderate/explicit5/methods/erk26_78_a.txt` | (deleted 2026-12-12; 78 stages, more than the 76 of the record at order 26; construction described in `realization/moderate/explicit5/NOTES.md`) |
| 803 | `s116-p31-exact.txt` | (deleted 2026-12-12; 116 stages, more than the 107 of the record at order 31; construction described in `cgpt/order31/README.md`) |
| 806 | `cgpt/order31/s113-p31.txt` | (deleted 2026-12-12; 113 stages, more than the 107 of the record at order 31; construction described in `cgpt/order31/README.md`) |
| 809 | `realization/moderate/explicit6/methods/erk25_72_a.txt` | (deleted 2026-12-12; 72 stages, more than the 71 of the record at order 25; construction described in `realization/moderate/explicit6/NOTES.md`) |
| 812 | `realization/moderate/explicit20to22/methods/s21_52_a.txt` | `search/solutions/s52_p21_realization_a.txt` |
| 815 | `realization/moderate/explicit20to22/methods/s22_56_a.txt` | `search/solutions/s56_p22_realization_a.txt` |
| 818 | `realization/moderate/explicit6/methods/erk27_84_a.txt` | (deleted 2026-12-12; 84 stages, more than the 83 of the record at order 27; construction described in `realization/moderate/explicit6/NOTES.md`) |
| 821 | `realization/one_more/order17b/methods/s36_p17_first.txt` | (deleted 2026-12-12; 36 stages, more than the 35 of the record at order 17; construction described in `realization/one_more/order17b/NOTES.md`) |
| 824 | `realization/moderate/explicit6/methods/erk28_90_a.txt` | (deleted 2026-12-12; 90 stages, more than the 88 of the record at order 28; construction described in `realization/moderate/explicit6/NOTES.md`) |
| 827 | `realization/moderate/explicit6/methods/erk26_77_a.txt` | (deleted 2026-12-12; 77 stages, more than the 76 of the record at order 26; construction described in `realization/moderate/explicit6/NOTES.md`) |
| 830 | `realization/moderate/explicit6/methods/erk29_96_a.txt` | (deleted 2026-12-12; 96 stages, more than the 94 of the record at order 29; construction described in `realization/moderate/explicit6/NOTES.md`) |
| 833 | `s40-p18.txt` | (deleted 2026-12-12; 40 stages, more than the 39 of the record at order 18; construction described in `cgpt/exact-stage-gaps/README.md`) |
| 833 | `s44-p19.txt` | (deleted 2026-12-12; 44 stages, more than the 43 of the record at order 19; construction described in `cgpt/exact-stage-gaps/README.md`) |
| 833 | `s49-p20.txt` | (deleted 2026-12-12; 49 stages, more than the 47 of the record at order 20; construction described in `cgpt/exact-stage-gaps/README.md`) |
| 836 | `s73-p24.txt` | (deleted 2026-12-12; 73 stages, more than the 65 of the record at order 24; construction described in `cgpt/exact-stage-gaps/README.md`) |
| 836 | `s106-p30.txt` | (deleted 2026-12-12; 106 stages, more than the 100 of the record at order 30; construction described in `cgpt/exact-stage-gaps/README.md`) |
| 839 | `realization/moderate/explicit6/methods/erk30_102_a.txt` | (deleted 2026-12-12; 102 stages, more than the 100 of the record at order 30; construction described in `realization/moderate/explicit6/NOTES.md`) |
| 845 | `realization/moderate/explicit6/methods/erk23_61_a.txt` | (deleted 2026-12-12; 61 stages, more than the 60 of the record at order 23; construction described in `realization/moderate/explicit6/NOTES.md`) |
| 848 | `realization/moderate/explicit20b/methods/s20_47_a.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 851 | `realization/moderate/explicit7/methods/erk31_110_a.txt` | (deleted 2026-12-12; 110 stages, more than the 107 of the record at order 31; construction described in `realization/moderate/explicit7/NOTES.md`) |
| 854 | `realization/moderate/explicit7/methods/erk31_109_a.txt` | (deleted 2026-12-12; 109 stages, more than the 107 of the record at order 31; construction described in `realization/moderate/explicit7/NOTES.md`) |
| 860 | `realization/moderate/explicit7/methods/erk24_65_a.txt` | `search/solutions/s65_p24_cgpt.txt` |
| 863 | `s35_p17_c.txt` | `search/solutions/s35_p17_realization_c.txt` |
| 866 | `realization/moderate/explicit8/methods/erk25_71_a.txt` | `search/solutions/s71_p25_cgpt.txt` |
| 869 | `erk26_76_a.txt` | `search/solutions/s76_p26_cgpt.txt` |
| 869 | `erk27_83_a.txt` | `search/solutions/s83_p27_cgpt.txt` |
| 869 | `erk28_89_a.txt` | (deleted 2026-12-12; 89 stages, more than the 88 of the record at order 28; construction described in `realization/moderate/explicit8/NOTES.md`) |
| 875 | `realization/moderate/explicit9/methods/erk23_60_a.txt` | `search/solutions/s60_p23_cgpt.txt` |
| 881 | `cgpt/priority-work/s52-p21.txt` | `search/solutions/s52_p21_cgpt.txt` |
| 887 | `realization/moderate/explicit12/methods/erk29_94_a.txt` | `search/solutions/s94_p29_certify29_c29s.txt` |
| 890 | `cgpt/priority-work/s56-p22.txt` | `search/solutions/s56_p22_cgpt.txt` |
| 893 | `realization/moderate/explicit18two/methods/s39_p18_first.txt` | `search/solutions/s39_p18_realization_first.txt` |
| 896 | `realization/moderate/explicit12/methods/erk30_101_a.txt` | (deleted 2026-12-12; 101 stages, more than the 100 of the record at order 30; construction described in `realization/moderate/explicit12/NOTES.md`) |
| 899 | `realization/moderate/explicit19two/methods/s43_p19_first.txt` | `search/solutions/s43_p19_realization_first.txt` |
| 905 | `cgpt/certify-17-20-23/s47-p20.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 908 | `cgpt/certify-17-20-23/s60-p23.txt` | `search/solutions/s60_p23_cgpt.txt` |
| 923 | `realization/moderate/explicit12/methods/erk30_100_a.txt` | `search/solutions/s100_p30_certify30.txt` |
| 929 | `cgpt/certify-24/s65-p24.txt` | `search/solutions/s65_p24_cgpt.txt` |
| 932 | `cgpt/certify-24/s71-p25.txt` | `search/solutions/s71_p25_cgpt.txt` |
| 935 | `realization/moderate/explicit13/methods/erk28_88_a.txt` | `search/solutions/s88_p28_exactb28w_1.txt` |
| 942 | `cgpt/certify-26-27/s76-p26.txt` | `search/solutions/s76_p26_cgpt.txt` |
| 945 | `cgpt/certify-26-27/s83-p27.txt` | `search/solutions/s83_p27_cgpt.txt` |
| 946 | `realization/one_more/order13_14_opt/methods/s25_p14_minerr.txt` | `search/solutions/s25_p14_realization_minerr.txt` |
| 954 | `realization/moderate/explicit13/methods/erk31_107_a.txt` | `search/solutions/s107_p31_exactj31P_94.txt` |
| 976 | `realization/moderate/explicit32/methods/erk32_118_a.txt` | (deleted 2026-12-12; 118 stages, more than the 115 of the record at order 32; construction described in `realization/moderate/explicit32/NOTES.md`) |
| 976 | `erk32_118_b.txt` | (deleted 2026-12-12; 118 stages, more than the 115 of the record at order 32; construction described in `realization/moderate/explicit32/NOTES.md`) |
| 985 | `realization/moderate/explicit8/methods/erk28_89_a.txt` | (deleted 2026-12-12; 89 stages, more than the 88 of the record at order 28; construction described in `realization/moderate/explicit8/NOTES.md`) |
| 1020 | `realization/moderate/explicit12/methods/erk30_100_a.txt` | `search/solutions/s100_p30_certify30.txt` |
| 1022 | `realization/moderate/explicit12/methods/erk29_94_a.txt` | `search/solutions/s94_p29_certify29_c29s.txt` |
| 1026 | `realization/diag32/methods/erk32_115_Z32s_231d.txt` | `search/solutions/s115_p32_exactZ32s_231.txt` |
| 1026 | `erk32_115_Z32s_120d.txt` | `search/solutions/s115_p32_exactZ32s_120.txt` |
| 1046 | `realization/explicit33/methods/erk33_122_A33t_1d.txt` | `search/solutions/s122_p33_exactA33t_1.txt` |
| 1046 | `erk33_122_A33t_2d.txt` | `search/solutions/s122_p33_exactA33t_2.txt` |
| 1046 | `erk33_122_A33u_1d.txt` | `search/solutions/s122_p33_exactA33u_1.txt` |
| 1046 | `erk33_123_A33a_35d.txt` | (deleted 2026-12-12; 123 stages, more than the 122 of the record at order 33; construction described in `realization/explicit33/NOTES.md`) |
| 1076 | `search/solutions/s127_p33_dense17_1.txt` | (deleted 2026-12-12; 127 stages, more than the 122 of the record at order 33; source: `cgpt/order33/method.py`) |
| 1076 | `s128_p33_dense17_1.txt` | (deleted 2026-12-12; 128 stages, more than the 122 of the record at order 33; source: `cgpt/order33/method.py`) |
| 1076 | `s143_p34_dense18_1.txt` | (deleted 2026-12-12; 143 stages, more than the 131 of the record at order 34; source: `cgpt/order34/build.py`) |
| 1076 | `s158_p35_dense19_1.txt` | (deleted 2026-12-12; 158 stages, more than the 140 of the record at order 35; source: `cgpt/order35/method35.py`) |
| 1076 | `s174_p36_dense20_1.txt` | (deleted 2026-12-12; 174 stages, more than the 148 of the record at order 36; source: `cgpt/order36/method36.py`) |
| 1076 | `s191_p37_dense21_1.txt` | (deleted 2026-12-12; 191 stages, more than the 157 of the record at order 37; source: `cgpt/order37/method37.py`) |
| 1078 | `search/solutions/s131_p34_B34a_1.txt` | `search/solutions/s131_p34_exactB34a_1.txt` |
| 1082 | `search/solutions/s126_p33_reduced_1.txt` | (deleted 2026-12-12; 126 stages, more than the 122 of the record at order 33; source: `cgpt/reduced33-38/reduce.py`) |
| 1082 | `s134_p34_reduced_1.txt` | (deleted 2026-12-12; 134 stages, more than the 131 of the record at order 34; source: `cgpt/reduced33-38/reduce.py`) |
| 1082 | `s209_p38_dense22_1.txt` | (deleted 2026-12-12; 209 stages, more than the 166 of the record at order 38; source: `cgpt/order38/method38.py`) |
| 1082 | `s158_p37_reduced_1.txt` | (deleted 2026-12-12; 158 stages, more than the 157 of the record at order 37; source: `cgpt/reduced33-38/reduce.py`) |
| 1088 | `s107_p31_exactj31P_94.txt` | `search/solutions/s107_p31_exactj31P_94.txt` |
| 1088 | `s115_p32_exactZ32s_120.txt` | `search/solutions/s115_p32_exactZ32s_120.txt` |
| 1088 | `s115_p32_exactZ32s_231.txt` | `search/solutions/s115_p32_exactZ32s_231.txt` |

**`README.md`**

| line | cited | proposed replacement |
|---|---|---|
| 65 | `realization/checks/order15_28/cert_s28_p15.txt` | `search/solutions/s28_p15_realization_first.txt` |
| 67 | `cgpt/certify-17-20-23/s47-p20.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 67 | `cgpt/priority-work/s52-p21.txt` | `search/solutions/s52_p21_cgpt.txt` |
| 67 | `cgpt/priority-work/s56-p22.txt` | `search/solutions/s56_p22_cgpt.txt` |
| 68 | `cgpt/certify-17-20-23/s60-p23.txt` | `search/solutions/s60_p23_cgpt.txt` |
| 68 | `cgpt/certify-24/s65-p24.txt` | `search/solutions/s65_p24_cgpt.txt` |
| 68 | `s71-p25.txt` | `search/solutions/s71_p25_cgpt.txt` |
| 68 | `cgpt/certify-26-27/s76-p26.txt` | `search/solutions/s76_p26_cgpt.txt` |
| 68 | `s83-p27.txt` | `search/solutions/s83_p27_cgpt.txt` |

**`THIRD_PARTY.md`**

| line | cited | proposed replacement |
|---|---|---|
| 20 | `erk21_54_a.txt` | (deleted 2026-12-12; 54 stages, more than the 52 of the record at order 21; construction described in `realization/moderate/explicit3/NOTES.md`) |
| 20 | `erk22_58_a.txt` | (deleted 2026-12-12; 58 stages, more than the 56 of the record at order 22; construction described in `realization/moderate/explicit3/NOTES.md`) |
| 21 | `s21_52_a.txt` | `search/solutions/s52_p21_realization_a.txt` |
| 21 | `s21_52_b.txt` | `search/solutions/s52_p21_realization_b.txt` |
| 22 | `cgpt/exact-stage-gaps/s49-p20.txt` | (deleted 2026-12-12; 49 stages, more than the 47 of the record at order 20; construction described in `cgpt/exact-stage-gaps/README.md`) |

**`analysis/STAGE_ESTIMATES.md`**

| line | cited | proposed replacement |
|---|---|---|
| 150 | `../data/zhang16_order10_A1.txt` | (deleted 2026-12-12; 16 stages, more than the 15 of the record at order 10; construction described in `data/README.md`) |
| 150 | `../data/zhang16_order10_A2.txt` | (deleted 2026-12-12; 16 stages, more than the 15 of the record at order 10; construction described in `data/README.md`) |

**`analysis/certify_p11/NOTES.md`**

| line | cited | proposed replacement |
|---|---|---|
| 32 | `search/solutions/s21_p11_rad21_k23_hp130.txt` | (deleted 2026-12-12; 21 stages, more than the 17 of the record at order 11; source: `analysis/certify_p11/refine_G.py`) |
| 32 | `s20_p11_rad20_k10_hp130.txt` | (deleted 2026-12-12; 20 stages, more than the 17 of the record at order 11; source: `analysis/certify_p11/refine_G.py`) |

**`cgpt/certify-18-19/README.md`**

| line | cited | proposed replacement |
|---|---|---|
| 7 | `s39_p18_first.txt` | `search/solutions/s39_p18_realization_first.txt` |
| 7 | `../../realization/moderate/explicit18two/methods/s39_p18_first.txt` | `search/solutions/s39_p18_realization_first.txt` |
| 8 | `s43_p19_first.txt` | `search/solutions/s43_p19_realization_first.txt` |
| 8 | `../../realization/moderate/explicit19two/methods/s43_p19_first.txt` | `search/solutions/s43_p19_realization_first.txt` |

**`cgpt/certify-24/README.md`**

| line | cited | proposed replacement |
|---|---|---|
| 7 | `erk24_65_a.txt` | `search/solutions/s65_p24_cgpt.txt` |
| 7 | `s65-p24.txt` | `search/solutions/s65_p24_cgpt.txt` |
| 8 | `erk25_71_a.txt` | `search/solutions/s71_p25_cgpt.txt` |
| 8 | `s71-p25.txt` | `search/solutions/s71_p25_cgpt.txt` |

**`cgpt/certify-26-27/README.md`**

| line | cited | proposed replacement |
|---|---|---|
| 7 | `s76-p26.txt` | `search/solutions/s76_p26_cgpt.txt` |
| 8 | `s83-p27.txt` | `search/solutions/s83_p27_cgpt.txt` |
| 26 | `s25_p14_minerr.txt` | `search/solutions/s25_p14_realization_minerr.txt` |

**`cgpt/certify-records-28-32/README.md`**

| line | cited | proposed replacement |
|---|---|---|
| 7 | `tableaux/s88_p28_exactb28w_1.txt` | `search/solutions/s88_p28_exactb28w_1.txt` |
| 8 | `../../realization/certify29/data/out29s/tableau.txt` | `search/solutions/s94_p29_certify29_c29s.txt` |
| 9 | `../../realization/certify30/data/out30/tableau.txt` | `search/solutions/s100_p30_certify30.txt` |
| 10 | `tableaux/s107_p31_exactj31P_94.txt` | `search/solutions/s107_p31_exactj31P_94.txt` |
| 11 | `tableaux/s115_p32_exactZ32s_120.txt` | `search/solutions/s115_p32_exactZ32s_120.txt` |
| 12 | `tableaux/s115_p32_exactZ32s_231.txt` | `search/solutions/s115_p32_exactZ32s_231.txt` |

**`cgpt/exact-stage-gaps/README.md`**

| line | cited | proposed replacement |
|---|---|---|
| 7 | `s40-p18.txt` | (deleted 2026-12-12; 40 stages, more than the 39 of the record at order 18; construction described in `cgpt/exact-stage-gaps/README.md`) |
| 8 | `s44-p19.txt` | (deleted 2026-12-12; 44 stages, more than the 43 of the record at order 19; construction described in `cgpt/exact-stage-gaps/README.md`) |
| 9 | `s49-p20.txt` | (deleted 2026-12-12; 49 stages, more than the 47 of the record at order 20; construction described in `cgpt/exact-stage-gaps/README.md`) |
| 10 | `s73-p24.txt` | (deleted 2026-12-12; 73 stages, more than the 65 of the record at order 24; construction described in `cgpt/exact-stage-gaps/README.md`) |
| 11 | `s76-p25.txt` | (deleted 2026-12-12; 76 stages, more than the 71 of the record at order 25; construction described in `cgpt/exact-stage-gaps/README.md`) |
| 12 | `s81-p26.txt` | (deleted 2026-12-12; 81 stages, more than the 76 of the record at order 26; construction described in `cgpt/exact-stage-gaps/README.md`) |
| 13 | `s94-p28.txt` | (deleted 2026-12-12; 94 stages, more than the 88 of the record at order 28; construction described in `cgpt/exact-stage-gaps/README.md`) |
| 14 | `s100-p29.txt` | (deleted 2026-12-12; 100 stages, more than the 94 of the record at order 29; construction described in `cgpt/exact-stage-gaps/README.md`) |
| 15 | `s106-p30.txt` | (deleted 2026-12-12; 106 stages, more than the 100 of the record at order 30; construction described in `cgpt/exact-stage-gaps/README.md`) |
| 92 | `dir/s44-p19.txt` | (deleted 2026-12-12; 44 stages, more than the 43 of the record at order 19; construction described in `cgpt/exact-stage-gaps/README.md`) |
| 93 | `dir/s44-p19.txt` | (deleted 2026-12-12; 44 stages, more than the 43 of the record at order 19; construction described in `cgpt/exact-stage-gaps/README.md`) |

**`cgpt/order15-29-stage-construction.md`**

| line | cited | proposed replacement |
|---|---|---|
| 3 | `s29-p15-rational-opening.txt` | (deleted 2026-12-12; 29 stages, more than the 28 of the record at order 15) |

**`cgpt/order21/README.md`**

| line | cited | proposed replacement |
|---|---|---|
| 38 | `s58-p21.txt` | (deleted 2026-12-12; 58 stages, more than the 52 of the record at order 21; construction described in `cgpt/order21/README.md`) |
| 46 | `cgpt/order21/s58-p21.txt` | (deleted 2026-12-12; 58 stages, more than the 52 of the record at order 21; construction described in `cgpt/order21/README.md`) |

**`cgpt/order23/README.md`**

| line | cited | proposed replacement |
|---|---|---|
| 39 | `s68-p23.txt` | (deleted 2026-12-12; 68 stages, more than the 60 of the record at order 23; construction described in `cgpt/order23/README.md`) |

**`cgpt/order27/README.md`**

| line | cited | proposed replacement |
|---|---|---|
| 9 | `s88-p27.txt` | (deleted 2026-12-12; 88 stages, more than the 83 of the record at order 27; construction described in `cgpt/order27/README.md`) |
| 51 | `cgpt/order27/s88-p27.txt` | (deleted 2026-12-12; 88 stages, more than the 83 of the record at order 27; construction described in `cgpt/order27/README.md`) |
| 52 | `cgpt/order27/s88-p27.txt` | (deleted 2026-12-12; 88 stages, more than the 83 of the record at order 27; construction described in `cgpt/order27/README.md`) |

**`cgpt/order31/README.md`**

| line | cited | proposed replacement |
|---|---|---|
| 7 | `s116-p31-exact.txt` | (deleted 2026-12-12; 116 stages, more than the 107 of the record at order 31; construction described in `cgpt/order31/README.md`) |
| 8 | `s113-p31.txt` | (deleted 2026-12-12; 113 stages, more than the 107 of the record at order 31; construction described in `cgpt/order31/README.md`) |
| 76 | `out/s116-p31-exact.txt` | (deleted 2026-12-12; 116 stages, more than the 107 of the record at order 31; construction described in `cgpt/order31/README.md`) |
| 76 | `cgpt/order31/s116-p31-exact.txt` | (deleted 2026-12-12; 116 stages, more than the 107 of the record at order 31; construction described in `cgpt/order31/README.md`) |
| 77 | `out/s113-p31.txt` | (deleted 2026-12-12; 113 stages, more than the 107 of the record at order 31; construction described in `cgpt/order31/README.md`) |
| 77 | `cgpt/order31/s113-p31.txt` | (deleted 2026-12-12; 113 stages, more than the 107 of the record at order 31; construction described in `cgpt/order31/README.md`) |
| 78 | `out/s113-p31.txt` | (deleted 2026-12-12; 113 stages, more than the 107 of the record at order 31; construction described in `cgpt/order31/README.md`) |
| 79 | `out/s113-p31.txt` | (deleted 2026-12-12; 113 stages, more than the 107 of the record at order 31; construction described in `cgpt/order31/README.md`) |

**`cgpt/order33/README.md`**

| line | cited | proposed replacement |
|---|---|---|
| 7 | `../../search/solutions/s127_p33_dense17_1.txt` | (deleted 2026-12-12; 127 stages, more than the 122 of the record at order 33; source: `cgpt/order33/method.py`) |
| 8 | `../../search/solutions/s128_p33_dense17_1.txt` | (deleted 2026-12-12; 128 stages, more than the 122 of the record at order 33; source: `cgpt/order33/method.py`) |

**`cgpt/order34/README.md`**

| line | cited | proposed replacement |
|---|---|---|
| 3 | `../../search/solutions/s143_p34_dense18_1.txt` | (deleted 2026-12-12; 143 stages, more than the 131 of the record at order 34; source: `cgpt/order34/build.py`) |

**`cgpt/order35/README.md`**

| line | cited | proposed replacement |
|---|---|---|
| 3 | `../../search/solutions/s158_p35_dense19_1.txt` | (deleted 2026-12-12; 158 stages, more than the 140 of the record at order 35; source: `cgpt/order35/method35.py`) |

**`cgpt/order36/README.md`**

| line | cited | proposed replacement |
|---|---|---|
| 3 | `../../search/solutions/s174_p36_dense20_1.txt` | (deleted 2026-12-12; 174 stages, more than the 148 of the record at order 36; source: `cgpt/order36/method36.py`) |

**`cgpt/order37/README.md`**

| line | cited | proposed replacement |
|---|---|---|
| 3 | `../../search/solutions/s191_p37_dense21_1.txt` | (deleted 2026-12-12; 191 stages, more than the 157 of the record at order 37; source: `cgpt/order37/method37.py`) |

**`cgpt/order38/README.md`**

| line | cited | proposed replacement |
|---|---|---|
| 3 | `../../search/solutions/s209_p38_dense22_1.txt` | (deleted 2026-12-12; 209 stages, more than the 166 of the record at order 38; source: `cgpt/order38/method38.py`) |

**`cgpt/priority-work/README.md`**

| line | cited | proposed replacement |
|---|---|---|
| 45 | `s52-p21.txt` | `search/solutions/s52_p21_cgpt.txt` |
| 80 | `p/s52-p21.txt` | `search/solutions/s52_p21_cgpt.txt` |

**`cgpt/priority-work/order22-and-IIbeta.md`**

| line | cited | proposed replacement |
|---|---|---|
| 7 | `s56-p22.txt` | `search/solutions/s56_p22_cgpt.txt` |
| 85 | `p/s56-p22.txt` | `search/solutions/s56_p22_cgpt.txt` |
| 86 | `p/s56-p22.txt` | `search/solutions/s56_p22_cgpt.txt` |

**`cgpt/reduced33-38/README.md`**

| line | cited | proposed replacement |
|---|---|---|
| 7 | `../../search/solutions/s126_p33_reduced_1.txt` | (deleted 2026-12-12; 126 stages, more than the 122 of the record at order 33; source: `cgpt/reduced33-38/reduce.py`) |
| 8 | `../../search/solutions/s134_p34_reduced_1.txt` | (deleted 2026-12-12; 134 stages, more than the 131 of the record at order 34; source: `cgpt/reduced33-38/reduce.py`) |

**`data/README.md`**

| line | cited | proposed replacement |
|---|---|---|
| 8 | `zhang16_order10_A1.txt` | (deleted 2026-12-12; 16 stages, more than the 15 of the record at order 10; construction described in `data/README.md`) |
| 8 | `zhang16_order10_A2.txt` | (deleted 2026-12-12; 16 stages, more than the 15 of the record at order 10; construction described in `data/README.md`) |

**`realization/certify28/NOTES.md`**

| line | cited | proposed replacement |
|---|---|---|
| 8 | `../moderate/explicit8/methods/erk28_89_a.txt` | (deleted 2026-12-12; 89 stages, more than the 88 of the record at order 28; construction described in `realization/moderate/explicit8/NOTES.md`) |
| 85 | `erk28_89_a.txt` | (deleted 2026-12-12; 89 stages, more than the 88 of the record at order 28; construction described in `realization/moderate/explicit8/NOTES.md`) |
| 90 | `out28/tableau.txt` | (deleted 2026-12-12; 89 stages, more than the 88 of the record at order 28; construction described in `realization/certify28/NOTES.md`) |
| 117 | `out28/tableau.txt` | (deleted 2026-12-12; 89 stages, more than the 88 of the record at order 28; construction described in `realization/certify28/NOTES.md`) |
| 140 | `out28/tableau.txt` | (deleted 2026-12-12; 89 stages, more than the 88 of the record at order 28; construction described in `realization/certify28/NOTES.md`) |
| 147 | `out28/tableau.txt` | (deleted 2026-12-12; 89 stages, more than the 88 of the record at order 28; construction described in `realization/certify28/NOTES.md`) |

**`realization/certify29/NOTES.md`**

| line | cited | proposed replacement |
|---|---|---|
| 8 | `../moderate/explicit12/methods/erk29_94_a.txt` | `search/solutions/s94_p29_certify29_c29s.txt` |
| 11 | `erk29_94_a.txt` | `search/solutions/s94_p29_certify29_c29s.txt` |
| 93 | `erk29_94_a.txt` | `search/solutions/s94_p29_certify29_c29s.txt` |
| 96 | `erk29_94_a.txt` | `search/solutions/s94_p29_certify29_c29s.txt` |
| 123 | `data/out29/tableau.txt` | `search/solutions/s94_p29_certify29_c29.txt` |
| 123 | `data/out29s/tableau.txt` | `search/solutions/s94_p29_certify29_c29s.txt` |
| 135 | `out29/tableau.txt` | `search/solutions/s94_p29_certify29_c29.txt` |
| 135 | `erk29_94_a.txt` | `search/solutions/s94_p29_certify29_c29s.txt` |
| 140 | `out29/tableau.txt` | `search/solutions/s94_p29_certify29_c29.txt` |
| 140 | `out29s/tableau.txt` | `search/solutions/s94_p29_certify29_c29s.txt` |

**`realization/certify30/NOTES.md`**

| line | cited | proposed replacement |
|---|---|---|
| 8 | `../moderate/explicit12/methods/erk30_100_a.txt` | `search/solutions/s100_p30_certify30.txt` |
| 86 | `erk30_100_a.txt` | `search/solutions/s100_p30_certify30.txt` |
| 93 | `out30/tableau.txt` | `search/solutions/s100_p30_certify30.txt` |
| 97 | `tableau.txt` | `search/solutions/s100_p30_certify30.txt` |
| 115 | `out30/tableau.txt` | `search/solutions/s100_p30_certify30.txt` |
| 123 | `out30/tableau.txt` | `search/solutions/s100_p30_certify30.txt` |

**`realization/certify_strategy/STRATEGY.md`**

| line | cited | proposed replacement |
|---|---|---|
| 137 | `realization/one_more/order17b/methods/s36_p17_first.txt` | (deleted 2026-12-12; 36 stages, more than the 35 of the record at order 17; construction described in `realization/one_more/order17b/NOTES.md`) |
| 143 | `realization/one_more/order17b/methods/s36_p17_first.txt` | (deleted 2026-12-12; 36 stages, more than the 35 of the record at order 17; construction described in `realization/one_more/order17b/NOTES.md`) |

**`realization/checks/cert15/CHECK.md`**

| line | cited | proposed replacement |
|---|---|---|
| 59 | `erk15_30_cert.txt` | (deleted 2026-12-12; 30 stages, more than the 28 of the record at order 15; construction described in `realization/moderate/cert15/NOTES.md`) |
| 85 | `explicit2/methods/erk15_30_b.txt` | (deleted 2026-12-12; 30 stages, more than the 28 of the record at order 15; construction described in `realization/moderate/explicit2/NOTES.md`) |
| 95 | `../../moderate/cert15/erk15_30_cert.txt` | (deleted 2026-12-12; 30 stages, more than the 28 of the record at order 15; construction described in `realization/moderate/cert15/NOTES.md`) |
| 96 | `../../moderate/cert15/erk15_30_cert.txt` | (deleted 2026-12-12; 30 stages, more than the 28 of the record at order 15; construction described in `realization/moderate/cert15/NOTES.md`) |

**`realization/checks/certify28_a/CHECK.md`**

| line | cited | proposed replacement |
|---|---|---|
| 15 | `erk28_89_a.txt` | (deleted 2026-12-12; 89 stages, more than the 88 of the record at order 28; construction described in `realization/moderate/explicit8/NOTES.md`) |

**`realization/checks/certify29_a/CHECK.md`**

| line | cited | proposed replacement |
|---|---|---|
| 29 | `data/out29s/tableau.txt` | `search/solutions/s94_p29_certify29_c29s.txt` |
| 29 | `out29/tableau.txt` | `search/solutions/s94_p29_certify29_c29.txt` |
| 36 | `out29s/tableau.txt` | `search/solutions/s94_p29_certify29_c29s.txt` |
| 116 | `erk29_94_a.txt` | `search/solutions/s94_p29_certify29_c29s.txt` |
| 127 | `out29s/tableau.txt` | `search/solutions/s94_p29_certify29_c29s.txt` |
| 127 | `erk29_94_a.txt` | `search/solutions/s94_p29_certify29_c29s.txt` |
| 128 | `out29/tableau.txt` | `search/solutions/s94_p29_certify29_c29.txt` |
| 204 | `data/out29s/tableau.txt` | `search/solutions/s94_p29_certify29_c29s.txt` |
| 205 | `data/out29/tableau.txt` | `search/solutions/s94_p29_certify29_c29.txt` |

**`realization/checks/certify29_b/CHECK.md`**

| line | cited | proposed replacement |
|---|---|---|
| 9 | `data/out29/tableau.txt` | `search/solutions/s94_p29_certify29_c29.txt` |
| 10 | `data/out29s/tableau.txt` | `search/solutions/s94_p29_certify29_c29s.txt` |
| 33 | `erk29_94_a.txt` | `search/solutions/s94_p29_certify29_c29s.txt` |
| 160 | `out29s/tableau.txt` | `search/solutions/s94_p29_certify29_c29s.txt` |
| 160 | `out29/tableau.txt` | `search/solutions/s94_p29_certify29_c29.txt` |
| 178 | `erk29_94_a.txt` | `search/solutions/s94_p29_certify29_c29s.txt` |
| 184 | `out29s/tableau.txt` | `search/solutions/s94_p29_certify29_c29s.txt` |
| 184 | `erk29_94_a.txt` | `search/solutions/s94_p29_certify29_c29s.txt` |
| 185 | `out29/tableau.txt` | `search/solutions/s94_p29_certify29_c29.txt` |
| 186 | `out29s/tableau.txt` | `search/solutions/s94_p29_certify29_c29s.txt` |
| 186 | `erk29_94_a.txt` | `search/solutions/s94_p29_certify29_c29s.txt` |
| 187 | `out29/tableau.txt` | `search/solutions/s94_p29_certify29_c29.txt` |
| 187 | `erk29_94_a.txt` | `search/solutions/s94_p29_certify29_c29s.txt` |

**`realization/checks/certify30_a/CHECK.md`**

| line | cited | proposed replacement |
|---|---|---|
| 6 | `data/out30/tableau.txt` | `search/solutions/s100_p30_certify30.txt` |
| 24 | `out30/tableau.txt` | `search/solutions/s100_p30_certify30.txt` |
| 153 | `data/out30/tableau.txt` | `search/solutions/s100_p30_certify30.txt` |
| 167 | `erk30_100_a.txt` | `search/solutions/s100_p30_certify30.txt` |

**`realization/checks/certify30_b/CHECK.md`**

| line | cited | proposed replacement |
|---|---|---|
| 9 | `data/out30/tableau.txt` | `search/solutions/s100_p30_certify30.txt` |
| 9 | `methods/erk30_100_a.txt` | `search/solutions/s100_p30_certify30.txt` |
| 132 | `certify30/data/out30/tableau.txt` | `search/solutions/s100_p30_certify30.txt` |
| 134 | `erk30_100_a.txt` | `search/solutions/s100_p30_certify30.txt` |

**`realization/checks/cgpt_exact33_34_b/NOTES.md`**

| line | cited | proposed replacement |
|---|---|---|
| 14 | `realization/explicit33/methods/erk33_122_A33t_1d.txt` | `search/solutions/s122_p33_exactA33t_1.txt` |
| 15 | `realization/explicit34/methods/erk34_131_B34a_1d.txt` | `search/solutions/s131_p34_exactB34a_1.txt` |

**`realization/checks/cgpt_orders33_37_a/CHECK.md`**

| line | cited | proposed replacement |
|---|---|---|
| 9 | `search/solutions/s127_p33_dense17_1.txt` | (deleted 2026-12-12; 127 stages, more than the 122 of the record at order 33; source: `cgpt/order33/method.py`) |
| 10 | `s128_p33_dense17_1.txt` | (deleted 2026-12-12; 128 stages, more than the 122 of the record at order 33; source: `cgpt/order33/method.py`) |
| 10 | `s143_p34_dense18_1.txt` | (deleted 2026-12-12; 143 stages, more than the 131 of the record at order 34; source: `cgpt/order34/build.py`) |
| 10 | `s158_p35_dense19_1.txt` | (deleted 2026-12-12; 158 stages, more than the 140 of the record at order 35; source: `cgpt/order35/method35.py`) |
| 10 | `s174_p36_dense20_1.txt` | (deleted 2026-12-12; 174 stages, more than the 148 of the record at order 36; source: `cgpt/order36/method36.py`) |
| 11 | `s191_p37_dense21_1.txt` | (deleted 2026-12-12; 191 stages, more than the 157 of the record at order 37; source: `cgpt/order37/method37.py`) |

**`realization/checks/cgpt_orders33_37_a/NOTES.md`**

| line | cited | proposed replacement |
|---|---|---|
| 34 | `realization/checks/order14_nonlinear/cert_s25_p14_small.txt` | `search/solutions/s25_p14_realization_small.txt` |
| 35 | `search/solutions/s127_p33_dense17_1.txt` | (deleted 2026-12-12; 127 stages, more than the 122 of the record at order 33; source: `cgpt/order33/method.py`) |

**`realization/checks/cgpt_orders33_37_b/CHECK.md`**

| line | cited | proposed replacement |
|---|---|---|
| 7 | `s127_p33_dense17_1.txt` | (deleted 2026-12-12; 127 stages, more than the 122 of the record at order 33; source: `cgpt/order33/method.py`) |
| 7 | `s128_p33_dense17_1.txt` | (deleted 2026-12-12; 128 stages, more than the 122 of the record at order 33; source: `cgpt/order33/method.py`) |
| 7 | `s143_p34_dense18_1.txt` | (deleted 2026-12-12; 143 stages, more than the 131 of the record at order 34; source: `cgpt/order34/build.py`) |
| 7 | `s158_p35_dense19_1.txt` | (deleted 2026-12-12; 158 stages, more than the 140 of the record at order 35; source: `cgpt/order35/method35.py`) |
| 8 | `s174_p36_dense20_1.txt` | (deleted 2026-12-12; 174 stages, more than the 148 of the record at order 36; source: `cgpt/order36/method36.py`) |
| 8 | `s191_p37_dense21_1.txt` | (deleted 2026-12-12; 191 stages, more than the 157 of the record at order 37; source: `cgpt/order37/method37.py`) |

**`realization/checks/cgpt_orders33_37_b/NOTES.md`**

| line | cited | proposed replacement |
|---|---|---|
| 75 | `realization/explicit33/methods/erk33_122_A33t_1d.txt` | `search/solutions/s122_p33_exactA33t_1.txt` |

**`realization/checks/cgpt_records28_32_a/CHECK.md`**

| line | cited | proposed replacement |
|---|---|---|
| 16 | `s88_p28_exactb28w_1.txt` | `search/solutions/s88_p28_exactb28w_1.txt` |
| 16 | `realization/moderate/explicit13/methods/erk28_88_a.txt` | `search/solutions/s88_p28_exactb28w_1.txt` |
| 17 | `s107_p31_exactj31P_94.txt` | `search/solutions/s107_p31_exactj31P_94.txt` |
| 17 | `realization/moderate/explicit13/methods/erk31_107_a.txt` | `search/solutions/s107_p31_exactj31P_94.txt` |
| 18 | `s115_p32_exactZ32s_120.txt` | `search/solutions/s115_p32_exactZ32s_120.txt` |
| 18 | `realization/diag32/methods/erk32_115_Z32s_120d.txt` | `search/solutions/s115_p32_exactZ32s_120.txt` |
| 19 | `s115_p32_exactZ32s_231.txt` | `search/solutions/s115_p32_exactZ32s_231.txt` |
| 19 | `realization/diag32/methods/erk32_115_Z32s_231d.txt` | `search/solutions/s115_p32_exactZ32s_231.txt` |

**`realization/checks/cgpt_records28_32_b/CHECK.md`**

| line | cited | proposed replacement |
|---|---|---|
| 11 | `s88_p28_exactb28w_1.txt` | `search/solutions/s88_p28_exactb28w_1.txt` |
| 12 | `s107_p31_exactj31P_94.txt` | `search/solutions/s107_p31_exactj31P_94.txt` |
| 13 | `s115_p32_exactZ32s_120.txt` | `search/solutions/s115_p32_exactZ32s_120.txt` |
| 14 | `s115_p32_exactZ32s_231.txt` | `search/solutions/s115_p32_exactZ32s_231.txt` |

**`realization/checks/cgpt_records28_32_b/NOTES.md`**

| line | cited | proposed replacement |
|---|---|---|
| 13 | `s88_p28_exactb28w_1.txt` | `search/solutions/s88_p28_exactb28w_1.txt` |
| 14 | `s107_p31_exactj31P_94.txt` | `search/solutions/s107_p31_exactj31P_94.txt` |
| 14 | `s115_p32_exactZ32s_120.txt` | `search/solutions/s115_p32_exactZ32s_120.txt` |
| 14 | `s115_p32_exactZ32s_231.txt` | `search/solutions/s115_p32_exactZ32s_231.txt` |
| 15 | `realization/moderate/explicit13/methods/erk28_88_a.txt` | `search/solutions/s88_p28_exactb28w_1.txt` |
| 16 | `realization/moderate/explicit13/methods/erk31_107_a.txt` | `search/solutions/s107_p31_exactj31P_94.txt` |
| 17 | `realization/diag32/methods/erk32_115_Z32s_120d.txt` | `search/solutions/s115_p32_exactZ32s_120.txt` |
| 18 | `erk32_115_Z32s_231d.txt` | `search/solutions/s115_p32_exactZ32s_231.txt` |

**`realization/checks/cgpt_reduced33_38_a/CHECK.md`**

| line | cited | proposed replacement |
|---|---|---|
| 9 | `search/solutions/s209_p38_dense22_1.txt` | (deleted 2026-12-12; 209 stages, more than the 166 of the record at order 38; source: `cgpt/order38/method38.py`) |
| 9 | `s126_p33_reduced_1.txt` | (deleted 2026-12-12; 126 stages, more than the 122 of the record at order 33; source: `cgpt/reduced33-38/reduce.py`) |
| 9 | `s134_p34_reduced_1.txt` | (deleted 2026-12-12; 134 stages, more than the 131 of the record at order 34; source: `cgpt/reduced33-38/reduce.py`) |
| 23 | `s209_p38_dense22_1.txt` | (deleted 2026-12-12; 209 stages, more than the 166 of the record at order 38; source: `cgpt/order38/method38.py`) |
| 24 | `s126_p33_reduced_1.txt` | (deleted 2026-12-12; 126 stages, more than the 122 of the record at order 33; source: `cgpt/reduced33-38/reduce.py`) |
| 25 | `s134_p34_reduced_1.txt` | (deleted 2026-12-12; 134 stages, more than the 131 of the record at order 34; source: `cgpt/reduced33-38/reduce.py`) |
| 31 | `s158_p37_reduced_1.txt` | (deleted 2026-12-12; 158 stages, more than the 157 of the record at order 37; source: `cgpt/reduced33-38/reduce.py`) |
| 73 | `s158_p37_reduced_1.txt` | (deleted 2026-12-12; 158 stages, more than the 157 of the record at order 37; source: `cgpt/reduced33-38/reduce.py`) |
| 297 | `s158_p37_reduced_1.txt` | (deleted 2026-12-12; 158 stages, more than the 157 of the record at order 37; source: `cgpt/reduced33-38/reduce.py`) |

**`realization/checks/cgpt_reduced33_38_b/CHECK.md`**

| line | cited | proposed replacement |
|---|---|---|
| 7 | `s209_p38_dense22_1.txt` | (deleted 2026-12-12; 209 stages, more than the 166 of the record at order 38; source: `cgpt/order38/method38.py`) |
| 7 | `s126_p33_reduced_1.txt` | (deleted 2026-12-12; 126 stages, more than the 122 of the record at order 33; source: `cgpt/reduced33-38/reduce.py`) |
| 8 | `s134_p34_reduced_1.txt` | (deleted 2026-12-12; 134 stages, more than the 131 of the record at order 34; source: `cgpt/reduced33-38/reduce.py`) |

**`realization/checks/cgpt_reduced33_38_b/NOTES.md`**

| line | cited | proposed replacement |
|---|---|---|
| 17 | `s209_p38_dense22_1.txt` | (deleted 2026-12-12; 209 stages, more than the 166 of the record at order 38; source: `cgpt/order38/method38.py`) |
| 17 | `s126_p33_reduced_1.txt` | (deleted 2026-12-12; 126 stages, more than the 122 of the record at order 33; source: `cgpt/reduced33-38/reduce.py`) |
| 17 | `s134_p34_reduced_1.txt` | (deleted 2026-12-12; 134 stages, more than the 131 of the record at order 34; source: `cgpt/reduced33-38/reduce.py`) |
| 139 | `search/solutions/s143_p34_dense18_1.txt` | (deleted 2026-12-12; 143 stages, more than the 131 of the record at order 34; source: `cgpt/order34/build.py`) |

**`realization/checks/end_profiles_a/CHECK.md`**

| line | cited | proposed replacement |
|---|---|---|
| 235 | `s20_47_a.txt` | `search/solutions/s47_p20_cgpt.txt` |

**`realization/checks/end_profiles_b/CHECK.md`**

| line | cited | proposed replacement |
|---|---|---|
| 34 | `s20_47_a.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 76 | `s47_310.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 95 | `s20_47_a.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 95 | `erk23_60_a.txt` | `search/solutions/s60_p23_cgpt.txt` |

**`realization/checks/explicit32_115_a/CHECK.md`**

| line | cited | proposed replacement |
|---|---|---|
| 5 | `../../diag32/methods/erk32_115_Z32s_231d.txt` | `search/solutions/s115_p32_exactZ32s_231.txt` |
| 6 | `erk32_115_Z32s_120d.txt` | `search/solutions/s115_p32_exactZ32s_120.txt` |

**`realization/checks/explicit32_115_b/CHECK.md`**

| line | cited | proposed replacement |
|---|---|---|
| 4 | `realization/diag32/methods/erk32_115_Z32s_231d.txt` | `search/solutions/s115_p32_exactZ32s_231.txt` |
| 4 | `erk32_115_Z32s_120d.txt` | `search/solutions/s115_p32_exactZ32s_120.txt` |
| 26 | `erk32_115_Z32s_231d.txt` | `search/solutions/s115_p32_exactZ32s_231.txt` |
| 27 | `erk32_115_Z32s_120d.txt` | `search/solutions/s115_p32_exactZ32s_120.txt` |

**`realization/checks/explicit32_a/CHECK.md`**

| line | cited | proposed replacement |
|---|---|---|
| 3 | `realization/moderate/explicit32/methods/erk32_118_a.txt` | (deleted 2026-12-12; 118 stages, more than the 115 of the record at order 32; construction described in `realization/moderate/explicit32/NOTES.md`) |
| 3 | `erk32_118_b.txt` | (deleted 2026-12-12; 118 stages, more than the 115 of the record at order 32; construction described in `realization/moderate/explicit32/NOTES.md`) |

**`realization/checks/explicit33_a/CHECK.md`**

| line | cited | proposed replacement |
|---|---|---|
| 5 | `erk33_122_A33t_1d.txt` | `search/solutions/s122_p33_exactA33t_1.txt` |
| 6 | `erk33_122_A33t_2d.txt` | `search/solutions/s122_p33_exactA33t_2.txt` |
| 6 | `erk33_122_A33u_1d.txt` | `search/solutions/s122_p33_exactA33u_1.txt` |
| 8 | `erk33_123_A33a_35d.txt` | (deleted 2026-12-12; 123 stages, more than the 122 of the record at order 33; construction described in `realization/explicit33/NOTES.md`) |
| 223 | `../../diag32/methods/erk32_115_Z32s_120d.txt` | `search/solutions/s115_p32_exactZ32s_120.txt` |

**`realization/checks/explicit33_a/NOTES.md`**

| line | cited | proposed replacement |
|---|---|---|
| 12 | `../../explicit33/methods/erk33_122_A33t_1d.txt` | `search/solutions/s122_p33_exactA33t_1.txt` |

**`realization/checks/explicit33_b/CHECK.md`**

| line | cited | proposed replacement |
|---|---|---|
| 4 | `methods/erk33_122_A33t_1d.txt` | `search/solutions/s122_p33_exactA33t_1.txt` |
| 4 | `erk33_122_A33t_2d.txt` | `search/solutions/s122_p33_exactA33t_2.txt` |
| 5 | `erk33_122_A33u_1d.txt` | `search/solutions/s122_p33_exactA33u_1.txt` |
| 214 | `methods/erk33_122_A33t_1d.txt` | `search/solutions/s122_p33_exactA33t_1.txt` |
| 215 | `methods/erk33_122_A33t_1d.txt` | `search/solutions/s122_p33_exactA33t_1.txt` |
| 216 | `methods/erk33_122_A33t_1d.txt` | `search/solutions/s122_p33_exactA33t_1.txt` |
| 217 | `methods/erk33_122_A33t_1d.txt` | `search/solutions/s122_p33_exactA33t_1.txt` |
| 218 | `methods/erk33_122_A33t_1d.txt` | `search/solutions/s122_p33_exactA33t_1.txt` |
| 219 | `methods/erk32_115_Z32s_231d.txt` | `search/solutions/s115_p32_exactZ32s_231.txt` |
| 220 | `methods/erk33_122_A33t_1d.txt` | `search/solutions/s122_p33_exactA33t_1.txt` |

**`realization/checks/explicit34_a/CHECK.md`**

| line | cited | proposed replacement |
|---|---|---|
| 7 | `../../explicit34/methods/erk34_131_B34a_1d.txt` | `search/solutions/s131_p34_exactB34a_1.txt` |
| 7 | `erk34_131_B34a_59d.txt` | `search/solutions/s131_p34_exactB34a_59.txt` |
| 8 | `search/solutions/s131_p34_B34a_1.txt` | `search/solutions/s131_p34_exactB34a_1.txt` |
| 120 | `realization/moderate/explicit20b/methods/s20_47_a.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 132 | `erk33_122_A33t_1d.txt` | `search/solutions/s122_p33_exactA33t_1.txt` |

**`realization/checks/explicit34_a/NOTES.md`**

| line | cited | proposed replacement |
|---|---|---|
| 25 | `realization/explicit33/methods/erk33_122_A33t_1d.txt` | `search/solutions/s122_p33_exactA33t_1.txt` |
| 26 | `realization/moderate/explicit20b/methods/s20_47_a.txt` | `search/solutions/s47_p20_cgpt.txt` |

**`realization/checks/explicit34_b/CHECK.md`**

| line | cited | proposed replacement |
|---|---|---|
| 5 | `methods/erk34_131_B34a_1d.txt` | `search/solutions/s131_p34_exactB34a_1.txt` |
| 5 | `erk34_131_B34a_59d.txt` | `search/solutions/s131_p34_exactB34a_59.txt` |
| 15 | `realization/moderate/explicit20b/methods/s20_47_a.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 108 | `moderate/explicit20b/methods/s20_47_a.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 150 | `s20_47_a.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 153 | `methods/s20_47_a_110d.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 163 | `methods/erk34_131_B34a_1d_seed110.txt` | `search/solutions/s131_p34_exactB34a_1.txt` |
| 166 | `methods/erk34_131_B34a_59d_seed110.txt` | `search/solutions/s131_p34_exactB34a_59.txt` |
| 199 | `explicit33/methods/erk33_122_A33t_1d.txt` | `search/solutions/s122_p33_exactA33t_1.txt` |
| 230 | `methods/erk34_131_B34a_1d_seed110.txt` | `search/solutions/s131_p34_exactB34a_1.txt` |
| 230 | `erk34_131_B34a_59d_seed110.txt` | `search/solutions/s131_p34_exactB34a_59.txt` |
| 231 | `methods/s20_47_a_110d.txt` | `search/solutions/s47_p20_cgpt.txt` |

**`realization/checks/growth/CHECK.md`**

| line | cited | proposed replacement |
|---|---|---|
| 108 | `search/solutions/s18_p11_nsgeo_lob18_k.txt` | (deleted 2026-12-12; 18 stages, more than the 17 of the record at order 11; source: `search/designs_hi.py`) |

**`realization/checks/growth10/CHECK.md`**

| line | cited | proposed replacement |
|---|---|---|
| 149 | `cgpt/exact-stage-gaps/s49-p20.txt` | (deleted 2026-12-12; 49 stages, more than the 47 of the record at order 20; construction described in `cgpt/exact-stage-gaps/README.md`) |

**`realization/checks/one_more_order12_nonlinear/CHECK.md`**

| line | cited | proposed replacement |
|---|---|---|
| 8 | `methods/s19_p12_small.txt` | `search/solutions/s19_p12_realization_small.txt` |
| 8 | `methods/s19_p12_first.txt` | `search/solutions/s19_p12_realization_first.txt` |
| 120 | `cert_s19_p12_small.txt` | `search/solutions/s19_p12_realization_small.txt` |
| 140 | `../../one_more/order12_nonlinear/methods/s19_p12_small.txt` | `search/solutions/s19_p12_realization_small.txt` |
| 140 | `cert_s19_p12_small.txt` | `search/solutions/s19_p12_realization_small.txt` |
| 141 | `../../one_more/order12_nonlinear/methods/s19_p12_small.txt` | `search/solutions/s19_p12_realization_small.txt` |
| 142 | `cert_s19_p12_small.txt` | `search/solutions/s19_p12_realization_small.txt` |

**`realization/checks/order12/CHECK_ORDER12.md`**

| line | cited | proposed replacement |
|---|---|---|
| 212 | `s18_p11_nsgeo_lob18_k.txt` | (deleted 2026-12-12; 18 stages, more than the 17 of the record at order 11; source: `search/designs_hi.py`) |

**`realization/checks/order13_nonlinear/CHECK.md`**

| line | cited | proposed replacement |
|---|---|---|
| 9 | `methods/s22_p13_first.txt` | `search/solutions/s22_p13_realization_first.txt` |
| 139 | `cert_s22_p13_first.txt` | `search/solutions/s22_p13_realization_first.txt` |
| 186 | `../../one_more/order13_nonlinear/methods/s22_p13_first.txt` | `search/solutions/s22_p13_realization_first.txt` |
| 187 | `../../one_more/order13_nonlinear/methods/s22_p13_first.txt` | `search/solutions/s22_p13_realization_first.txt` |
| 188 | `cert_s22_p13_first.txt` | `search/solutions/s22_p13_realization_first.txt` |
| 189 | `cert_s22_p13_first.txt` | `search/solutions/s22_p13_realization_first.txt` |
| 191 | `cert_s22_p13_first.txt` | `search/solutions/s22_p13_realization_first.txt` |

**`realization/checks/order14_nonlinear/CHECK.md`**

| line | cited | proposed replacement |
|---|---|---|
| 9 | `methods/s25_p14_small.txt` | `search/solutions/s25_p14_realization_small.txt` |
| 144 | `cert_s25_p14_small.txt` | `search/solutions/s25_p14_realization_small.txt` |
| 195 | `../../one_more/order14_nonlinear2/methods/s25_p14_small.txt` | `search/solutions/s25_p14_realization_small.txt` |
| 196 | `../../one_more/order14_nonlinear2/methods/s25_p14_small.txt` | `search/solutions/s25_p14_realization_small.txt` |

**`realization/checks/order15_28/CHECK.md`**

| line | cited | proposed replacement |
|---|---|---|
| 9 | `one_more/order15/methods/s28_p15_first.txt` | `search/solutions/s28_p15_realization_first.txt` |
| 198 | `../../one_more/order15/methods/s28_p15_first.txt` | `search/solutions/s28_p15_realization_first.txt` |
| 201 | `cert_s28_p15.txt` | `search/solutions/s28_p15_realization_first.txt` |
| 203 | `cert_s28_p15.txt` | `search/solutions/s28_p15_realization_first.txt` |

**`realization/checks/order16_lower_a/CHECK.md`**

| line | cited | proposed replacement |
|---|---|---|
| 98 | `../../one_more/order12_nonlinear/methods/s19_p12_first.txt` | `search/solutions/s19_p12_realization_first.txt` |

**`realization/checks/order17_32a/CHECK.md`**

| line | cited | proposed replacement |
|---|---|---|
| 110 | `cert_s28_p15.txt` | `search/solutions/s28_p15_realization_first.txt` |
| 110 | `s35_p17_first.txt` | `search/solutions/s35_p17_realization_first.txt` |
| 110 | `s35_p17_a.txt` | `search/solutions/s35_p17_realization_a.txt` |

**`realization/checks/order17_32b/CHECK.md`**

| line | cited | proposed replacement |
|---|---|---|
| 108 | `erk28_89_a.txt` | (deleted 2026-12-12; 89 stages, more than the 88 of the record at order 28; construction described in `realization/moderate/explicit8/NOTES.md`) |

**`realization/checks/order18_35b/CHECK.md`**

| line | cited | proposed replacement |
|---|---|---|
| 113 | `s49-p20.txt` | (deleted 2026-12-12; 49 stages, more than the 47 of the record at order 20; construction described in `cgpt/exact-stage-gaps/README.md`) |

**`realization/checks/order22_exact/CHECK.md`**

| line | cited | proposed replacement |
|---|---|---|
| 11 | `cgpt/priority-work/s56-p22.txt` | `search/solutions/s56_p22_cgpt.txt` |
| 112 | `s56-p22.txt` | `search/solutions/s56_p22_cgpt.txt` |
| 120 | `s56-p22.txt` | `search/solutions/s56_p22_cgpt.txt` |
| 120 | `s19_p12_smallcoef.txt` | `search/solutions/s19_p12_realization_smallcoef.txt` |
| 122 | `s56-p22.txt` | `search/solutions/s56_p22_cgpt.txt` |
| 128 | `cgpt/priority-work/s56-p22.txt` | `search/solutions/s56_p22_cgpt.txt` |

**`realization/checks/order22_exact/PROOF.md`**

| line | cited | proposed replacement |
|---|---|---|
| 10 | `../../../cgpt/priority-work/s56-p22.txt` | `search/solutions/s56_p22_cgpt.txt` |

**`realization/checks/orders16_21_exact/CHECK.md`**

| line | cited | proposed replacement |
|---|---|---|
| 9 | `one_more/order16_31/methods/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 11 | `cgpt/priority-work/s52-p21.txt` | `search/solutions/s52_p21_cgpt.txt` |
| 109 | `s52-p21.txt` | `search/solutions/s52_p21_cgpt.txt` |
| 116 | `one_more/order16_31/methods/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 124 | `s52-p21.txt` | `search/solutions/s52_p21_cgpt.txt` |

**`realization/checks/orders16_21_exact/PROOF.md`**

| line | cited | proposed replacement |
|---|---|---|
| 44 | `../../../cgpt/priority-work/s52-p21.txt` | `search/solutions/s52_p21_cgpt.txt` |

**`realization/checks/orders18_19_exact/PROOF.md`**

| line | cited | proposed replacement |
|---|---|---|
| 10 | `s39_p18_first.txt` | `search/solutions/s39_p18_realization_first.txt` |
| 10 | `../../moderate/explicit18two/methods/s39_p18_first.txt` | `search/solutions/s39_p18_realization_first.txt` |
| 11 | `s43_p19_first.txt` | `search/solutions/s43_p19_realization_first.txt` |
| 11 | `../../moderate/explicit19two/methods/s43_p19_first.txt` | `search/solutions/s43_p19_realization_first.txt` |

**`realization/checks/orders20_23_exact/CHECK.md`**

| line | cited | proposed replacement |
|---|---|---|
| 17 | `s47-p20.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 17 | `s60-p23.txt` | `search/solutions/s60_p23_cgpt.txt` |
| 18 | `s20_47_a.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 18 | `erk23_60_a.txt` | `search/solutions/s60_p23_cgpt.txt` |
| 144 | `s47-p20.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 144 | `s60-p23.txt` | `search/solutions/s60_p23_cgpt.txt` |
| 151 | `s47-p20.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 151 | `s60-p23.txt` | `search/solutions/s60_p23_cgpt.txt` |

**`realization/checks/orders20_23_exact/PROOF.md`**

| line | cited | proposed replacement |
|---|---|---|
| 3 | `s47-p20.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 3 | `s60-p23.txt` | `search/solutions/s60_p23_cgpt.txt` |

**`realization/checks/orders24_25_exact/CHECK.md`**

| line | cited | proposed replacement |
|---|---|---|
| 17 | `s65-p24.txt` | `search/solutions/s65_p24_cgpt.txt` |
| 17 | `s71-p25.txt` | `search/solutions/s71_p25_cgpt.txt` |
| 18 | `erk24_65_a.txt` | `search/solutions/s65_p24_cgpt.txt` |
| 18 | `erk25_71_a.txt` | `search/solutions/s71_p25_cgpt.txt` |
| 161 | `s65-p24.txt` | `search/solutions/s65_p24_cgpt.txt` |
| 161 | `s71-p25.txt` | `search/solutions/s71_p25_cgpt.txt` |

**`realization/checks/orders24_25_exact/PROOF.md`**

| line | cited | proposed replacement |
|---|---|---|
| 10 | `erk24_65_a.txt` | `search/solutions/s65_p24_cgpt.txt` |
| 10 | `s65-p24.txt` | `search/solutions/s65_p24_cgpt.txt` |
| 10 | `../../../cgpt/certify-24/s65-p24.txt` | `search/solutions/s65_p24_cgpt.txt` |
| 11 | `erk25_71_a.txt` | `search/solutions/s71_p25_cgpt.txt` |
| 11 | `s71-p25.txt` | `search/solutions/s71_p25_cgpt.txt` |
| 11 | `../../../cgpt/certify-24/s71-p25.txt` | `search/solutions/s71_p25_cgpt.txt` |

**`realization/checks/orders26_27_exact/CHECK.md`**

| line | cited | proposed replacement |
|---|---|---|
| 11 | `s25_p14_minerr.txt` | `search/solutions/s25_p14_realization_minerr.txt` |
| 173 | `s76-p26.txt` | `search/solutions/s76_p26_cgpt.txt` |
| 173 | `s83-p27.txt` | `search/solutions/s83_p27_cgpt.txt` |
| 175 | `realization/moderate/explicit7/data/s25_p14_minerr.txt` | `search/solutions/s25_p14_realization_minerr.txt` |

**`realization/checks/orders26_27_exact/PROOF.md`**

| line | cited | proposed replacement |
|---|---|---|
| 10 | `s76-p26.txt` | `search/solutions/s76_p26_cgpt.txt` |
| 10 | `../../../cgpt/certify-26-27/s76-p26.txt` | `search/solutions/s76_p26_cgpt.txt` |
| 11 | `s83-p27.txt` | `search/solutions/s83_p27_cgpt.txt` |
| 11 | `../../../cgpt/certify-26-27/s83-p27.txt` | `search/solutions/s83_p27_cgpt.txt` |
| 29 | `s25_p14_minerr.txt` | `search/solutions/s25_p14_realization_minerr.txt` |

**`realization/checks/parallel_high_order_a/CHECK.md`**

| line | cited | proposed replacement |
|---|---|---|
| 172 | `erk29_94_a.txt` | `search/solutions/s94_p29_certify29_c29s.txt` |

**`realization/checks/recipe_enum_a/CHECK.md`**

| line | cited | proposed replacement |
|---|---|---|
| 131 | `explicit18two/methods/s39_p18_first.txt` | `search/solutions/s39_p18_realization_first.txt` |
| 132 | `explicit19two/methods/s43_p19_first.txt` | `search/solutions/s43_p19_realization_first.txt` |
| 133 | `explicit20b/methods/s20_47_a.txt` | `search/solutions/s47_p20_cgpt.txt` |

**`realization/checks/recipe_enum_b/CHECK.md`**

| line | cited | proposed replacement |
|---|---|---|
| 85 | `s39_p18_first.txt` | `search/solutions/s39_p18_realization_first.txt` |

**`realization/checks/spancheck_tool_a/CHECK.md`**

| line | cited | proposed replacement |
|---|---|---|
| 162 | `cgpt_s58_p21_nf.txt` | (deleted 2026-12-12; 58 stages, more than the 52 of the record at order 21; construction described in `realization/checks/tools/spancheck/NOTES.md`) |

**`realization/checks/spancheck_tool_b/CHECK.md`**

| line | cited | proposed replacement |
|---|---|---|
| 137 | `analysis/certify18/s18_p11_exact_lob18_k156A.txt` | (deleted 2026-12-12; 18 stages, more than the 17 of the record at order 11) |

**`realization/checks/tools/spancheck/NOTES.md`**

| line | cited | proposed replacement |
|---|---|---|
| 248 | `../../../../cgpt/order21/s58-p21.txt` | (deleted 2026-12-12; 58 stages, more than the 52 of the record at order 21; construction described in `cgpt/order21/README.md`) |
| 248 | `inputs/cgpt_s58_p21_nf.txt` | (deleted 2026-12-12; 58 stages, more than the 52 of the record at order 21; construction described in `realization/checks/tools/spancheck/NOTES.md`) |
| 277 | `cgpt_s58_p21_nf.txt` | (deleted 2026-12-12; 58 stages, more than the 52 of the record at order 21; construction described in `realization/checks/tools/spancheck/NOTES.md`) |

**`realization/checks/tools/spancheck/README.md`**

| line | cited | proposed replacement |
|---|---|---|
| 47 | `../../../../analysis/certify18/s18_p11_exact_lob18_k156A.txt` | (deleted 2026-12-12; 18 stages, more than the 17 of the record at order 11) |
| 49 | `inputs/cgpt_s58_p21_nf.txt` | (deleted 2026-12-12; 58 stages, more than the 52 of the record at order 21; construction described in `realization/checks/tools/spancheck/NOTES.md`) |
| 74 | `analysis/certify18/s18_p11_exact_lob18_k156A.txt` | (deleted 2026-12-12; 18 stages, more than the 17 of the record at order 11) |

**`realization/checks/zhang_review_a/CHECK.md`**

| line | cited | proposed replacement |
|---|---|---|
| 153 | `s19_p12_small.txt` | `search/solutions/s19_p12_realization_small.txt` |

**`realization/checks/zhang_review_a/NOTES.md`**

| line | cited | proposed replacement |
|---|---|---|
| 9 | `../../one_more/order12_nonlinear/methods/s19_p12_small.txt` | `search/solutions/s19_p12_realization_small.txt` |

**`realization/checks/zhang_review_b/CHECK.md`**

| line | cited | proposed replacement |
|---|---|---|
| 237 | `../../one_more/order12_nonlinear/methods/s19_p12_small.txt` | `search/solutions/s19_p12_realization_small.txt` |
| 238 | `../../one_more/order12_nonlinear/methods/s19_p12_small.txt` | `search/solutions/s19_p12_realization_small.txt` |
| 239 | `../../one_more/order12_nonlinear/methods/s19_p12_small.txt` | `search/solutions/s19_p12_realization_small.txt` |
| 240 | `../../one_more/order12_nonlinear/methods/s19_p12_small.txt` | `search/solutions/s19_p12_realization_small.txt` |
| 241 | `../../one_more/order14_nonlinear2/methods/s25_p14_small.txt` | `search/solutions/s25_p14_realization_small.txt` |

**`realization/connections/NOTES.md`**

| line | cited | proposed replacement |
|---|---|---|
| 526 | `../one_more/order12_opt/methods/s19_p12_balanced.txt` | `search/solutions/s19_p12_realization_balanced.txt` |

**`realization/diag32/NOTES.md`**

| line | cited | proposed replacement |
|---|---|---|
| 39 | `data/s39_p18_first.txt` | `search/solutions/s39_p18_realization_first.txt` |
| 68 | `methods/erk32_115_Z32s_231d.txt` | `search/solutions/s115_p32_exactZ32s_231.txt` |
| 68 | `methods/erk32_115_Z32s_120d.txt` | `search/solutions/s115_p32_exactZ32s_120.txt` |

**`realization/erk_dirk_map/NOTES.md`**

| line | cited | proposed replacement |
|---|---|---|
| 105 | `one_more/order13_nonlinear/methods/s22_p13_first.txt` | `search/solutions/s22_p13_realization_first.txt` |
| 106 | `checks/order15_28/cert_s28_p15.txt` | `search/solutions/s28_p15_realization_first.txt` |
| 106 | `one_more/order16_31/methods/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 107 | `one_more/order17c/methods/s35_p17_first.txt` | `search/solutions/s35_p17_realization_first.txt` |

**`realization/explicit18_38/NOTES.md`**

| line | cited | proposed replacement |
|---|---|---|
| 11 | `../moderate/explicit18two/methods/s39_p18_first.txt` | `search/solutions/s39_p18_realization_first.txt` |

**`realization/explicit33/NOTES.md`**

| line | cited | proposed replacement |
|---|---|---|
| 28 | `erk33_122_A33t_1d.txt` | `search/solutions/s122_p33_exactA33t_1.txt` |
| 29 | `erk33_122_A33t_2d.txt` | `search/solutions/s122_p33_exactA33t_2.txt` |
| 30 | `erk33_122_A33u_1d.txt` | `search/solutions/s122_p33_exactA33u_1.txt` |
| 47 | `data/s39_p18_first.txt` | `search/solutions/s39_p18_realization_first.txt` |
| 57 | `erk33_123_A33a_35d.txt` | (deleted 2026-12-12; 123 stages, more than the 122 of the record at order 33; construction described in `realization/explicit33/NOTES.md`) |
| 58 | `erk33_123_A33a_70d.txt` | (deleted 2026-12-12; 123 stages, more than the 122 of the record at order 33; construction described in `realization/explicit33/NOTES.md`) |
| 85 | `data/s39_p18_first.txt` | `search/solutions/s39_p18_realization_first.txt` |
| 149 | `methods/erk33_122_A33t_1d.txt` | `search/solutions/s122_p33_exactA33t_1.txt` |
| 149 | `erk33_122_A33t_2d.txt` | `search/solutions/s122_p33_exactA33t_2.txt` |
| 150 | `methods/erk33_123_A33a_35d.txt` | (deleted 2026-12-12; 123 stages, more than the 122 of the record at order 33; construction described in `realization/explicit33/NOTES.md`) |
| 150 | `erk33_123_A33a_70d.txt` | (deleted 2026-12-12; 123 stages, more than the 122 of the record at order 33; construction described in `realization/explicit33/NOTES.md`) |
| 153 | `methods/erk33_122_A33u_1d.txt` | `search/solutions/s122_p33_exactA33u_1.txt` |
| 177 | `data/s39_p18_first.txt` | `search/solutions/s39_p18_realization_first.txt` |
| 179 | `data/s39_p18_first.txt` | `search/solutions/s39_p18_realization_first.txt` |
| 182 | `data/s39_p18_first.txt` | `search/solutions/s39_p18_realization_first.txt` |
| 183 | `data/s39_p18_first.txt` | `search/solutions/s39_p18_realization_first.txt` |
| 185 | `data/s39_p18_first.txt` | `search/solutions/s39_p18_realization_first.txt` |
| 186 | `tmp/erk33_123_A33a_35d.txt` | (deleted 2026-12-12; 123 stages, more than the 122 of the record at order 33; construction described in `realization/explicit33/NOTES.md`) |
| 187 | `tmp/erk33_123_A33a_35d.txt` | (deleted 2026-12-12; 123 stages, more than the 122 of the record at order 33; construction described in `realization/explicit33/NOTES.md`) |
| 190 | `../moderate/explicit18two/methods/s39_p18_first.txt` | `search/solutions/s39_p18_realization_first.txt` |
| 210 | `methods/erk33_122_A33u_1d.txt` | `search/solutions/s122_p33_exactA33u_1.txt` |

**`realization/explicit34/NOTES.md`**

| line | cited | proposed replacement |
|---|---|---|
| 22 | `search/solutions/s143_p34_dense18_1.txt` | (deleted 2026-12-12; 143 stages, more than the 131 of the record at order 34; source: `cgpt/order34/build.py`) |
| 26 | `methods/erk34_131_B34a_1d.txt` | `search/solutions/s131_p34_exactB34a_1.txt` |
| 26 | `erk34_131_B34a_59d.txt` | `search/solutions/s131_p34_exactB34a_59.txt` |
| 31 | `erk34_131_B34a_1d.txt` | `search/solutions/s131_p34_exactB34a_1.txt` |
| 32 | `erk34_131_B34a_59d.txt` | `search/solutions/s131_p34_exactB34a_59.txt` |
| 152 | `tmp/erk34_131_B34a_1d.txt` | `search/solutions/s131_p34_exactB34a_1.txt` |
| 188 | `data/s39_p18_first.txt` | `search/solutions/s39_p18_realization_first.txt` |
| 252 | `../checks/explicit34_b/methods/s20_47_a_110d.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 254 | `../checks/explicit34_b/methods/erk34_131_B34a_1d_seed110.txt` | `search/solutions/s131_p34_exactB34a_1.txt` |
| 254 | `erk34_131_B34a_59d_seed110.txt` | `search/solutions/s131_p34_exactB34a_59.txt` |
| 270 | `methods/erk34_131_B34a_1d.txt` | `search/solutions/s131_p34_exactB34a_1.txt` |
| 270 | `erk34_131_B34a_59d.txt` | `search/solutions/s131_p34_exactB34a_59.txt` |
| 270 | `search/solutions/s131_p34_B34a_1.txt` | `search/solutions/s131_p34_exactB34a_1.txt` |
| 286 | `../moderate/explicit20b/methods/s20_47_a.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 287 | `tmp/erk34_131_B34a_1d.txt` | `search/solutions/s131_p34_exactB34a_1.txt` |
| 292 | `data/s39_p18_first.txt` | `search/solutions/s39_p18_realization_first.txt` |
| 295 | `../moderate/explicit20b/methods/s20_47_a.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 295 | `../moderate/explicit18two/methods/s39_p18_first.txt` | `search/solutions/s39_p18_realization_first.txt` |
| 320 | `data/s39_p18_first.txt` | `search/solutions/s39_p18_realization_first.txt` |

**`realization/moderate/cert15/NOTES.md`**

| line | cited | proposed replacement |
|---|---|---|
| 11 | `erk15_30_cert.txt` | (deleted 2026-12-12; 30 stages, more than the 28 of the record at order 15; construction described in `realization/moderate/cert15/NOTES.md`) |
| 11 | `../explicit2/methods/erk15_30_b.txt` | (deleted 2026-12-12; 30 stages, more than the 28 of the record at order 15; construction described in `realization/moderate/explicit2/NOTES.md`) |
| 143 | `enclosures.txt` | (deleted 2026-12-12; 30 stages, more than the 28 of the record at order 15; construction described in `realization/moderate/cert15/NOTES.md`) |
| 182 | `enclosures.txt` | (deleted 2026-12-12; 30 stages, more than the 28 of the record at order 15; construction described in `realization/moderate/cert15/NOTES.md`) |
| 183 | `enclosures.txt` | (deleted 2026-12-12; 30 stages, more than the 28 of the record at order 15; construction described in `realization/moderate/cert15/NOTES.md`) |
| 184 | `tmp/n5.txt` | (deleted 2026-12-12; 30 stages, more than the 28 of the record at order 15; construction described in `realization/moderate/cert15/NOTES.md`) |
| 186 | `enclosures.txt` | (deleted 2026-12-12; 30 stages, more than the 28 of the record at order 15; construction described in `realization/moderate/cert15/NOTES.md`) |
| 187 | `enclosures.txt` | (deleted 2026-12-12; 30 stages, more than the 28 of the record at order 15; construction described in `realization/moderate/cert15/NOTES.md`) |
| 187 | `erk15_30_cert.txt` | (deleted 2026-12-12; 30 stages, more than the 28 of the record at order 15; construction described in `realization/moderate/cert15/NOTES.md`) |

**`realization/moderate/explicit11/NOTES.md`**

| line | cited | proposed replacement |
|---|---|---|
| 88 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 88 | `data/s19_p12_smallcoef.txt` | `search/solutions/s19_p12_realization_smallcoef.txt` |

**`realization/moderate/explicit12/NOTES.md`**

| line | cited | proposed replacement |
|---|---|---|
| 12 | `erk29_95_a.txt` | (deleted 2026-12-12; 95 stages, more than the 94 of the record at order 29; construction described in `realization/moderate/explicit12/NOTES.md`) |
| 13 | `erk29_94_a.txt` | `search/solutions/s94_p29_certify29_c29s.txt` |
| 14 | `erk30_101_a.txt` | (deleted 2026-12-12; 101 stages, more than the 100 of the record at order 30; construction described in `realization/moderate/explicit12/NOTES.md`) |
| 15 | `erk30_100_a.txt` | `search/solutions/s100_p30_certify30.txt` |
| 19 | `s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 68 | `s25_p14_minerr.txt` | `search/solutions/s25_p14_realization_minerr.txt` |
| 124 | `data/s25_p14_minerr.txt` | `search/solutions/s25_p14_realization_minerr.txt` |
| 136 | `methods/erk29_95_a.txt` | (deleted 2026-12-12; 95 stages, more than the 94 of the record at order 29; construction described in `realization/moderate/explicit12/NOTES.md`) |
| 136 | `erk29_94_a.txt` | `search/solutions/s94_p29_certify29_c29s.txt` |
| 136 | `erk30_101_a.txt` | (deleted 2026-12-12; 101 stages, more than the 100 of the record at order 30; construction described in `realization/moderate/explicit12/NOTES.md`) |

**`realization/moderate/explicit13/NOTES.md`**

| line | cited | proposed replacement |
|---|---|---|
| 10 | `methods/erk28_88_a.txt` | `search/solutions/s88_p28_exactb28w_1.txt` |
| 20 | `methods/erk31_107_a.txt` | `search/solutions/s107_p31_exactj31P_94.txt` |
| 141 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |

**`realization/moderate/explicit14/NOTES.md`**

| line | cited | proposed replacement |
|---|---|---|
| 68 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |

**`realization/moderate/explicit17to21/NOTES.md`**

| line | cited | proposed replacement |
|---|---|---|
| 27 | `s18_40_a.txt` | (deleted 2026-12-12; 40 stages, more than the 39 of the record at order 18; construction described in `realization/moderate/explicit17to21/NOTES.md`) |
| 28 | `s19_44_a.txt` | (deleted 2026-12-12; 44 stages, more than the 43 of the record at order 19; construction described in `realization/moderate/explicit17to21/NOTES.md`) |
| 29 | `s20_48_a.txt` | (deleted 2026-12-12; 48 stages, more than the 47 of the record at order 20; construction described in `realization/moderate/explicit17to21/NOTES.md`) |
| 30 | `s21_53_a.txt` | (deleted 2026-12-12; 53 stages, more than the 52 of the record at order 21; construction described in `realization/moderate/explicit17to21/NOTES.md`) |
| 31 | `s22_57_a.txt` | (deleted 2026-12-12; 57 stages, more than the 56 of the record at order 22; construction described in `realization/moderate/explicit17to21/NOTES.md`) |
| 122 | `methods/t18_41.txt` | (deleted 2026-12-12; 41 stages, more than the 39 of the record at order 18; construction described in `realization/moderate/explicit17to21/NOTES.md`) |
| 128 | `methods/s20_48_a.txt` | (deleted 2026-12-12; 48 stages, more than the 47 of the record at order 20; construction described in `realization/moderate/explicit17to21/NOTES.md`) |
| 128 | `data/s19_p12_smallcoef.txt` | `search/solutions/s19_p12_realization_smallcoef.txt` |
| 133 | `methods/t18_41.txt` | (deleted 2026-12-12; 41 stages, more than the 39 of the record at order 18; construction described in `realization/moderate/explicit17to21/NOTES.md`) |

**`realization/moderate/explicit18two/NOTES.md`**

| line | cited | proposed replacement |
|---|---|---|
| 7 | `methods/s39_p18_first.txt` | `search/solutions/s39_p18_realization_first.txt` |
| 22 | `realization/moderate/explicit18two/methods/s39_p18_first.txt` | `search/solutions/s39_p18_realization_first.txt` |
| 23 | `realization/moderate/explicit18two/methods/s39_p18_first.txt` | `search/solutions/s39_p18_realization_first.txt` |

**`realization/moderate/explicit19two/NOTES.md`**

| line | cited | proposed replacement |
|---|---|---|
| 7 | `methods/s43_p19_first.txt` | `search/solutions/s43_p19_realization_first.txt` |
| 23 | `realization/moderate/explicit19two/methods/s43_p19_first.txt` | `search/solutions/s43_p19_realization_first.txt` |
| 24 | `realization/moderate/explicit19two/methods/s43_p19_first.txt` | `search/solutions/s43_p19_realization_first.txt` |

**`realization/moderate/explicit2/NOTES.md`**

| line | cited | proposed replacement |
|---|---|---|
| 14 | `erk15_30_b.txt` | (deleted 2026-12-12; 30 stages, more than the 28 of the record at order 15; construction described in `realization/moderate/explicit2/NOTES.md`) |
| 16 | `erk17_37_a.txt` | (deleted 2026-12-12; 37 stages, more than the 35 of the record at order 17; construction described in `realization/moderate/explicit2/NOTES.md`) |
| 17 | `erk18_41_a.txt` | (deleted 2026-12-12; 41 stages, more than the 39 of the record at order 18; construction described in `realization/moderate/explicit2/NOTES.md`) |
| 18 | `erk19_45_a.txt` | (deleted 2026-12-12; 45 stages, more than the 43 of the record at order 19; construction described in `realization/moderate/explicit2/NOTES.md`) |
| 19 | `erk20_49_a.txt` | (deleted 2026-12-12; 49 stages, more than the 47 of the record at order 20; construction described in `realization/moderate/explicit2/NOTES.md`) |
| 20 | `erk20_50_a.txt` | (deleted 2026-12-12; 50 stages, more than the 47 of the record at order 20; construction described in `realization/moderate/explicit2/NOTES.md`) |
| 22 | `erk15_30_a.txt` | (deleted 2026-12-12; 30 stages, more than the 28 of the record at order 15; construction described in `realization/moderate/explicit2/NOTES.md`) |
| 51 | `../cert15/erk15_30_cert.txt` | (deleted 2026-12-12; 30 stages, more than the 28 of the record at order 15; construction described in `realization/moderate/cert15/NOTES.md`) |
| 76 | `erk20_49_a.txt` | (deleted 2026-12-12; 49 stages, more than the 47 of the record at order 20; construction described in `realization/moderate/explicit2/NOTES.md`) |
| 76 | `erk15_30_b.txt` | (deleted 2026-12-12; 30 stages, more than the 28 of the record at order 15; construction described in `realization/moderate/explicit2/NOTES.md`) |
| 86 | `methods/erk17_37_a.txt` | (deleted 2026-12-12; 37 stages, more than the 35 of the record at order 17; construction described in `realization/moderate/explicit2/NOTES.md`) |
| 88 | `methods/erk18_41_a.txt` | (deleted 2026-12-12; 41 stages, more than the 39 of the record at order 18; construction described in `realization/moderate/explicit2/NOTES.md`) |
| 90 | `methods/erk19_45_a.txt` | (deleted 2026-12-12; 45 stages, more than the 43 of the record at order 19; construction described in `realization/moderate/explicit2/NOTES.md`) |
| 92 | `methods/erk20_50_a.txt` | (deleted 2026-12-12; 50 stages, more than the 47 of the record at order 20; construction described in `realization/moderate/explicit2/NOTES.md`) |
| 93 | `methods/erk20_49_a.txt` | (deleted 2026-12-12; 49 stages, more than the 47 of the record at order 20; construction described in `realization/moderate/explicit2/NOTES.md`) |
| 94 | `methods/erk15_30_a.txt` | (deleted 2026-12-12; 30 stages, more than the 28 of the record at order 15; construction described in `realization/moderate/explicit2/NOTES.md`) |
| 95 | `methods/erk15_30_b.txt` | (deleted 2026-12-12; 30 stages, more than the 28 of the record at order 15; construction described in `realization/moderate/explicit2/NOTES.md`) |
| 100 | `erk20_50_a.txt` | (deleted 2026-12-12; 50 stages, more than the 47 of the record at order 20; construction described in `realization/moderate/explicit2/NOTES.md`) |

**`realization/moderate/explicit20b/NOTES.md`**

| line | cited | proposed replacement |
|---|---|---|
| 3 | `methods/s20_47_a.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 6 | `methods/s20_47_a.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 46 | `s13_p9_quadstruct_m13fix34_seed101_32.txt` | `search/solutions/s13_p9_quadstruct_m13fix34_seed101_32.txt` |
| 77 | `methods/s20_47_a.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 82 | `methods/s20_47_a.txt` | `search/solutions/s47_p20_cgpt.txt` |

**`realization/moderate/explicit20to22/NOTES.md`**

| line | cited | proposed replacement |
|---|---|---|
| 64 | `s22_56_a.txt` | `search/solutions/s56_p22_realization_a.txt` |
| 65 | `s21_52_a.txt` | `search/solutions/s52_p21_realization_a.txt` |
| 67 | `s21_52_b.txt` | `search/solutions/s52_p21_realization_b.txt` |
| 105 | `data/s19_p12_smallcoef.txt` | `search/solutions/s19_p12_realization_smallcoef.txt` |
| 111 | `data/s19_p12_smallcoef.txt` | `search/solutions/s19_p12_realization_smallcoef.txt` |
| 111 | `methods/s22_56_a.txt` | `search/solutions/s56_p22_realization_a.txt` |
| 112 | `methods/s21_52_a.txt` | `search/solutions/s52_p21_realization_a.txt` |

**`realization/moderate/explicit3/NOTES.md`**

| line | cited | proposed replacement |
|---|---|---|
| 41 | `erk21_54_a.txt` | (deleted 2026-12-12; 54 stages, more than the 52 of the record at order 21; construction described in `realization/moderate/explicit3/NOTES.md`) |
| 42 | `erk22_58_a.txt` | (deleted 2026-12-12; 58 stages, more than the 56 of the record at order 22; construction described in `realization/moderate/explicit3/NOTES.md`) |
| 43 | `erk23_62_a.txt` | (deleted 2026-12-12; 62 stages, more than the 60 of the record at order 23; construction described in `realization/moderate/explicit3/NOTES.md`) |
| 43 | `erk23_62_b.txt` | (deleted 2026-12-12; 62 stages, more than the 60 of the record at order 23; construction described in `realization/moderate/explicit3/NOTES.md`) |
| 44 | `erk24_67_a.txt` | (deleted 2026-12-12; 67 stages, more than the 65 of the record at order 24; construction described in `realization/moderate/explicit3/NOTES.md`) |
| 45 | `erk25_74_a.txt` | (deleted 2026-12-12; 74 stages, more than the 71 of the record at order 25; construction described in `realization/moderate/explicit3/NOTES.md`) |
| 46 | `erk26_79_a.txt` | (deleted 2026-12-12; 79 stages, more than the 76 of the record at order 26; construction described in `realization/moderate/explicit3/NOTES.md`) |
| 58 | `../../one_more/order12_opt/methods/s19_p12_smallcoef.txt` | `search/solutions/s19_p12_realization_smallcoef.txt` |
| 63 | `../../one_more/order13_14_opt/methods/s25_p14_smallcoef.txt` | `search/solutions/s25_p14_realization_smallcoef.txt` |
| 126 | `methods/erk21_54_a.txt` | (deleted 2026-12-12; 54 stages, more than the 52 of the record at order 21; construction described in `realization/moderate/explicit3/NOTES.md`) |
| 129 | `data/s19_p12_smallcoef.txt` | `search/solutions/s19_p12_realization_smallcoef.txt` |
| 129 | `methods/erk22_58_a.txt` | (deleted 2026-12-12; 58 stages, more than the 56 of the record at order 22; construction described in `realization/moderate/explicit3/NOTES.md`) |
| 131 | `data/s19_p12_smallcoef.txt` | `search/solutions/s19_p12_realization_smallcoef.txt` |
| 134 | `data/s19_p12_smallcoef.txt` | `search/solutions/s19_p12_realization_smallcoef.txt` |
| 137 | `data/s19_p12_smallcoef.txt` | `search/solutions/s19_p12_realization_smallcoef.txt` |
| 137 | `methods/erk23_62_a.txt` | (deleted 2026-12-12; 62 stages, more than the 60 of the record at order 23; construction described in `realization/moderate/explicit3/NOTES.md`) |
| 141 | `data/s19_p12_smallcoef.txt` | `search/solutions/s19_p12_realization_smallcoef.txt` |
| 141 | `methods/erk24_67_a.txt` | (deleted 2026-12-12; 67 stages, more than the 65 of the record at order 24; construction described in `realization/moderate/explicit3/NOTES.md`) |
| 144 | `data/s25_p14_smallcoef.txt` | `search/solutions/s25_p14_realization_smallcoef.txt` |
| 148 | `data/s25_p14_smallcoef.txt` | `search/solutions/s25_p14_realization_smallcoef.txt` |
| 148 | `data/s19_p12_smallcoef.txt` | `search/solutions/s19_p12_realization_smallcoef.txt` |
| 148 | `methods/erk25_74_a.txt` | (deleted 2026-12-12; 74 stages, more than the 71 of the record at order 25; construction described in `realization/moderate/explicit3/NOTES.md`) |
| 152 | `data/s25_p14_smallcoef.txt` | `search/solutions/s25_p14_realization_smallcoef.txt` |
| 152 | `data/s19_p12_smallcoef.txt` | `search/solutions/s19_p12_realization_smallcoef.txt` |
| 152 | `methods/erk26_79_a.txt` | (deleted 2026-12-12; 79 stages, more than the 76 of the record at order 26; construction described in `realization/moderate/explicit3/NOTES.md`) |

**`realization/moderate/explicit32/NOTES.md`**

| line | cited | proposed replacement |
|---|---|---|
| 36 | `methods/erk32_118_a.txt` | (deleted 2026-12-12; 118 stages, more than the 115 of the record at order 32; construction described in `realization/moderate/explicit32/NOTES.md`) |
| 37 | `methods/erk32_118_b.txt` | (deleted 2026-12-12; 118 stages, more than the 115 of the record at order 32; construction described in `realization/moderate/explicit32/NOTES.md`) |
| 77 | `data/s36_p17_first.txt` | (deleted 2026-12-12; 36 stages, more than the 35 of the record at order 17; construction described in `realization/one_more/order17b/NOTES.md`) |

**`realization/moderate/explicit4/NOTES.md`**

| line | cited | proposed replacement |
|---|---|---|
| 55 | `erk29_97_a.txt` | (deleted 2026-12-12; 97 stages, more than the 94 of the record at order 29; construction described in `realization/moderate/explicit4/NOTES.md`) |
| 56 | `erk29_98_a.txt` | (deleted 2026-12-12; 98 stages, more than the 94 of the record at order 29; construction described in `realization/moderate/explicit4/NOTES.md`) |
| 57 | `erk30_103_a.txt` | (deleted 2026-12-12; 103 stages, more than the 100 of the record at order 30; construction described in `realization/moderate/explicit4/NOTES.md`) |
| 58 | `erk28_91_a.txt` | (deleted 2026-12-12; 91 stages, more than the 88 of the record at order 28; construction described in `realization/moderate/explicit4/NOTES.md`) |
| 59 | `erk27_86_a.txt` | (deleted 2026-12-12; 86 stages, more than the 83 of the record at order 27; construction described in `realization/moderate/explicit4/NOTES.md`) |
| 127 | `data/s25_p14_smallcoef.txt` | `search/solutions/s25_p14_realization_smallcoef.txt` |
| 134 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 134 | `data/s25_p14_smallcoef.txt` | `search/solutions/s25_p14_realization_smallcoef.txt` |
| 134 | `methods/erk29_97_a.txt` | (deleted 2026-12-12; 97 stages, more than the 94 of the record at order 29; construction described in `realization/moderate/explicit4/NOTES.md`) |
| 137 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 137 | `data/s25_p14_smallcoef.txt` | `search/solutions/s25_p14_realization_smallcoef.txt` |
| 137 | `methods/erk30_103_a.txt` | (deleted 2026-12-12; 103 stages, more than the 100 of the record at order 30; construction described in `realization/moderate/explicit4/NOTES.md`) |
| 139 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 139 | `data/s19_p12_smallcoef.txt` | `search/solutions/s19_p12_realization_smallcoef.txt` |
| 139 | `methods/erk28_91_a.txt` | (deleted 2026-12-12; 91 stages, more than the 88 of the record at order 28; construction described in `realization/moderate/explicit4/NOTES.md`) |
| 141 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 141 | `data/s19_p12_smallcoef.txt` | `search/solutions/s19_p12_realization_smallcoef.txt` |
| 141 | `methods/erk27_86_a.txt` | (deleted 2026-12-12; 86 stages, more than the 83 of the record at order 27; construction described in `realization/moderate/explicit4/NOTES.md`) |

**`realization/moderate/explicit5/NOTES.md`**

| line | cited | proposed replacement |
|---|---|---|
| 22 | `erk24_66_a.txt` | (deleted 2026-12-12; 66 stages, more than the 65 of the record at order 24; construction described in `realization/moderate/explicit5/NOTES.md`) |
| 23 | `erk25_73_a.txt` | (deleted 2026-12-12; 73 stages, more than the 71 of the record at order 25; construction described in `realization/moderate/explicit5/NOTES.md`) |
| 24 | `erk26_78_a.txt` | (deleted 2026-12-12; 78 stages, more than the 76 of the record at order 26; construction described in `realization/moderate/explicit5/NOTES.md`) |
| 25 | `erk27_85_a.txt` | (deleted 2026-12-12; 85 stages, more than the 83 of the record at order 27; construction described in `realization/moderate/explicit5/NOTES.md`) |
| 118 | `data/s19_p12_smallcoef.txt` | `search/solutions/s19_p12_realization_smallcoef.txt` |
| 118 | `methods/erk24_66_a.txt` | (deleted 2026-12-12; 66 stages, more than the 65 of the record at order 24; construction described in `realization/moderate/explicit5/NOTES.md`) |
| 120 | `data/s25_p14_smallcoef.txt` | `search/solutions/s25_p14_realization_smallcoef.txt` |
| 120 | `data/s19_p12_smallcoef.txt` | `search/solutions/s19_p12_realization_smallcoef.txt` |
| 120 | `methods/erk25_73_a.txt` | (deleted 2026-12-12; 73 stages, more than the 71 of the record at order 25; construction described in `realization/moderate/explicit5/NOTES.md`) |
| 122 | `data/s25_p14_smallcoef.txt` | `search/solutions/s25_p14_realization_smallcoef.txt` |
| 122 | `data/s19_p12_smallcoef.txt` | `search/solutions/s19_p12_realization_smallcoef.txt` |
| 122 | `methods/erk26_78_a.txt` | (deleted 2026-12-12; 78 stages, more than the 76 of the record at order 26; construction described in `realization/moderate/explicit5/NOTES.md`) |
| 124 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 124 | `data/s19_p12_smallcoef.txt` | `search/solutions/s19_p12_realization_smallcoef.txt` |
| 124 | `methods/erk27_85_a.txt` | (deleted 2026-12-12; 85 stages, more than the 83 of the record at order 27; construction described in `realization/moderate/explicit5/NOTES.md`) |

**`realization/moderate/explicit6/NOTES.md`**

| line | cited | proposed replacement |
|---|---|---|
| 20 | `erk23_61_a.txt` | (deleted 2026-12-12; 61 stages, more than the 60 of the record at order 23; construction described in `realization/moderate/explicit6/NOTES.md`) |
| 21 | `erk25_72_a.txt` | (deleted 2026-12-12; 72 stages, more than the 71 of the record at order 25; construction described in `realization/moderate/explicit6/NOTES.md`) |
| 22 | `erk26_77_a.txt` | (deleted 2026-12-12; 77 stages, more than the 76 of the record at order 26; construction described in `realization/moderate/explicit6/NOTES.md`) |
| 23 | `erk27_84_a.txt` | (deleted 2026-12-12; 84 stages, more than the 83 of the record at order 27; construction described in `realization/moderate/explicit6/NOTES.md`) |
| 24 | `erk28_90_a.txt` | (deleted 2026-12-12; 90 stages, more than the 88 of the record at order 28; construction described in `realization/moderate/explicit6/NOTES.md`) |
| 25 | `erk29_96_a.txt` | (deleted 2026-12-12; 96 stages, more than the 94 of the record at order 29; construction described in `realization/moderate/explicit6/NOTES.md`) |
| 26 | `erk30_102_a.txt` | (deleted 2026-12-12; 102 stages, more than the 100 of the record at order 30; construction described in `realization/moderate/explicit6/NOTES.md`) |
| 131 | `data/s19_p12_smallcoef.txt` | `search/solutions/s19_p12_realization_smallcoef.txt` |
| 133 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 149 | `data/s25_p14_minerr.txt` | `search/solutions/s25_p14_realization_minerr.txt` |
| 153 | `data/s19_p12_smallcoef.txt` | `search/solutions/s19_p12_realization_smallcoef.txt` |
| 153 | `methods/erk26_77_a.txt` | (deleted 2026-12-12; 77 stages, more than the 76 of the record at order 26; construction described in `realization/moderate/explicit6/NOTES.md`) |
| 155 | `data/s19_p12_smallcoef.txt` | `search/solutions/s19_p12_realization_smallcoef.txt` |
| 155 | `methods/erk23_61_a.txt` | (deleted 2026-12-12; 61 stages, more than the 60 of the record at order 23; construction described in `realization/moderate/explicit6/NOTES.md`) |
| 173 | `s32_p16_first.txt` | (deleted 2026-12-12; 32 stages, more than the 31 of the record at order 16; construction described in `realization/moderate/explicit6/NOTES.md`) |

**`realization/moderate/explicit7/NOTES.md`**

| line | cited | proposed replacement |
|---|---|---|
| 13 | `methods/erk24_65_a.txt` | `search/solutions/s65_p24_cgpt.txt` |
| 14 | `methods/erk31_110_a.txt` | (deleted 2026-12-12; 110 stages, more than the 107 of the record at order 31; construction described in `realization/moderate/explicit7/NOTES.md`) |
| 15 | `methods/erk31_109_a.txt` | (deleted 2026-12-12; 109 stages, more than the 107 of the record at order 31; construction described in `realization/moderate/explicit7/NOTES.md`) |
| 109 | `data/s19_p12_smallcoef.txt` | `search/solutions/s19_p12_realization_smallcoef.txt` |
| 110 | `data/s25_p14_minerr.txt` | `search/solutions/s25_p14_realization_minerr.txt` |
| 111 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 112 | `data/s19_p12_smallcoef.txt` | `search/solutions/s19_p12_realization_smallcoef.txt` |
| 120 | `methods/erk24_65_a.txt` | `search/solutions/s65_p24_cgpt.txt` |
| 120 | `erk31_109_a.txt` | (deleted 2026-12-12; 109 stages, more than the 107 of the record at order 31; construction described in `realization/moderate/explicit7/NOTES.md`) |
| 120 | `erk31_110_a.txt` | (deleted 2026-12-12; 110 stages, more than the 107 of the record at order 31; construction described in `realization/moderate/explicit7/NOTES.md`) |

**`realization/moderate/explicit8/NOTES.md`**

| line | cited | proposed replacement |
|---|---|---|
| 13 | `erk25_71_a.txt` | `search/solutions/s71_p25_cgpt.txt` |
| 14 | `erk26_76_a.txt` | `search/solutions/s76_p26_cgpt.txt` |
| 15 | `erk27_83_a.txt` | `search/solutions/s83_p27_cgpt.txt` |
| 16 | `erk28_89_a.txt` | (deleted 2026-12-12; 89 stages, more than the 88 of the record at order 28; construction described in `realization/moderate/explicit8/NOTES.md`) |
| 150 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 151 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 159 | `methods/erk25_71_a.txt` | `search/solutions/s71_p25_cgpt.txt` |
| 159 | `erk26_76_a.txt` | `search/solutions/s76_p26_cgpt.txt` |
| 159 | `erk27_83_a.txt` | `search/solutions/s83_p27_cgpt.txt` |
| 159 | `erk28_89_a.txt` | (deleted 2026-12-12; 89 stages, more than the 88 of the record at order 28; construction described in `realization/moderate/explicit8/NOTES.md`) |

**`realization/moderate/explicit9/NOTES.md`**

| line | cited | proposed replacement |
|---|---|---|
| 13 | `erk23_60_a.txt` | `search/solutions/s60_p23_cgpt.txt` |
| 15 | `s19_p12_smallcoef.txt` | `search/solutions/s19_p12_realization_smallcoef.txt` |
| 83 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 95 | `methods/erk23_60_a.txt` | `search/solutions/s60_p23_cgpt.txt` |

**`realization/nonlinear/build/NOTES.md`**

| line | cited | proposed replacement |
|---|---|---|
| 165 | `methods/order12.txt` | (deleted 2026-12-12; 22 stages, more than the 19 of the record at order 12; regenerate with `NLBITS=2203 python3 rational.py 12 5600 methods/order12.txt 8 --test` (in realization/nonlinear/build/methods)) |
| 191 | `methods/order12.txt` | (deleted 2026-12-12; 22 stages, more than the 19 of the record at order 12; regenerate with `NLBITS=2203 python3 rational.py 12 5600 methods/order12.txt 8 --test` (in realization/nonlinear/build/methods)) |
| 192 | `methods/order12.txt` | (deleted 2026-12-12; 22 stages, more than the 19 of the record at order 12; regenerate with `NLBITS=2203 python3 rational.py 12 5600 methods/order12.txt 8 --test` (in realization/nonlinear/build/methods)) |
| 193 | `methods/order12.txt` | (deleted 2026-12-12; 22 stages, more than the 19 of the record at order 12; regenerate with `NLBITS=2203 python3 rational.py 12 5600 methods/order12.txt 8 --test` (in realization/nonlinear/build/methods)) |
| 196 | `methods/order10.txt` | (deleted 2026-12-12; 17 stages, more than the 15 of the record at order 10; regenerate with `NLBITS=4423 python3 rational.py 10 0 methods/order10.txt 7 --test` (in realization/nonlinear/build/methods)) |
| 196 | `order11.txt` | (deleted 2026-12-12; 20 stages, more than the 17 of the record at order 11; regenerate with `NLBITS=4423 python3 rational.py 11 0 methods/order11.txt 7 --test` (in realization/nonlinear/build/methods)) |
| 196 | `order13.txt` | (deleted 2026-12-12; 26 stages, more than the 22 of the record at order 13; regenerate with `NLBITS=9689 python3 rational.py 13 0 methods/order13.txt 29` (in realization/nonlinear/build/methods)) |
| 196 | `order14.txt` | (deleted 2026-12-12; 29 stages, more than the 25 of the record at order 14; regenerate with `NLBITS=9689 python3 rational.py 14 0 methods/order14.txt 29` (in realization/nonlinear/build/methods)) |

**`realization/one_more/order12_nonlinear/NOTES.md`**

| line | cited | proposed replacement |
|---|---|---|
| 5 | `methods/s19_p12_first.txt` | `search/solutions/s19_p12_realization_first.txt` |
| 64 | `methods/s19_p12_small.txt` | `search/solutions/s19_p12_realization_small.txt` |
| 89 | `methods/s19_p12_first.txt` | `search/solutions/s19_p12_realization_first.txt` |
| 97 | `methods/s19_p12_first.txt` | `search/solutions/s19_p12_realization_first.txt` |

**`realization/one_more/order12_opt/NOTES.md`**

| line | cited | proposed replacement |
|---|---|---|
| 14 | `methods/s19_p12_balanced.txt` | `search/solutions/s19_p12_realization_balanced.txt` |
| 15 | `methods/s19_p12_minerr.txt` | `search/solutions/s19_p12_realization_minerr.txt` |
| 16 | `methods/s19_p12_smallcoef.txt` | `search/solutions/s19_p12_realization_smallcoef.txt` |
| 17 | `s19_p12_small.txt` | `search/solutions/s19_p12_realization_small.txt` |
| 40 | `s19_p12_small.txt` | `search/solutions/s19_p12_realization_small.txt` |

**`realization/one_more/order13_14_opt/NOTES.md`**

| line | cited | proposed replacement |
|---|---|---|
| 29 | `s25_p14_minerr.txt` | `search/solutions/s25_p14_realization_minerr.txt` |
| 30 | `s25_p14_medium.txt` | `search/solutions/s25_p14_realization_medium.txt` |
| 31 | `s25_p14_smallcoef.txt` | `search/solutions/s25_p14_realization_smallcoef.txt` |

**`realization/one_more/order13_nonlinear/NOTES.md`**

| line | cited | proposed replacement |
|---|---|---|
| 5 | `methods/s22_p13_first.txt` | `search/solutions/s22_p13_realization_first.txt` |
| 86 | `methods/s22_p13_first.txt` | `search/solutions/s22_p13_realization_first.txt` |
| 93 | `methods/s22_p13_first.txt` | `search/solutions/s22_p13_realization_first.txt` |
| 95 | `../order12_nonlinear/methods/s19_p12_small.txt` | `search/solutions/s19_p12_realization_small.txt` |
| 95 | `methods/s22_p13_first.txt` | `search/solutions/s22_p13_realization_first.txt` |

**`realization/one_more/order14_nonlinear2/NOTES.md`**

| line | cited | proposed replacement |
|---|---|---|
| 6 | `methods/s25_p14_small.txt` | `search/solutions/s25_p14_realization_small.txt` |
| 109 | `s25_p14_small.txt` | `search/solutions/s25_p14_realization_small.txt` |
| 120 | `methods/s25_p14_small.txt` | `search/solutions/s25_p14_realization_small.txt` |

**`realization/one_more/order15/NOTES.md`**

| line | cited | proposed replacement |
|---|---|---|
| 5 | `methods/s28_p15_first.txt` | `search/solutions/s28_p15_realization_first.txt` |
| 9 | `methods/s28_p15_first.txt` | `search/solutions/s28_p15_realization_first.txt` |
| 11 | `methods/s29_p15_first.txt` | (deleted 2026-12-12; 29 stages, more than the 28 of the record at order 15; construction described in `realization/one_more/order15/NOTES.md`) |
| 119 | `methods/s28_p15_first.txt` | `search/solutions/s28_p15_realization_first.txt` |
| 219 | `methods/s29_p15_first.txt` | (deleted 2026-12-12; 29 stages, more than the 28 of the record at order 15; construction described in `realization/one_more/order15/NOTES.md`) |
| 223 | `methods/s28_p15_first.txt` | `search/solutions/s28_p15_realization_first.txt` |
| 224 | `methods/s29_p15_first.txt` | (deleted 2026-12-12; 29 stages, more than the 28 of the record at order 15; construction described in `realization/one_more/order15/NOTES.md`) |

**`realization/one_more/order15_27c/NOTES.md`**

| line | cited | proposed replacement |
|---|---|---|
| 33 | `../order14_nonlinear2/methods/s25_p14_small.txt` | `search/solutions/s25_p14_realization_small.txt` |

**`realization/one_more/order16/NOTES.md`**

| line | cited | proposed replacement |
|---|---|---|
| 7 | `methods/s32_p16_first.txt` | (deleted 2026-12-12; 32 stages, more than the 31 of the record at order 16; construction described in `realization/one_more/order16/NOTES.md`) |
| 157 | `methods/s32_p16_first.txt` | (deleted 2026-12-12; 32 stages, more than the 31 of the record at order 16; construction described in `realization/one_more/order16/NOTES.md`) |

**`realization/one_more/order16_31/NOTES.md`**

| line | cited | proposed replacement |
|---|---|---|
| 6 | `methods/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 102 | `methods/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 111 | `methods/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 112 | `methods/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |

**`realization/one_more/order17b/NOTES.md`**

| line | cited | proposed replacement |
|---|---|---|
| 11 | `s36_p17_b.txt` | (deleted 2026-12-12; 36 stages, more than the 35 of the record at order 17; construction described in `realization/one_more/order17b/NOTES.md`) |
| 12 | `s36_p17_a.txt` | (deleted 2026-12-12; 36 stages, more than the 35 of the record at order 17; construction described in `realization/one_more/order17b/NOTES.md`) |
| 13 | `s36_p17_first.txt` | (deleted 2026-12-12; 36 stages, more than the 35 of the record at order 17; construction described in `realization/one_more/order17b/NOTES.md`) |
| 113 | `methods/s36_p17_b.txt` | (deleted 2026-12-12; 36 stages, more than the 35 of the record at order 17; construction described in `realization/one_more/order17b/NOTES.md`) |
| 114 | `methods/s36_p17_b.txt` | (deleted 2026-12-12; 36 stages, more than the 35 of the record at order 17; construction described in `realization/one_more/order17b/NOTES.md`) |

**`realization/one_more/order17c/NOTES.md`**

| line | cited | proposed replacement |
|---|---|---|
| 10 | `s35_p17_first.txt` | `search/solutions/s35_p17_realization_first.txt` |
| 11 | `s35_p17_a.txt` | `search/solutions/s35_p17_realization_a.txt` |
| 12 | `s35_p17_c.txt` | `search/solutions/s35_p17_realization_c.txt` |
| 13 | `s35_p17_b.txt` | `search/solutions/s35_p17_realization_b.txt` |
| 108 | `methods/s35_p17_first.txt` | `search/solutions/s35_p17_realization_first.txt` |
| 109 | `methods/s35_p17_first.txt` | `search/solutions/s35_p17_realization_first.txt` |
| 110 | `methods/s35_p17_first.txt` | `search/solutions/s35_p17_realization_first.txt` |
| 119 | `methods/s35_p17_first.txt` | `search/solutions/s35_p17_realization_first.txt` |
| 119 | `s35_p17_a.txt` | `search/solutions/s35_p17_realization_a.txt` |
| 119 | `s35_p17_b.txt` | `search/solutions/s35_p17_realization_b.txt` |
| 119 | `s35_p17_c.txt` | `search/solutions/s35_p17_realization_c.txt` |

**`realization/parallel/high_order/NOTES.md`**

| line | cited | proposed replacement |
|---|---|---|
| 115 | `realization/one_more/order15/methods/s28_p15_first.txt` | `search/solutions/s28_p15_realization_first.txt` |
| 116 | `realization/one_more/order16_31/methods/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 117 | `realization/one_more/order17c/methods/s35_p17_first.txt` | `search/solutions/s35_p17_realization_first.txt` |
| 118 | `realization/moderate/explicit18two/methods/s39_p18_first.txt` | `search/solutions/s39_p18_realization_first.txt` |
| 119 | `realization/moderate/explicit19two/methods/s43_p19_first.txt` | `search/solutions/s43_p19_realization_first.txt` |
| 120 | `realization/moderate/explicit20b/methods/s20_47_a.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 121 | `realization/moderate/explicit20to22/methods/s21_52_a.txt` | `search/solutions/s52_p21_realization_a.txt` |
| 122 | `realization/moderate/explicit20to22/methods/s22_56_a.txt` | `search/solutions/s56_p22_realization_a.txt` |
| 123 | `realization/moderate/explicit9/methods/erk23_60_a.txt` | `search/solutions/s60_p23_cgpt.txt` |
| 124 | `realization/moderate/explicit7/methods/erk24_65_a.txt` | `search/solutions/s65_p24_cgpt.txt` |
| 125 | `realization/moderate/explicit8/methods/erk25_71_a.txt` | `search/solutions/s71_p25_cgpt.txt` |
| 126 | `realization/moderate/explicit8/methods/erk26_76_a.txt` | `search/solutions/s76_p26_cgpt.txt` |
| 127 | `realization/moderate/explicit8/methods/erk27_83_a.txt` | `search/solutions/s83_p27_cgpt.txt` |
| 128 | `realization/moderate/explicit13/methods/erk28_88_a.txt` | `search/solutions/s88_p28_exactb28w_1.txt` |
| 129 | `realization/moderate/explicit12/methods/erk29_94_a.txt` | `search/solutions/s94_p29_certify29_c29s.txt` |
| 130 | `realization/moderate/explicit12/methods/erk30_100_a.txt` | `search/solutions/s100_p30_certify30.txt` |
| 131 | `realization/moderate/explicit13/methods/erk31_107_a.txt` | `search/solutions/s107_p31_exactj31P_94.txt` |
| 132 | `realization/diag32/methods/erk32_115_Z32s_120d.txt` | `search/solutions/s115_p32_exactZ32s_120.txt` |
| 133 | `realization/explicit33/methods/erk33_122_A33t_1d.txt` | `search/solutions/s122_p33_exactA33t_1.txt` |

**`realization/parallel/high_order/table_records.md`**

| line | cited | proposed replacement |
|---|---|---|
| 9 | `realization/one_more/order15/methods/s28_p15_first.txt` | `search/solutions/s28_p15_realization_first.txt` |
| 10 | `realization/one_more/order16_31/methods/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 11 | `realization/one_more/order17c/methods/s35_p17_first.txt` | `search/solutions/s35_p17_realization_first.txt` |
| 12 | `realization/moderate/explicit18two/methods/s39_p18_first.txt` | `search/solutions/s39_p18_realization_first.txt` |
| 13 | `realization/moderate/explicit19two/methods/s43_p19_first.txt` | `search/solutions/s43_p19_realization_first.txt` |
| 14 | `realization/moderate/explicit20b/methods/s20_47_a.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 15 | `realization/moderate/explicit20to22/methods/s21_52_a.txt` | `search/solutions/s52_p21_realization_a.txt` |
| 16 | `realization/moderate/explicit20to22/methods/s22_56_a.txt` | `search/solutions/s56_p22_realization_a.txt` |
| 17 | `realization/moderate/explicit9/methods/erk23_60_a.txt` | `search/solutions/s60_p23_cgpt.txt` |
| 18 | `realization/moderate/explicit7/methods/erk24_65_a.txt` | `search/solutions/s65_p24_cgpt.txt` |
| 19 | `realization/moderate/explicit8/methods/erk25_71_a.txt` | `search/solutions/s71_p25_cgpt.txt` |
| 20 | `realization/moderate/explicit8/methods/erk26_76_a.txt` | `search/solutions/s76_p26_cgpt.txt` |
| 21 | `realization/moderate/explicit8/methods/erk27_83_a.txt` | `search/solutions/s83_p27_cgpt.txt` |
| 22 | `realization/moderate/explicit13/methods/erk28_88_a.txt` | `search/solutions/s88_p28_exactb28w_1.txt` |
| 23 | `realization/moderate/explicit12/methods/erk29_94_a.txt` | `search/solutions/s94_p29_certify29_c29s.txt` |
| 24 | `realization/moderate/explicit12/methods/erk30_100_a.txt` | `search/solutions/s100_p30_certify30.txt` |
| 25 | `realization/moderate/explicit13/methods/erk31_107_a.txt` | `search/solutions/s107_p31_exactj31P_94.txt` |
| 26 | `realization/diag32/methods/erk32_115_Z32s_120d.txt` | `search/solutions/s115_p32_exactZ32s_120.txt` |
| 27 | `realization/explicit33/methods/erk33_122_A33t_1d.txt` | `search/solutions/s122_p33_exactA33t_1.txt` |

**`realization/recipe_enum/NOTES.md`**

| line | cited | proposed replacement |
|---|---|---|
| 191 | `explicit4/data/s32_p16_first.txt` | (deleted 2026-12-12; 32 stages, more than the 31 of the record at order 16; construction described in `realization/moderate/explicit4/NOTES.md`) |
| 197 | `one_more/order17c/methods/s35_p17_first.txt` | `search/solutions/s35_p17_realization_first.txt` |
| 244 | `data/s35_p17_first.txt` | `search/solutions/s35_p17_realization_first.txt` |
| 245 | `data/s35_p17_first.txt` | `search/solutions/s35_p17_realization_first.txt` |
| 247 | `data/s35_p17_first.txt` | `search/solutions/s35_p17_realization_first.txt` |
| 249 | `data/s32_p16_first.txt` | realization/moderate/explicit4/data/s32_p16_first.txt -> (deleted 2026-12-12; 32 stages, more than the 31 of the record at order 16; construction described in `realization/moderate/explicit4/NOTES.md`); realization/moderate/explicit6/data/s32_p16_first.txt -> (deleted 2026-12-12; 32 stages, more than the 31 of the record at order 16; construction described in `realization/moderate/explicit6/NOTES.md`); realization/moderate/explicit7/data/s32_p16_first.txt -> (deleted 2026-12-12; 32 stages, more than the 31 of the record at order 16; construction described in `realization/moderate/explicit7/NOTES.md`) (ambiguous) |
| 402 | `s39_p18_first.txt` | `search/solutions/s39_p18_realization_first.txt` |
| 425 | `data/s39_p18_first.txt` | `search/solutions/s39_p18_realization_first.txt` |
| 450 | `s13_p9_quadstruct_m13fix34_seed101_32.txt` | `search/solutions/s13_p9_quadstruct_m13fix34_seed101_32.txt` |
| 455 | `one_more/order17c/methods/s35_p17_first.txt` | `search/solutions/s35_p17_realization_first.txt` |

**`realization/zhang_review/ERK.md`**

| line | cited | proposed replacement |
|---|---|---|
| 50 | `s19_p12_small.txt` | `search/solutions/s19_p12_realization_small.txt` |
| 94 | `s19_p12_small.txt` | `search/solutions/s19_p12_realization_small.txt` |
| 103 | `s19_p12_small.txt` | `search/solutions/s19_p12_realization_small.txt` |
| 128 | `realization/one_more/order13_nonlinear/methods/s22_p13_first.txt` | `search/solutions/s22_p13_realization_first.txt` |
| 130 | `realization/one_more/order14_nonlinear2/methods/s25_p14_small.txt` | `search/solutions/s25_p14_realization_small.txt` |
| 132 | `realization/one_more/order16_31/methods/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 199 | `realization/one_more/order12_nonlinear/methods/s19_p12_small.txt` | `search/solutions/s19_p12_realization_small.txt` |
| 200 | `realization/one_more/order12_nonlinear/methods/s19_p12_small.txt` | `search/solutions/s19_p12_realization_small.txt` |
| 201 | `realization/one_more/order12_nonlinear/methods/s19_p12_small.txt` | `search/solutions/s19_p12_realization_small.txt` |
| 202 | `realization/one_more/order12_nonlinear/methods/s19_p12_small.txt` | `search/solutions/s19_p12_realization_small.txt` |
| 203 | `realization/one_more/order12_nonlinear/methods/s19_p12_small.txt` | `search/solutions/s19_p12_realization_small.txt` |
| 204 | `realization/one_more/order12_nonlinear/methods/s19_p12_small.txt` | `search/solutions/s19_p12_realization_small.txt` |
| 205 | `realization/one_more/order16_31/methods/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 206 | `realization/one_more/order16_31/methods/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 207 | `../../one_more/order12_nonlinear/methods/s19_p12_small.txt` | `search/solutions/s19_p12_realization_small.txt` |

**`search/RESULTS.md`**

| line | cited | proposed replacement |
|---|---|---|
| 111 | `s13_p9_reduced_seed2_57.txt` | `search/solutions/s13_p9_reduced_seed2_57_mp150.txt` |
| 125 | `solutions/s13_p9_reduced_seed2_57.txt` | `search/solutions/s13_p9_reduced_seed2_57_mp150.txt` |

**`search/hi/README.md`**

| line | cited | proposed replacement |
|---|---|---|
| 21 | `s20_p11_nsgeo_rad20_k321.txt` | (deleted 2026-12-12; 20 stages, more than the 17 of the record at order 11; source: `search/designs_hi.py`) |
| 22 | `s20_p11_nsgeo_rad20s1_k121.txt` | (deleted 2026-12-12; 20 stages, more than the 17 of the record at order 11; source: `search/designs_hi.py`) |
| 23 | `s20_p11_nsgeo_rad20_k10.txt` | (deleted 2026-12-12; 20 stages, more than the 17 of the record at order 11; source: `search/designs_hi.py`) |

**`search/hi/STATE.md`**

| line | cited | proposed replacement |
|---|---|---|
| 101 | `search/solutions/s21_p11_nsgeo_rad21_k23.txt` | (deleted 2026-12-12; 21 stages, more than the 17 of the record at order 11; source: `search/designs_hi.py`) |
| 101 | `s21_p11_nsgeo_rad21_k81.txt` | (deleted 2026-12-12; 21 stages, more than the 17 of the record at order 11; source: `search/designs_hi.py`) |
| 101 | `s23_p11_nsgeo_lob23_k8.txt` | (deleted 2026-12-12; 23 stages, more than the 17 of the record at order 11; source: `search/designs_hi.py`) |
| 109 | `solutions/s20_p11_nsgeo_rad20_k10.txt` | (deleted 2026-12-12; 20 stages, more than the 17 of the record at order 11; source: `search/designs_hi.py`) |

**`search/quadstruct_ns/README.md`**

| line | cited | proposed replacement |
|---|---|---|
| 70 | `s13_p9_quadstruct_minpack_seed1001_1101.txt` | `search/solutions/s13_p9_quadstruct_minpack_seed1001_1101.txt` |

**`stage_bounds.md`**

| line | cited | proposed replacement |
|---|---|---|
| 18 | `search/solutions/s18_p11_exact_lob18_k156A.txt` | (deleted 2026-12-12; 18 stages, more than the 17 of the record at order 11; source: `analysis/certify18/verify18.py`) |

**`analysis/certify18/manager_check/verify_mgr.py`**

| line | cited | proposed replacement |
|---|---|---|
| 1 | `analysis/certify18/s18_p11_exact_lob18_k156A.txt` | (deleted 2026-12-12; 18 stages, more than the 17 of the record at order 11) |

**`analysis/construct19/open_deg.py`**

| line | cited | proposed replacement |
|---|---|---|
| 9 | `../certify19/points/lob19_k7050_struct110.txt` | (deleted 2026-12-12; 19 stages, more than the 17 of the record at order 11) |

**`analysis/construct19/open_sym.py`**

| line | cited | proposed replacement |
|---|---|---|
| 44 | `../certify19/points/lob19_k7050_struct110.txt` | (deleted 2026-12-12; 19 stages, more than the 17 of the record at order 11) |

**`cgpt/certify-17-20-23/export20.py`**

| line | cited | proposed replacement |
|---|---|---|
| 20 | `s47-p20.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 23 | `realization/moderate/explicit20b/methods/s20_47_a.txt` | `search/solutions/s47_p20_cgpt.txt` |

**`cgpt/certify-17-20-23/export23.py`**

| line | cited | proposed replacement |
|---|---|---|
| 20 | `s60-p23.txt` | `search/solutions/s60_p23_cgpt.txt` |
| 23 | `realization/moderate/explicit9/methods/erk23_60_a.txt` | `search/solutions/s60_p23_cgpt.txt` |

**`cgpt/certify-24/build.py`**

| line | cited | proposed replacement |
|---|---|---|
| 52 | `realization/moderate/explicit7/methods/erk24_65_a.txt` | `search/solutions/s65_p24_cgpt.txt` |
| 52 | `realization/moderate/explicit8/methods/erk25_71_a.txt` | `search/solutions/s71_p25_cgpt.txt` |

**`cgpt/certify-26-27/build.py`**

| line | cited | proposed replacement |
|---|---|---|
| 54 | `erk26_76_a.txt` | `search/solutions/s76_p26_cgpt.txt` |
| 54 | `erk27_83_a.txt` | `search/solutions/s83_p27_cgpt.txt` |

**`cgpt/certify-26-27/seed27.py`**

| line | cited | proposed replacement |
|---|---|---|
| 11 | `realization/moderate/explicit7/data/s25_p14_minerr.txt` | `search/solutions/s25_p14_realization_minerr.txt` |

**`cgpt/certify-28-30/predict.py`**

| line | cited | proposed replacement |
|---|---|---|
| 24 | `realization/one_more/order16_31/methods/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |

**`cgpt/certify-order15-join.py`**

| line | cited | proposed replacement |
|---|---|---|
| 86 | `cgpt/s29-p15-rational-opening.txt` | (deleted 2026-12-12; 29 stages, more than the 28 of the record at order 15) |

**`cgpt/construct-order15-29.py`**

| line | cited | proposed replacement |
|---|---|---|
| 12 | `realization/one_more/order15/methods/s29_p15_first.txt` | (deleted 2026-12-12; 29 stages, more than the 28 of the record at order 15; construction described in `realization/one_more/order15/NOTES.md`) |
| 29 | `cgpt/s29-p15-rational-opening.txt` | (deleted 2026-12-12; 29 stages, more than the 28 of the record at order 15) |

**`cgpt/exact-stage-gaps/order18.py`**

| line | cited | proposed replacement |
|---|---|---|
| 100 | `s40-p18.txt` | (deleted 2026-12-12; 40 stages, more than the 39 of the record at order 18; construction described in `cgpt/exact-stage-gaps/README.md`) |

**`cgpt/exact-stage-gaps/order19.py`**

| line | cited | proposed replacement |
|---|---|---|
| 72 | `s44-p19.txt` | (deleted 2026-12-12; 44 stages, more than the 43 of the record at order 19; construction described in `cgpt/exact-stage-gaps/README.md`) |

**`cgpt/exact-stage-gaps/order20.py`**

| line | cited | proposed replacement |
|---|---|---|
| 26 | `s49-p20.txt` | (deleted 2026-12-12; 49 stages, more than the 47 of the record at order 20; construction described in `cgpt/exact-stage-gaps/README.md`) |

**`cgpt/exact33-34/seed20.py`**

| line | cited | proposed replacement |
|---|---|---|
| 8 | `cgpt/certify-17-20-23/s47-p20.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 8 | `methods/s20_47_a.txt` | `search/solutions/s47_p20_cgpt.txt` |

**`cgpt/order16-end/check.py`**

| line | cited | proposed replacement |
|---|---|---|
| 47 | `realization/one_more/order14_nonlinear2/methods/s25_p14_first.txt` | `search/solutions/s25_p14_realization_first.txt` |
| 48 | `realization/checks/order15_28/cert_s28_p15.txt` | `search/solutions/s28_p15_realization_first.txt` |
| 49 | `realization/one_more/order16_31/methods/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 50 | `cgpt/certify-17-20-23/s47-p20.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 51 | `cgpt/priority-work/s52-p21.txt` | `search/solutions/s52_p21_cgpt.txt` |
| 52 | `cgpt/priority-work/s56-p22.txt` | `search/solutions/s56_p22_cgpt.txt` |
| 53 | `cgpt/certify-17-20-23/s60-p23.txt` | `search/solutions/s60_p23_cgpt.txt` |

**`cgpt/order16-proof-check/check.py`**

| line | cited | proposed replacement |
|---|---|---|
| 47 | `realization/one_more/order14_nonlinear2/methods/s25_p14_first.txt` | `search/solutions/s25_p14_realization_first.txt` |
| 48 | `realization/checks/order15_28/cert_s28_p15.txt` | `search/solutions/s28_p15_realization_first.txt` |
| 49 | `realization/one_more/order16_31/methods/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 50 | `cgpt/certify-17-20-23/s47-p20.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 51 | `cgpt/priority-work/s52-p21.txt` | `search/solutions/s52_p21_cgpt.txt` |
| 52 | `cgpt/priority-work/s56-p22.txt` | `search/solutions/s56_p22_cgpt.txt` |
| 53 | `cgpt/certify-17-20-23/s60-p23.txt` | `search/solutions/s60_p23_cgpt.txt` |
| 97 | `s19_p12_smallcoef.txt` | `search/solutions/s19_p12_realization_smallcoef.txt` |
| 97 | `s19_p12_minerr.txt` | `search/solutions/s19_p12_realization_minerr.txt` |

**`cgpt/order18-34/check.py`**

| line | cited | proposed replacement |
|---|---|---|
| 15 | `realization/one_more/order12_opt/methods/s19_p12_smallcoef.txt` | `search/solutions/s19_p12_realization_smallcoef.txt` |
| 16 | `realization/one_more/order13_nonlinear/methods/s22_p13_first.txt` | `search/solutions/s22_p13_realization_first.txt` |
| 17 | `realization/one_more/order14_nonlinear2/methods/s25_p14_first.txt` | `search/solutions/s25_p14_realization_first.txt` |
| 18 | `realization/checks/order15_28/cert_s28_p15.txt` | `search/solutions/s28_p15_realization_first.txt` |
| 19 | `realization/one_more/order16_31/methods/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 20 | `realization/one_more/order17c/methods/s35_p17_first.txt` | `search/solutions/s35_p17_realization_first.txt` |
| 21 | `realization/moderate/explicit18two/methods/s39_p18_first.txt` | `search/solutions/s39_p18_realization_first.txt` |
| 22 | `realization/moderate/explicit19two/methods/s43_p19_first.txt` | `search/solutions/s43_p19_realization_first.txt` |
| 23 | `cgpt/certify-17-20-23/s47-p20.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 24 | `cgpt/priority-work/s52-p21.txt` | `search/solutions/s52_p21_cgpt.txt` |
| 25 | `cgpt/priority-work/s56-p22.txt` | `search/solutions/s56_p22_cgpt.txt` |
| 26 | `cgpt/certify-17-20-23/s60-p23.txt` | `search/solutions/s60_p23_cgpt.txt` |
| 27 | `realization/moderate/explicit7/methods/erk24_65_a.txt` | `search/solutions/s65_p24_cgpt.txt` |
| 28 | `realization/moderate/explicit8/methods/erk25_71_a.txt` | `search/solutions/s71_p25_cgpt.txt` |
| 29 | `realization/moderate/explicit8/methods/erk26_76_a.txt` | `search/solutions/s76_p26_cgpt.txt` |
| 30 | `realization/moderate/explicit8/methods/erk27_83_a.txt` | `search/solutions/s83_p27_cgpt.txt` |
| 31 | `realization/moderate/explicit8/methods/erk28_89_a.txt` | (deleted 2026-12-12; 89 stages, more than the 88 of the record at order 28; construction described in `realization/moderate/explicit8/NOTES.md`) |
| 32 | `realization/moderate/explicit12/methods/erk29_94_a.txt` | `search/solutions/s94_p29_certify29_c29s.txt` |
| 33 | `realization/moderate/explicit12/methods/erk30_101_a.txt` | (deleted 2026-12-12; 101 stages, more than the 100 of the record at order 30; construction described in `realization/moderate/explicit12/NOTES.md`) |
| 34 | `realization/moderate/explicit7/methods/erk31_109_a.txt` | (deleted 2026-12-12; 109 stages, more than the 107 of the record at order 31; construction described in `realization/moderate/explicit7/NOTES.md`) |

**`cgpt/order21/construct.py`**

| line | cited | proposed replacement |
|---|---|---|
| 15 | `s58-p21.txt` | (deleted 2026-12-12; 58 stages, more than the 52 of the record at order 21; construction described in `cgpt/order21/README.md`) |
| 78 | `s58-p21.txt` | (deleted 2026-12-12; 58 stages, more than the 52 of the record at order 21; construction described in `cgpt/order21/README.md`) |

**`cgpt/order21_56/construct.py`**

| line | cited | proposed replacement |
|---|---|---|
| 15 | `s56-p21.txt` | (deleted 2026-12-12; 56 stages, more than the 52 of the record at order 21; construction described in `cgpt/order21_56/README.md`) |
| 109 | `s56-p21.txt` | (deleted 2026-12-12; 56 stages, more than the 52 of the record at order 21; construction described in `cgpt/order21_56/README.md`) |

**`cgpt/order22/construct.py`**

| line | cited | proposed replacement |
|---|---|---|
| 15 | `s62-p22.txt` | (deleted 2026-12-12; 62 stages, more than the 56 of the record at order 22; construction described in `cgpt/order22/README.md`) |
| 93 | `s62-p22.txt` | (deleted 2026-12-12; 62 stages, more than the 56 of the record at order 22; construction described in `cgpt/order22/README.md`) |

**`cgpt/order22_60/construct.py`**

| line | cited | proposed replacement |
|---|---|---|
| 15 | `s60-p22.txt` | (deleted 2026-12-12; 60 stages, more than the 56 of the record at order 22; construction described in `cgpt/order22_60/README.md`) |
| 116 | `s60-p22.txt` | (deleted 2026-12-12; 60 stages, more than the 56 of the record at order 22; construction described in `cgpt/order22_60/README.md`) |

**`cgpt/order23/construct.py`**

| line | cited | proposed replacement |
|---|---|---|
| 15 | `s68-p23.txt` | (deleted 2026-12-12; 68 stages, more than the 60 of the record at order 23; construction described in `cgpt/order23/README.md`) |
| 144 | `s68-p23.txt` | (deleted 2026-12-12; 68 stages, more than the 60 of the record at order 23; construction described in `cgpt/order23/README.md`) |

**`cgpt/order24/check_tableau.py`**

| line | cited | proposed replacement |
|---|---|---|
| 50 | `s74-p24.txt` | (deleted 2026-12-12; 74 stages, more than the 65 of the record at order 24; construction described in `cgpt/order24/README.md`) |

**`cgpt/order27/construct.py`**

| line | cited | proposed replacement |
|---|---|---|
| 58 | `order14_nonlinear/cert_s25_p14_small.txt` | `search/solutions/s25_p14_realization_small.txt` |
| 58 | `order15_28/cert_s28_p15.txt` | `search/solutions/s28_p15_realization_first.txt` |
| 58 | `one_more_order12_nonlinear/cert_s19_p12_small.txt` | `search/solutions/s19_p12_realization_small.txt` |

**`cgpt/order31/construct.py`**

| line | cited | proposed replacement |
|---|---|---|
| 24 | `data/s32_p16_first.txt` | realization/moderate/explicit4/data/s32_p16_first.txt -> (deleted 2026-12-12; 32 stages, more than the 31 of the record at order 16; construction described in `realization/moderate/explicit4/NOTES.md`); realization/moderate/explicit6/data/s32_p16_first.txt -> (deleted 2026-12-12; 32 stages, more than the 31 of the record at order 16; construction described in `realization/moderate/explicit6/NOTES.md`); realization/moderate/explicit7/data/s32_p16_first.txt -> (deleted 2026-12-12; 32 stages, more than the 31 of the record at order 16; construction described in `realization/moderate/explicit7/NOTES.md`) (ambiguous) |
| 69 | `data/s25_p14_smallcoef.txt` | `search/solutions/s25_p14_realization_smallcoef.txt` |

**`cgpt/order33/run.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 19 | `seed/cert_s25_p14_small.txt` | `search/solutions/s25_p14_realization_small.txt` |

**`cgpt/order34/run.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 14 | `seed/cert_s25_p14_small.txt` | `search/solutions/s25_p14_realization_small.txt` |
| 17 | `search/solutions/s143_p34_dense18_1.txt` | (deleted 2026-12-12; 143 stages, more than the 131 of the record at order 34; source: `cgpt/order34/build.py`) |

**`cgpt/order35/run.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 14 | `seed/cert_s25_p14_small.txt` | `search/solutions/s25_p14_realization_small.txt` |
| 17 | `search/solutions/s158_p35_dense19_1.txt` | (deleted 2026-12-12; 158 stages, more than the 140 of the record at order 35; source: `cgpt/order35/method35.py`) |

**`cgpt/order36/run.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 14 | `seed/cert_s25_p14_small.txt` | `search/solutions/s25_p14_realization_small.txt` |
| 17 | `search/solutions/s174_p36_dense20_1.txt` | (deleted 2026-12-12; 174 stages, more than the 148 of the record at order 36; source: `cgpt/order36/method36.py`) |

**`cgpt/order37/run.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 14 | `seed/cert_s25_p14_small.txt` | `search/solutions/s25_p14_realization_small.txt` |
| 17 | `search/solutions/s191_p37_dense21_1.txt` | (deleted 2026-12-12; 191 stages, more than the 157 of the record at order 37; source: `cgpt/order37/method37.py`) |

**`cgpt/order38/run.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 14 | `seed/cert_s25_p14_small.txt` | `search/solutions/s25_p14_realization_small.txt` |
| 17 | `search/solutions/s209_p38_dense22_1.txt` | (deleted 2026-12-12; 209 stages, more than the 166 of the record at order 38; source: `cgpt/order38/method38.py`) |

**`cgpt/priority-work/export21.py`**

| line | cited | proposed replacement |
|---|---|---|
| 26 | `s52-p21.txt` | `search/solutions/s52_p21_cgpt.txt` |

**`cgpt/priority-work/export22.py`**

| line | cited | proposed replacement |
|---|---|---|
| 20 | `s56-p22.txt` | `search/solutions/s56_p22_cgpt.txt` |

**`cgpt/priority-work/join16.py`**

| line | cited | proposed replacement |
|---|---|---|
| 27 | `realization/one_more/order16_31/methods/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |

**`cgpt/priority-work/seed22.py`**

| line | cited | proposed replacement |
|---|---|---|
| 9 | `methods/s19_p12_smallcoef.txt` | `search/solutions/s19_p12_realization_smallcoef.txt` |

**`cgpt/priority-work/tableau16.py`**

| line | cited | proposed replacement |
|---|---|---|
| 35 | `realization/one_more/order16_31/methods/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |

**`cgpt/reduced33-38/run.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 13 | `realization/checks/order14_nonlinear/cert_s25_p14_small.txt` | `search/solutions/s25_p14_realization_small.txt` |

**`figures/structure/final/common.py`**

| line | cited | proposed replacement |
|---|---|---|
| 24 | `one_more/order12_opt/methods/s19_p12_smallcoef.txt` | `search/solutions/s19_p12_realization_smallcoef.txt` |
| 24 | `one_more/order13_nonlinear/methods/s22_p13_first.txt` | `search/solutions/s22_p13_realization_first.txt` |
| 25 | `one_more/order14_nonlinear2/methods/s25_p14_small.txt` | `search/solutions/s25_p14_realization_small.txt` |
| 25 | `checks/order15_28/cert_s28_p15.txt` | `search/solutions/s28_p15_realization_first.txt` |
| 26 | `one_more/order16_31/methods/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 26 | `one_more/order17c/methods/s35_p17_first.txt` | `search/solutions/s35_p17_realization_first.txt` |
| 27 | `moderate/explicit17to21/methods/s18_40_a.txt` | (deleted 2026-12-12; 40 stages, more than the 39 of the record at order 18; construction described in `realization/moderate/explicit17to21/NOTES.md`) |
| 27 | `moderate/explicit17to21/methods/s19_44_a.txt` | (deleted 2026-12-12; 44 stages, more than the 43 of the record at order 19; construction described in `realization/moderate/explicit17to21/NOTES.md`) |
| 28 | `moderate/explicit20b/methods/s20_47_a.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 28 | `moderate/explicit20to22/methods/s21_52_a.txt` | `search/solutions/s52_p21_realization_a.txt` |
| 29 | `moderate/explicit20to22/methods/s22_56_a.txt` | `search/solutions/s56_p22_realization_a.txt` |
| 29 | `moderate/explicit9/methods/erk23_60_a.txt` | `search/solutions/s60_p23_cgpt.txt` |
| 30 | `moderate/explicit7/methods/erk24_65_a.txt` | `search/solutions/s65_p24_cgpt.txt` |
| 30 | `moderate/explicit8/methods/erk25_71_a.txt` | `search/solutions/s71_p25_cgpt.txt` |
| 31 | `moderate/explicit8/methods/erk26_76_a.txt` | `search/solutions/s76_p26_cgpt.txt` |
| 31 | `moderate/explicit8/methods/erk27_83_a.txt` | `search/solutions/s83_p27_cgpt.txt` |
| 32 | `moderate/explicit8/methods/erk28_89_a.txt` | (deleted 2026-12-12; 89 stages, more than the 88 of the record at order 28; construction described in `realization/moderate/explicit8/NOTES.md`) |
| 32 | `moderate/explicit6/methods/erk29_96_a.txt` | (deleted 2026-12-12; 96 stages, more than the 94 of the record at order 29; construction described in `realization/moderate/explicit6/NOTES.md`) |
| 33 | `moderate/explicit6/methods/erk30_102_a.txt` | (deleted 2026-12-12; 102 stages, more than the 100 of the record at order 30; construction described in `realization/moderate/explicit6/NOTES.md`) |
| 33 | `moderate/explicit7/methods/erk31_109_a.txt` | (deleted 2026-12-12; 109 stages, more than the 107 of the record at order 31; construction described in `realization/moderate/explicit7/NOTES.md`) |

**`figures/structure/rkstruct.py`**

| line | cited | proposed replacement |
|---|---|---|
| 46 | `one_more/order12_opt/methods/s19_p12_smallcoef.txt` | `search/solutions/s19_p12_realization_smallcoef.txt` |
| 47 | `one_more/order13_nonlinear/methods/s22_p13_first.txt` | `search/solutions/s22_p13_realization_first.txt` |
| 48 | `one_more/order14_nonlinear2/methods/s25_p14_small.txt` | `search/solutions/s25_p14_realization_small.txt` |
| 49 | `checks/order15_28/cert_s28_p15.txt` | `search/solutions/s28_p15_realization_first.txt` |
| 50 | `one_more/order16_31/methods/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 51 | `one_more/order17c/methods/s35_p17_first.txt` | `search/solutions/s35_p17_realization_first.txt` |
| 52 | `moderate/explicit17to21/methods/s18_40_a.txt` | (deleted 2026-12-12; 40 stages, more than the 39 of the record at order 18; construction described in `realization/moderate/explicit17to21/NOTES.md`) |
| 53 | `moderate/explicit17to21/methods/s19_44_a.txt` | (deleted 2026-12-12; 44 stages, more than the 43 of the record at order 19; construction described in `realization/moderate/explicit17to21/NOTES.md`) |
| 54 | `moderate/explicit20b/methods/s20_47_a.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 55 | `moderate/explicit20to22/methods/s21_52_a.txt` | `search/solutions/s52_p21_realization_a.txt` |
| 56 | `moderate/explicit20to22/methods/s22_56_a.txt` | `search/solutions/s56_p22_realization_a.txt` |
| 57 | `moderate/explicit6/methods/erk23_61_a.txt` | (deleted 2026-12-12; 61 stages, more than the 60 of the record at order 23; construction described in `realization/moderate/explicit6/NOTES.md`) |
| 58 | `moderate/explicit7/methods/erk24_65_a.txt` | `search/solutions/s65_p24_cgpt.txt` |
| 59 | `moderate/explicit8/methods/erk25_71_a.txt` | `search/solutions/s71_p25_cgpt.txt` |
| 60 | `moderate/explicit8/methods/erk26_76_a.txt` | `search/solutions/s76_p26_cgpt.txt` |
| 61 | `moderate/explicit8/methods/erk27_83_a.txt` | `search/solutions/s83_p27_cgpt.txt` |
| 62 | `moderate/explicit8/methods/erk28_89_a.txt` | (deleted 2026-12-12; 89 stages, more than the 88 of the record at order 28; construction described in `realization/moderate/explicit8/NOTES.md`) |
| 63 | `moderate/explicit6/methods/erk29_96_a.txt` | (deleted 2026-12-12; 96 stages, more than the 94 of the record at order 29; construction described in `realization/moderate/explicit6/NOTES.md`) |
| 64 | `moderate/explicit6/methods/erk30_102_a.txt` | (deleted 2026-12-12; 102 stages, more than the 100 of the record at order 30; construction described in `realization/moderate/explicit6/NOTES.md`) |
| 65 | `moderate/explicit7/methods/erk31_109_a.txt` | (deleted 2026-12-12; 109 stages, more than the 107 of the record at order 31; construction described in `realization/moderate/explicit7/NOTES.md`) |

**`realization/cat10_theory/verify_lemmas.py`**

| line | cited | proposed replacement |
|---|---|---|
| 76 | `s18_p11_exact_lob18_k156A.txt` | analysis/certify18/s18_p11_exact_lob18_k156A.txt -> (deleted 2026-12-12; 18 stages, more than the 17 of the record at order 11); search/solutions/s18_p11_exact_lob18_k156A.txt -> (deleted 2026-12-12; 18 stages, more than the 17 of the record at order 11; source: `analysis/certify18/verify18.py`) (ambiguous) |
| 76 | `s18_p11_nsgeo_lob18_k156.txt` | (deleted 2026-12-12; 18 stages, more than the 17 of the record at order 11; source: `search/designs_hi.py`) |

**`realization/certify28/cert2.py`**

| line | cited | proposed replacement |
|---|---|---|
| 218 | `tableau.txt` | (deleted 2026-12-12; 89 stages, more than the 88 of the record at order 28; construction described in `realization/certify28/NOTES.md`) |

**`realization/certify28/cgpt_pred_dump.py`**

| line | cited | proposed replacement |
|---|---|---|
| 15 | `realization/one_more/order16_31/methods/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |

**`realization/certify28/pred28.py`**

| line | cited | proposed replacement |
|---|---|---|
| 18 | `s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |

**`realization/certify28/run.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 16 | `R/realization/one_more/order16_31/methods/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 28 | `M8/methods/erk28_89_a.txt` | (deleted 2026-12-12; 89 stages, more than the 88 of the record at order 28; construction described in `realization/moderate/explicit8/NOTES.md`) |
| 39 | `out28/tableau.txt` | (deleted 2026-12-12; 89 stages, more than the 88 of the record at order 28; construction described in `realization/certify28/NOTES.md`) |
| 40 | `out28/tableau.txt` | (deleted 2026-12-12; 89 stages, more than the 88 of the record at order 28; construction described in `realization/certify28/NOTES.md`) |

**`realization/certify29/cert2.py`**

| line | cited | proposed replacement |
|---|---|---|
| 218 | `tableau.txt` | realization/certify29/data/out29/tableau.txt -> `search/solutions/s94_p29_certify29_c29.txt`; realization/certify29/data/out29s/tableau.txt -> `search/solutions/s94_p29_certify29_c29s.txt` (ambiguous) |

**`realization/certify29/numbuild.py`**

| line | cited | proposed replacement |
|---|---|---|
| 2 | `erk29_94_a.txt` | `search/solutions/s94_p29_certify29_c29s.txt` |
| 30 | `out29/tableau.txt` | `search/solutions/s94_p29_certify29_c29.txt` |

**`realization/certify29/run.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 10 | `erk29_94_a.txt` | `search/solutions/s94_p29_certify29_c29s.txt` |
| 11 | `erk29_94_a.txt` | `search/solutions/s94_p29_certify29_c29s.txt` |
| 24 | `M12/methods/erk29_94_a.txt` | `search/solutions/s94_p29_certify29_c29s.txt` |
| 28 | `M12/methods/erk29_94_a.txt` | `search/solutions/s94_p29_certify29_c29s.txt` |
| 31 | `R/realization/one_more/order16_31/methods/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 33 | `out29/tableau.txt` | `search/solutions/s94_p29_certify29_c29.txt` |
| 34 | `M12/methods/erk29_94_a.txt` | `search/solutions/s94_p29_certify29_c29s.txt` |
| 36 | `out29/tableau.txt` | `search/solutions/s94_p29_certify29_c29.txt` |
| 37 | `out29/tableau.txt` | `search/solutions/s94_p29_certify29_c29.txt` |
| 39 | `out29s/tableau.txt` | `search/solutions/s94_p29_certify29_c29s.txt` |
| 40 | `out29s/tableau.txt` | `search/solutions/s94_p29_certify29_c29s.txt` |

**`realization/certify30/cert2.py`**

| line | cited | proposed replacement |
|---|---|---|
| 218 | `tableau.txt` | `search/solutions/s100_p30_certify30.txt` |

**`realization/certify30/cgpt_pred_dump.py`**

| line | cited | proposed replacement |
|---|---|---|
| 15 | `realization/one_more/order16_31/methods/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |

**`realization/certify30/pred28.py`**

| line | cited | proposed replacement |
|---|---|---|
| 18 | `s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |

**`realization/certify30/run.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 17 | `R/realization/one_more/order16_31/methods/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 25 | `M12/methods/erk30_100_a.txt` | `search/solutions/s100_p30_certify30.txt` |
| 31 | `out30/tableau.txt` | `search/solutions/s100_p30_certify30.txt` |
| 32 | `out30/tableau.txt` | `search/solutions/s100_p30_certify30.txt` |

**`realization/checks/cert15/other15.py`**

| line | cited | proposed replacement |
|---|---|---|
| 1 | `explicit2/methods/erk15_30_b.txt` | (deleted 2026-12-12; 30 stages, more than the 28 of the record at order 15; construction described in `realization/moderate/explicit2/NOTES.md`) |
| 23 | `../../moderate/explicit2/methods/erk15_30_b.txt` | (deleted 2026-12-12; 30 stages, more than the 28 of the record at order 15; construction described in `realization/moderate/explicit2/NOTES.md`) |
| 26 | `erk15_30_b.txt` | (deleted 2026-12-12; 30 stages, more than the 28 of the record at order 15; construction described in `realization/moderate/explicit2/NOTES.md`) |
| 89 | `../../moderate/explicit2/methods/erk20_49_a.txt` | (deleted 2026-12-12; 49 stages, more than the 47 of the record at order 20; construction described in `realization/moderate/explicit2/NOTES.md`) |

**`realization/checks/cert15/run15.py`**

| line | cited | proposed replacement |
|---|---|---|
| 23 | `../../moderate/cert15/erk15_30_cert.txt` | (deleted 2026-12-12; 30 stages, more than the 28 of the record at order 15; construction described in `realization/moderate/cert15/NOTES.md`) |
| 30 | `erk15_30_cert.txt` | (deleted 2026-12-12; 30 stages, more than the 28 of the record at order 15; construction described in `realization/moderate/cert15/NOTES.md`) |

**`realization/checks/certify28_a/cert_runs.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 4 | `repo/realization/moderate/explicit8/methods/erk28_89_a.txt` | (deleted 2026-12-12; 89 stages, more than the 88 of the record at order 28; construction described in `realization/moderate/explicit8/NOTES.md`) |

**`realization/checks/certify28_a/ctl.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 3 | `repo/realization/one_more/order16_31/methods/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |

**`realization/checks/certify28_a/run.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 14 | `repo/realization/one_more/order16_31/methods/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |

**`realization/checks/certify28_a/run_predict.py`**

| line | cited | proposed replacement |
|---|---|---|
| 15 | `realization/one_more/order16_31/methods/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |

**`realization/checks/certify28_a/seed700.py`**

| line | cited | proposed replacement |
|---|---|---|
| 9 | `s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |

**`realization/checks/certify28_b/pipeline2.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 5 | `R/one_more/order16_31/methods/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 10 | `R/moderate/explicit8/methods/erk28_89_a.txt` | (deleted 2026-12-12; 89 stages, more than the 88 of the record at order 28; construction described in `realization/moderate/explicit8/NOTES.md`) |

**`realization/checks/certify29_b/compare29.py`**

| line | cited | proposed replacement |
|---|---|---|
| 3 | `out29s/tableau.txt` | `search/solutions/s94_p29_certify29_c29s.txt` |
| 3 | `out29/tableau.txt` | `search/solutions/s94_p29_certify29_c29.txt` |
| 3 | `erk29_94_a.txt` | `search/solutions/s94_p29_certify29_c29s.txt` |
| 18 | `/certify29/data/out29s/tableau.txt` | `search/solutions/s94_p29_certify29_c29s.txt` |
| 18 | `/certify29/data/out29/tableau.txt` | `search/solutions/s94_p29_certify29_c29.txt` |
| 18 | `/moderate/explicit12/methods/erk29_94_a.txt` | `search/solutions/s94_p29_certify29_c29s.txt` |

**`realization/checks/certify29_b/opening_nodes.py`**

| line | cited | proposed replacement |
|---|---|---|
| 21 | `certify29/data/out29/tableau.txt` | `search/solutions/s94_p29_certify29_c29.txt` |
| 21 | `certify29/data/out29s/tableau.txt` | `search/solutions/s94_p29_certify29_c29s.txt` |
| 21 | `moderate/explicit12/methods/erk29_94_a.txt` | `search/solutions/s94_p29_certify29_c29s.txt` |

**`realization/checks/certify30_a/run.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 12 | `R/moderate/explicit12/methods/erk30_100_a.txt` | `search/solutions/s100_p30_certify30.txt` |
| 13 | `R/moderate/explicit12/methods/erk30_100_a.txt` | `search/solutions/s100_p30_certify30.txt` |

**`realization/checks/certify30_a/trees_own.py`**

| line | cited | proposed replacement |
|---|---|---|
| 1 | `out30/tableau.txt` | `search/solutions/s100_p30_certify30.txt` |
| 10 | `erk30_100_a.txt` | `search/solutions/s100_p30_certify30.txt` |
| 11 | `erk30_100_a.txt` | `search/solutions/s100_p30_certify30.txt` |

**`realization/checks/certify30_b/after.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 4 | `R/moderate/explicit12/methods/erk30_100_a.txt` | `search/solutions/s100_p30_certify30.txt` |

**`realization/checks/certify30_b/compare30.py`**

| line | cited | proposed replacement |
|---|---|---|
| 4 | `out30/tableau.txt` | `search/solutions/s100_p30_certify30.txt` |
| 5 | `erk30_100_a.txt` | `search/solutions/s100_p30_certify30.txt` |

**`realization/checks/cgpt_exact33_34_b/compare_archive.py`**

| line | cited | proposed replacement |
|---|---|---|
| 11 | `realization/explicit33/methods/erk33_122_A33t_1d.txt` | `search/solutions/s122_p33_exactA33t_1.txt` |
| 12 | `realization/explicit33/methods/erk33_122_A33t_2d.txt` | `search/solutions/s122_p33_exactA33t_2.txt` |
| 13 | `realization/explicit33/methods/erk33_122_A33u_1d.txt` | `search/solutions/s122_p33_exactA33u_1.txt` |
| 14 | `realization/explicit34/methods/erk34_131_B34a_1d.txt` | `search/solutions/s131_p34_exactB34a_1.txt` |
| 15 | `realization/explicit34/methods/erk34_131_B34a_59d.txt` | `search/solutions/s131_p34_exactB34a_59.txt` |

**`realization/checks/cgpt_orders33_37_a/code/reflection.py`**

| line | cited | proposed replacement |
|---|---|---|
| 4 | `realization/checks/order14_nonlinear/cert_s25_p14_small.txt` | `search/solutions/s25_p14_realization_small.txt` |

**`realization/checks/cgpt_records28_32_a/code/files_check.py`**

| line | cited | proposed replacement |
|---|---|---|
| 21 | `realization/moderate/explicit13/methods/erk28_88_a.txt` | `search/solutions/s88_p28_exactb28w_1.txt` |
| 22 | `realization/moderate/explicit13/methods/erk31_107_a.txt` | `search/solutions/s107_p31_exactj31P_94.txt` |
| 23 | `realization/diag32/methods/erk32_115_Z32s_120d.txt` | `search/solutions/s115_p32_exactZ32s_120.txt` |
| 24 | `realization/diag32/methods/erk32_115_Z32s_231d.txt` | `search/solutions/s115_p32_exactZ32s_231.txt` |

**`realization/checks/cgpt_records28_32_a/code/trees_all.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 6 | `E/s88_p28_exactb28w_1.txt` | `search/solutions/s88_p28_exactb28w_1.txt` |
| 7 | `E/s107_p31_exactj31P_94.txt` | `search/solutions/s107_p31_exactj31P_94.txt` |
| 10 | `R/realization/moderate/explicit13/methods/erk28_88_a.txt` | `search/solutions/s88_p28_exactb28w_1.txt` |
| 11 | `R/realization/moderate/explicit13/methods/erk31_107_a.txt` | `search/solutions/s107_p31_exactj31P_94.txt` |

**`realization/checks/cgpt_records28_32_b/compare_archive.py`**

| line | cited | proposed replacement |
|---|---|---|
| 12 | `s88_p28_exactb28w_1.txt` | `search/solutions/s88_p28_exactb28w_1.txt` |
| 12 | `realization/moderate/explicit13/methods/erk28_88_a.txt` | `search/solutions/s88_p28_exactb28w_1.txt` |
| 13 | `s107_p31_exactj31P_94.txt` | `search/solutions/s107_p31_exactj31P_94.txt` |
| 13 | `realization/moderate/explicit13/methods/erk31_107_a.txt` | `search/solutions/s107_p31_exactj31P_94.txt` |
| 14 | `s115_p32_exactZ32s_120.txt` | `search/solutions/s115_p32_exactZ32s_120.txt` |
| 14 | `realization/diag32/methods/erk32_115_Z32s_120d.txt` | `search/solutions/s115_p32_exactZ32s_120.txt` |
| 15 | `s115_p32_exactZ32s_231.txt` | `search/solutions/s115_p32_exactZ32s_231.txt` |
| 15 | `realization/diag32/methods/erk32_115_Z32s_231d.txt` | `search/solutions/s115_p32_exactZ32s_231.txt` |

**`realization/checks/cgpt_reduced33_38_a/code/batch2.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 9 | `realization/checks/order14_nonlinear/cert_s25_p14_small.txt` | `search/solutions/s25_p14_realization_small.txt` |

**`realization/checks/check_methods.py`**

| line | cited | proposed replacement |
|---|---|---|
| 74 | `analysis/certify18/s18_p11_exact_lob18_k156A.txt` | (deleted 2026-12-12; 18 stages, more than the 17 of the record at order 11) |
| 78 | `data/zhang16_order10_A1.txt` | (deleted 2026-12-12; 16 stages, more than the 15 of the record at order 10; construction described in `data/README.md`) |
| 78 | `data/zhang16_order10_A2.txt` | (deleted 2026-12-12; 16 stages, more than the 15 of the record at order 10; construction described in `data/README.md`) |
| 79 | `search/solutions/s20_p11_rad20_k10_hp130.txt` | (deleted 2026-12-12; 20 stages, more than the 17 of the record at order 11; source: `analysis/certify_p11/refine_G.py`) |
| 80 | `search/solutions/s21_p11_rad21_k23_hp130.txt` | (deleted 2026-12-12; 21 stages, more than the 17 of the record at order 11; source: `analysis/certify_p11/refine_G.py`) |

**`realization/checks/connections.py`**

| line | cited | proposed replacement |
|---|---|---|
| 209 | `analysis/certify18/s18_p11_exact_lob18_k156A.txt` | (deleted 2026-12-12; 18 stages, more than the 17 of the record at order 11) |

**`realization/checks/end_profiles_a/run/q17.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 6 | `methods/s20_47_a.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 7 | `methods/erk24_65_a.txt` | `search/solutions/s65_p24_cgpt.txt` |
| 8 | `methods/erk32_118_a.txt` | (deleted 2026-12-12; 118 stages, more than the 115 of the record at order 32; construction described in `realization/moderate/explicit32/NOTES.md`) |

**`realization/checks/end_profiles_a/run/q18.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 6 | `methods/s39_p18_first.txt` | `search/solutions/s39_p18_realization_first.txt` |
| 7 | `methods/erk28_88_a.txt` | `search/solutions/s88_p28_exactb28w_1.txt` |

**`realization/checks/end_profiles_a/run/q3.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 7 | `methods/s20_47_a.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 8 | `methods/erk28_88_a.txt` | `search/solutions/s88_p28_exactb28w_1.txt` |
| 10 | `methods/erk24_65_a.txt` | `search/solutions/s65_p24_cgpt.txt` |
| 11 | `methods/erk32_118_a.txt` | (deleted 2026-12-12; 118 stages, more than the 115 of the record at order 32; construction described in `realization/moderate/explicit32/NOTES.md`) |

**`realization/checks/end_profiles_a/run/q4.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 6 | `methods/erk30_100_a.txt` | `search/solutions/s100_p30_certify30.txt` |
| 7 | `methods/erk30_100_a.txt` | `search/solutions/s100_p30_certify30.txt` |
| 8 | `methods/erk31_107_a.txt` | `search/solutions/s107_p31_exactj31P_94.txt` |
| 9 | `methods/erk32_118_a.txt` | (deleted 2026-12-12; 118 stages, more than the 115 of the record at order 32; construction described in `realization/moderate/explicit32/NOTES.md`) |
| 10 | `methods/erk32_118_a.txt` | (deleted 2026-12-12; 118 stages, more than the 115 of the record at order 32; construction described in `realization/moderate/explicit32/NOTES.md`) |

**`realization/checks/end_profiles_a/run/q5.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 7 | `methods/erk30_100_a.txt` | `search/solutions/s100_p30_certify30.txt` |
| 8 | `methods/erk32_118_a.txt` | (deleted 2026-12-12; 118 stages, more than the 115 of the record at order 32; construction described in `realization/moderate/explicit32/NOTES.md`) |
| 9 | `methods/s20_47_a.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 12 | `methods/erk31_107_a.txt` | `search/solutions/s107_p31_exactj31P_94.txt` |
| 13 | `methods/erk28_88_a.txt` | `search/solutions/s88_p28_exactb28w_1.txt` |
| 14 | `methods/erk24_65_a.txt` | `search/solutions/s65_p24_cgpt.txt` |

**`realization/checks/end_profiles_b/cert_b.py`**

| line | cited | proposed replacement |
|---|---|---|
| 5 | `s20_47_a.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 5 | `erk23_60_a.txt` | `search/solutions/s60_p23_cgpt.txt` |

**`realization/checks/end_profiles_b/run_core19.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 7 | `M/realization/moderate/explicit20b/methods/s20_47_a.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 8 | `M/realization/moderate/explicit20b/methods/s20_47_a.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 9 | `M/realization/checks/orders20_23_exact/tmp/s47_310.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 10 | `M/realization/moderate/explicit9/methods/erk23_60_a.txt` | `search/solutions/s60_p23_cgpt.txt` |
| 14 | `realization/one_more/order15/methods/s28_p15_first.txt` | `search/solutions/s28_p15_realization_first.txt` |
| 15 | `realization/moderate/explicit5/data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 15 | `realization/one_more/order17c/methods/s35_p17_first.txt` | `search/solutions/s35_p17_realization_first.txt` |
| 16 | `realization/moderate/explicit18two/methods/s39_p18_first.txt` | `search/solutions/s39_p18_realization_first.txt` |
| 16 | `realization/moderate/explicit19two/methods/s43_p19_first.txt` | `search/solutions/s43_p19_realization_first.txt` |
| 17 | `realization/moderate/explicit20b/methods/s20_47_a.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 17 | `realization/moderate/explicit20to22/methods/s21_52_a.txt` | `search/solutions/s52_p21_realization_a.txt` |
| 18 | `realization/moderate/explicit20to22/methods/s22_56_a.txt` | `search/solutions/s56_p22_realization_a.txt` |
| 18 | `realization/moderate/explicit9/methods/erk23_60_a.txt` | `search/solutions/s60_p23_cgpt.txt` |
| 19 | `realization/moderate/explicit7/methods/erk24_65_a.txt` | `search/solutions/s65_p24_cgpt.txt` |

**`realization/checks/end_profiles_b/run_core20.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 7 | `realization/moderate/explicit8/methods/erk25_71_a.txt` | `search/solutions/s71_p25_cgpt.txt` |
| 7 | `realization/moderate/explicit8/methods/erk26_76_a.txt` | `search/solutions/s76_p26_cgpt.txt` |
| 8 | `realization/moderate/explicit8/methods/erk27_83_a.txt` | `search/solutions/s83_p27_cgpt.txt` |
| 8 | `realization/moderate/explicit13/methods/erk28_88_a.txt` | `search/solutions/s88_p28_exactb28w_1.txt` |
| 9 | `realization/moderate/explicit32/methods/erk32_118_a.txt` | (deleted 2026-12-12; 118 stages, more than the 115 of the record at order 32; construction described in `realization/moderate/explicit32/NOTES.md`) |
| 10 | `realization/moderate/explicit12/methods/erk29_94_a.txt` | `search/solutions/s94_p29_certify29_c29s.txt` |
| 10 | `realization/moderate/explicit12/methods/erk30_100_a.txt` | `search/solutions/s100_p30_certify30.txt` |
| 11 | `realization/moderate/explicit13/methods/erk31_107_a.txt` | `search/solutions/s107_p31_exactj31P_94.txt` |

**`realization/checks/end_profiles_b/run_stage2_core19.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 8 | `M/realization/moderate/explicit20b/methods/s20_47_a.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 9 | `M/realization/moderate/explicit20b/methods/s20_47_a.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 10 | `M/realization/moderate/explicit9/methods/erk23_60_a.txt` | `search/solutions/s60_p23_cgpt.txt` |
| 11 | `M/realization/moderate/explicit9/methods/erk23_60_a.txt` | `search/solutions/s60_p23_cgpt.txt` |

**`realization/checks/end_profiles_b/run_stage3.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 8 | `explicit20b/methods/s20_47_a.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 8 | `explicit12/methods/erk29_94_a.txt` | `search/solutions/s94_p29_certify29_c29s.txt` |
| 8 | `explicit12/methods/erk30_100_a.txt` | `search/solutions/s100_p30_certify30.txt` |
| 9 | `explicit13/methods/erk31_107_a.txt` | `search/solutions/s107_p31_exactj31P_94.txt` |
| 9 | `explicit32/methods/erk32_118_a.txt` | (deleted 2026-12-12; 118 stages, more than the 115 of the record at order 32; construction described in `realization/moderate/explicit32/NOTES.md`) |
| 9 | `explicit13/methods/erk28_88_a.txt` | `search/solutions/s88_p28_exactb28w_1.txt` |
| 12 | `M/explicit12/methods/erk30_100_a.txt` | `search/solutions/s100_p30_certify30.txt` |
| 15 | `M/explicit32/methods/erk32_118_a.txt` | (deleted 2026-12-12; 118 stages, more than the 115 of the record at order 32; construction described in `realization/moderate/explicit32/NOTES.md`) |
| 16 | `M/explicit13/methods/erk31_107_a.txt` | `search/solutions/s107_p31_exactj31P_94.txt` |

**`realization/checks/erk_dirk_map_b/rkb.py`**

| line | cited | proposed replacement |
|---|---|---|
| 18 | `one_more/order12_opt/methods/s19_p12_smallcoef.txt` | `search/solutions/s19_p12_realization_smallcoef.txt` |
| 19 | `one_more/order12_opt/methods/s19_p12_balanced.txt` | `search/solutions/s19_p12_realization_balanced.txt` |
| 20 | `one_more/order13_nonlinear/methods/s22_p13_first.txt` | `search/solutions/s22_p13_realization_first.txt` |
| 21 | `one_more/order14_nonlinear2/methods/s25_p14_small.txt` | `search/solutions/s25_p14_realization_small.txt` |
| 22 | `one_more/order14_nonlinear2/methods/s25_p14_first.txt` | `search/solutions/s25_p14_realization_first.txt` |
| 23 | `checks/order15_28/cert_s28_p15.txt` | `search/solutions/s28_p15_realization_first.txt` |
| 24 | `one_more/order16_31/methods/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 25 | `one_more/order17c/methods/s35_p17_first.txt` | `search/solutions/s35_p17_realization_first.txt` |

**`realization/checks/explicit33_b/run_rest19.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 5 | `methods/erk32_115_Z32s_231d.txt` | `search/solutions/s115_p32_exactZ32s_231.txt` |
| 6 | `methods/erk33_122_A33t_1d.txt` | `search/solutions/s122_p33_exactA33t_1.txt` |
| 7 | `methods/erk33_122_A33u_1d.txt` | `search/solutions/s122_p33_exactA33u_1.txt` |
| 8 | `methods/erk33_122_A33t_1d.txt` | `search/solutions/s122_p33_exactA33t_1.txt` |

**`realization/checks/explicit33_b/run_rest20.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 4 | `methods/erk33_122_A33t_1d.txt` | `search/solutions/s122_p33_exactA33t_1.txt` |
| 5 | `methods/erk33_122_A33t_2d.txt` | `search/solutions/s122_p33_exactA33t_2.txt` |
| 6 | `methods/erk33_122_A33u_1d.txt` | `search/solutions/s122_p33_exactA33u_1.txt` |
| 7 | `methods/erk33_122_A33u_1d.txt` | `search/solutions/s122_p33_exactA33u_1.txt` |

**`realization/checks/game_search2_b/run_ends.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 6 | `methods/s20_47_a.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 7 | `methods/erk23_60_a.txt` | `search/solutions/s60_p23_cgpt.txt` |
| 8 | `methods/erk32_118_a.txt` | (deleted 2026-12-12; 118 stages, more than the 115 of the record at order 32; construction described in `realization/moderate/explicit32/NOTES.md`) |
| 9 | `methods/erk30_100_a.txt` | `search/solutions/s100_p30_certify30.txt` |
| 10 | `methods/erk32_118_a.txt` | (deleted 2026-12-12; 118 stages, more than the 115 of the record at order 32; construction described in `realization/moderate/explicit32/NOTES.md`) |

**`realization/checks/growth/test_stored.py`**

| line | cited | proposed replacement |
|---|---|---|
| 46 | `s18_p11_exact_lob18_k156A.txt` | analysis/certify18/s18_p11_exact_lob18_k156A.txt -> (deleted 2026-12-12; 18 stages, more than the 17 of the record at order 11); search/solutions/s18_p11_exact_lob18_k156A.txt -> (deleted 2026-12-12; 18 stages, more than the 17 of the record at order 11; source: `analysis/certify18/verify18.py`) (ambiguous) |
| 47 | `s20_p11_rad20_k10_hp130.txt` | (deleted 2026-12-12; 20 stages, more than the 17 of the record at order 11; source: `analysis/certify_p11/refine_G.py`) |
| 47 | `s21_p11_rad21_k23_hp130.txt` | (deleted 2026-12-12; 21 stages, more than the 17 of the record at order 11; source: `analysis/certify_p11/refine_G.py`) |
| 49 | `zhang16_order10_A1.txt` | (deleted 2026-12-12; 16 stages, more than the 15 of the record at order 10; construction described in `data/README.md`) |
| 49 | `zhang16_order10_A2.txt` | (deleted 2026-12-12; 16 stages, more than the 15 of the record at order 10; construction described in `data/README.md`) |
| 58 | `s18_p11_nsgeo_lob18_k.txt` | (deleted 2026-12-12; 18 stages, more than the 17 of the record at order 11; source: `search/designs_hi.py`) |

**`realization/checks/order11/realizations.py`**

| line | cited | proposed replacement |
|---|---|---|
| 238 | `analysis/certify18/s18_p11_exact_lob18_k156A.txt` | (deleted 2026-12-12; 18 stages, more than the 17 of the record at order 11) |
| 239 | `data/zhang16_order10_A1.txt` | (deleted 2026-12-12; 16 stages, more than the 15 of the record at order 10; construction described in `data/README.md`) |
| 239 | `data/zhang16_order10_A2.txt` | (deleted 2026-12-12; 16 stages, more than the 15 of the record at order 10; construction described in `data/README.md`) |
| 241 | `search/solutions/s20_p11_rad20_k10_hp130.txt` | (deleted 2026-12-12; 20 stages, more than the 17 of the record at order 11; source: `analysis/certify_p11/refine_G.py`) |
| 241 | `search/solutions/s21_p11_rad21_k23_hp130.txt` | (deleted 2026-12-12; 21 stages, more than the 17 of the record at order 11; source: `analysis/certify_p11/refine_G.py`) |

**`realization/checks/order11/short_proofs_check.py`**

| line | cited | proposed replacement |
|---|---|---|
| 71 | `analysis/certify18/s18_p11_exact_lob18_k156A.txt` | (deleted 2026-12-12; 18 stages, more than the 17 of the record at order 11) |
| 72 | `data/zhang16_order10_A1.txt` | (deleted 2026-12-12; 16 stages, more than the 15 of the record at order 10; construction described in `data/README.md`) |

**`realization/checks/order13_nonlinear/tangent.py`**

| line | cited | proposed replacement |
|---|---|---|
| 2 | `cert_s22_p13_first.txt` | `search/solutions/s22_p13_realization_first.txt` |

**`realization/checks/order14_nonlinear/notes_check.py`**

| line | cited | proposed replacement |
|---|---|---|
| 5 | `../../one_more/order14_nonlinear2/methods/s25_p14_small.txt` | `search/solutions/s25_p14_realization_small.txt` |

**`realization/checks/order15_28/controls28.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 2 | `../../one_more/order15/methods/s28_p15_first.txt` | `search/solutions/s28_p15_realization_first.txt` |

**`realization/checks/order15_28/values28.py`**

| line | cited | proposed replacement |
|---|---|---|
| 1 | `cert_s28_p15.txt` | `search/solutions/s28_p15_realization_first.txt` |

**`realization/checks/order16_end/hand.py`**

| line | cited | proposed replacement |
|---|---|---|
| 22 | `cgpt/certify-17-20-23/s47-p20.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 22 | `cgpt/priority-work/s52-p21.txt` | `search/solutions/s52_p21_cgpt.txt` |
| 22 | `cgpt/priority-work/s56-p22.txt` | `search/solutions/s56_p22_cgpt.txt` |
| 22 | `cgpt/certify-17-20-23/s60-p23.txt` | `search/solutions/s60_p23_cgpt.txt` |

**`realization/checks/order17_32b/run_ends.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 3 | `cgpt/certify-17-20-23/s47-p20.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 3 | `cgpt/certify-17-20-23/s60-p23.txt` | `search/solutions/s60_p23_cgpt.txt` |
| 3 | `cgpt/certify-24/s65-p24.txt` | `search/solutions/s65_p24_cgpt.txt` |
| 3 | `cgpt/certify-24/s71-p25.txt` | `search/solutions/s71_p25_cgpt.txt` |
| 3 | `cgpt/certify-26-27/s76-p26.txt` | `search/solutions/s76_p26_cgpt.txt` |
| 4 | `cgpt/certify-26-27/s83-p27.txt` | `search/solutions/s83_p27_cgpt.txt` |
| 4 | `cgpt/priority-work/s52-p21.txt` | `search/solutions/s52_p21_cgpt.txt` |
| 4 | `cgpt/priority-work/s56-p22.txt` | `search/solutions/s56_p22_cgpt.txt` |
| 4 | `D/explicit12/methods/erk29_94_a.txt` | `search/solutions/s94_p29_certify29_c29s.txt` |
| 4 | `D/explicit12/methods/erk29_95_a.txt` | (deleted 2026-12-12; 95 stages, more than the 94 of the record at order 29; construction described in `realization/moderate/explicit12/NOTES.md`) |
| 4 | `D/explicit12/methods/erk30_100_a.txt` | `search/solutions/s100_p30_certify30.txt` |
| 5 | `D/explicit12/methods/erk30_101_a.txt` | (deleted 2026-12-12; 101 stages, more than the 100 of the record at order 30; construction described in `realization/moderate/explicit12/NOTES.md`) |
| 5 | `D/explicit13/methods/erk28_88_a.txt` | `search/solutions/s88_p28_exactb28w_1.txt` |
| 5 | `D/explicit13/methods/erk31_107_a.txt` | `search/solutions/s107_p31_exactj31P_94.txt` |
| 5 | `D/explicit20b/methods/s20_47_a.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 5 | `D/explicit20to22/methods/s21_52_a.txt` | `search/solutions/s52_p21_realization_a.txt` |
| 6 | `D/explicit20to22/methods/s21_52_b.txt` | `search/solutions/s52_p21_realization_b.txt` |
| 6 | `D/explicit20to22/methods/s22_56_a.txt` | `search/solutions/s56_p22_realization_a.txt` |
| 6 | `D/explicit6/methods/erk23_61_a.txt` | (deleted 2026-12-12; 61 stages, more than the 60 of the record at order 23; construction described in `realization/moderate/explicit6/NOTES.md`) |
| 6 | `D/explicit7/methods/erk24_65_a.txt` | `search/solutions/s65_p24_cgpt.txt` |
| 6 | `D/explicit8/methods/erk25_71_a.txt` | `search/solutions/s71_p25_cgpt.txt` |
| 7 | `D/explicit8/methods/erk26_76_a.txt` | `search/solutions/s76_p26_cgpt.txt` |
| 7 | `D/explicit8/methods/erk27_83_a.txt` | `search/solutions/s83_p27_cgpt.txt` |
| 7 | `D/explicit8/methods/erk28_89_a.txt` | (deleted 2026-12-12; 89 stages, more than the 88 of the record at order 28; construction described in `realization/moderate/explicit8/NOTES.md`) |
| 7 | `D/explicit9/methods/erk23_60_a.txt` | `search/solutions/s60_p23_cgpt.txt` |

**`realization/checks/order22_exact/b22.py`**

| line | cited | proposed replacement |
|---|---|---|
| 3 | `s56-p22.txt` | `search/solutions/s56_p22_cgpt.txt` |
| 128 | `s56-p22.txt` | `search/solutions/s56_p22_cgpt.txt` |

**`realization/checks/order22_exact/controls22.py`**

| line | cited | proposed replacement |
|---|---|---|
| 1 | `s56-p22.txt` | `search/solutions/s56_p22_cgpt.txt` |

**`realization/checks/order22_exact/seed22own.py`**

| line | cited | proposed replacement |
|---|---|---|
| 10 | `/methods/s19_p12_smallcoef.txt` | `search/solutions/s19_p12_realization_smallcoef.txt` |

**`realization/checks/order9/methods.py`**

| line | cited | proposed replacement |
|---|---|---|
| 104 | `data/zhang16_order10_A1.txt` | (deleted 2026-12-12; 16 stages, more than the 15 of the record at order 10; construction described in `data/README.md`) |
| 104 | `data/zhang16_order10_A2.txt` | (deleted 2026-12-12; 16 stages, more than the 15 of the record at order 10; construction described in `data/README.md`) |
| 108 | `analysis/certify18/s18_p11_exact_lob18_k156A.txt` | (deleted 2026-12-12; 18 stages, more than the 17 of the record at order 11) |

**`realization/checks/orders16_21_exact/b21.py`**

| line | cited | proposed replacement |
|---|---|---|
| 2 | `s52-p21.txt` | `search/solutions/s52_p21_cgpt.txt` |
| 115 | `s52-p21.txt` | `search/solutions/s52_p21_cgpt.txt` |

**`realization/checks/orders18_19_exact/visible.py`**

| line | cited | proposed replacement |
|---|---|---|
| 8 | `realization/moderate/explicit18two/methods/s39_p18_first.txt` | `search/solutions/s39_p18_realization_first.txt` |
| 8 | `realization/moderate/explicit19two/methods/s43_p19_first.txt` | `search/solutions/s43_p19_realization_first.txt` |

**`realization/checks/orders20_23_exact/run.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 10 | `C/s47-p20.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 10 | `s47-p20.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 10 | `C/s60-p23.txt` | `search/solutions/s60_p23_cgpt.txt` |
| 10 | `s60-p23.txt` | `search/solutions/s60_p23_cgpt.txt` |
| 14 | `C/s47-p20.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 14 | `C/s60-p23.txt` | `search/solutions/s60_p23_cgpt.txt` |
| 15 | `C/s47-p20.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 15 | `s47-p20.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 15 | `C/s60-p23.txt` | `search/solutions/s60_p23_cgpt.txt` |
| 15 | `s60-p23.txt` | `search/solutions/s60_p23_cgpt.txt` |
| 20 | `s47-p20.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 20 | `M/explicit20b/methods/s20_47_a.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 20 | `s47_310.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 24 | `s60-p23.txt` | `search/solutions/s60_p23_cgpt.txt` |
| 24 | `M/explicit9/methods/erk23_60_a.txt` | `search/solutions/s60_p23_cgpt.txt` |
| 24 | `s60_310.txt` | `search/solutions/s60_p23_cgpt.txt` |
| 26 | `s47-p20.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 26 | `M/explicit20b/methods/s20_47_a.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 26 | `s47_310.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 26 | `s60-p23.txt` | `search/solutions/s60_p23_cgpt.txt` |
| 26 | `M/explicit9/methods/erk23_60_a.txt` | `search/solutions/s60_p23_cgpt.txt` |
| 26 | `s60_310.txt` | `search/solutions/s60_p23_cgpt.txt` |
| 27 | `s47-p20.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 27 | `s60-p23.txt` | `search/solutions/s60_p23_cgpt.txt` |

**`realization/checks/orders20_23_exact/second20.py`**

| line | cited | proposed replacement |
|---|---|---|
| 2 | `s47-p20.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 23 | `s47-p20.txt` | `search/solutions/s47_p20_cgpt.txt` |

**`realization/checks/orders20_23_exact/second23.py`**

| line | cited | proposed replacement |
|---|---|---|
| 3 | `s60-p23.txt` | `search/solutions/s60_p23_cgpt.txt` |
| 50 | `s60-p23.txt` | `search/solutions/s60_p23_cgpt.txt` |

**`realization/checks/orders24_25_exact/run.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 11 | `/s65-p24.txt` | `search/solutions/s65_p24_cgpt.txt` |
| 11 | `/s71-p25.txt` | `search/solutions/s71_p25_cgpt.txt` |
| 22 | `C/s65-p24.txt` | `search/solutions/s65_p24_cgpt.txt` |
| 22 | `M/explicit7/methods/erk24_65_a.txt` | `search/solutions/s65_p24_cgpt.txt` |
| 23 | `C/s71-p25.txt` | `search/solutions/s71_p25_cgpt.txt` |
| 23 | `M/explicit8/methods/erk25_71_a.txt` | `search/solutions/s71_p25_cgpt.txt` |

**`realization/checks/orders26_27_exact/run.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 11 | `/s76-p26.txt` | `search/solutions/s76_p26_cgpt.txt` |
| 11 | `/s83-p27.txt` | `search/solutions/s83_p27_cgpt.txt` |
| 21 | `M7/data/s25_p14_minerr.txt` | `search/solutions/s25_p14_realization_minerr.txt` |
| 24 | `E/s76-p26.txt` | `search/solutions/s76_p26_cgpt.txt` |
| 24 | `M8/methods/erk26_76_a.txt` | `search/solutions/s76_p26_cgpt.txt` |
| 24 | `E/s83-p27.txt` | `search/solutions/s83_p27_cgpt.txt` |
| 24 | `M8/methods/erk27_83_a.txt` | `search/solutions/s83_p27_cgpt.txt` |
| 25 | `E/s76-p26.txt` | `search/solutions/s76_p26_cgpt.txt` |
| 25 | `E/s83-p27.txt` | `search/solutions/s83_p27_cgpt.txt` |

**`realization/checks/orders26_27_exact/seedown.py`**

| line | cited | proposed replacement |
|---|---|---|
| 6 | `s25_p14_minerr.txt` | `search/solutions/s25_p14_realization_minerr.txt` |

**`realization/checks/parallel_high_order_b/survey_b.py`**

| line | cited | proposed replacement |
|---|---|---|
| 16 | `realization/one_more/order16_31/methods/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 17 | `realization/moderate/explicit18two/methods/s39_p18_first.txt` | `search/solutions/s39_p18_realization_first.txt` |
| 18 | `realization/moderate/explicit20b/methods/s20_47_a.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 19 | `realization/moderate/explicit7/methods/erk24_65_a.txt` | `search/solutions/s65_p24_cgpt.txt` |
| 20 | `realization/moderate/explicit13/methods/erk28_88_a.txt` | `search/solutions/s88_p28_exactb28w_1.txt` |
| 21 | `realization/moderate/explicit13/methods/erk31_107_a.txt` | `search/solutions/s107_p31_exactj31P_94.txt` |
| 22 | `realization/explicit33/methods/erk33_122_A33t_1d.txt` | `search/solutions/s122_p33_exactA33t_1.txt` |

**`realization/checks/real_certificates_b/batch_full.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 3 | `methods/s25_p14_small.txt` | `search/solutions/s25_p14_realization_small.txt` |

**`realization/checks/recipe_enum_b/batch1.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 10 | `M/moderate/explicit4/data/s32_p16_first.txt` | realization/moderate/explicit4/data/s32_p16_first.txt -> (deleted 2026-12-12; 32 stages, more than the 31 of the record at order 16; construction described in `realization/moderate/explicit4/NOTES.md`); realization/moderate/explicit6/data/s32_p16_first.txt -> (deleted 2026-12-12; 32 stages, more than the 31 of the record at order 16; construction described in `realization/moderate/explicit6/NOTES.md`); realization/moderate/explicit7/data/s32_p16_first.txt -> (deleted 2026-12-12; 32 stages, more than the 31 of the record at order 16; construction described in `realization/moderate/explicit7/NOTES.md`); realization/one_more/order16/methods/s32_p16_first.txt -> (deleted 2026-12-12; 32 stages, more than the 31 of the record at order 16; construction described in `realization/one_more/order16/NOTES.md`) (ambiguous) |
| 11 | `M/one_more/order17c/methods/s35_p17_first.txt` | `search/solutions/s35_p17_realization_first.txt` |
| 12 | `M/one_more/order17b/methods/s36_p17_first.txt` | (deleted 2026-12-12; 36 stages, more than the 35 of the record at order 17; construction described in `realization/one_more/order17b/NOTES.md`) |
| 13 | `M/moderate/explicit18two/methods/s39_p18_first.txt` | `search/solutions/s39_p18_realization_first.txt` |
| 14 | `M/moderate/explicit19two/methods/s43_p19_first.txt` | `search/solutions/s43_p19_realization_first.txt` |
| 15 | `M/moderate/explicit20b/methods/s20_47_a.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 16 | `M/moderate/explicit20to22/methods/s21_52_a.txt` | `search/solutions/s52_p21_realization_a.txt` |
| 17 | `M/moderate/explicit20to22/methods/s22_56_a.txt` | `search/solutions/s56_p22_realization_a.txt` |
| 18 | `M/moderate/explicit9/methods/erk23_60_a.txt` | `search/solutions/s60_p23_cgpt.txt` |
| 19 | `M/moderate/explicit7/methods/erk24_65_a.txt` | `search/solutions/s65_p24_cgpt.txt` |
| 20 | `M/moderate/explicit8/methods/erk25_71_a.txt` | `search/solutions/s71_p25_cgpt.txt` |
| 21 | `M/moderate/explicit8/methods/erk26_76_a.txt` | `search/solutions/s76_p26_cgpt.txt` |
| 22 | `M/moderate/explicit8/methods/erk27_83_a.txt` | `search/solutions/s83_p27_cgpt.txt` |
| 23 | `M/moderate/explicit13/methods/erk28_88_a.txt` | `search/solutions/s88_p28_exactb28w_1.txt` |
| 24 | `M/moderate/explicit12/methods/erk29_94_a.txt` | `search/solutions/s94_p29_certify29_c29s.txt` |
| 25 | `M/moderate/explicit12/methods/erk30_100_a.txt` | `search/solutions/s100_p30_certify30.txt` |
| 26 | `M/moderate/explicit13/methods/erk31_107_a.txt` | `search/solutions/s107_p31_exactj31P_94.txt` |
| 27 | `M/moderate/explicit32/methods/erk32_118_a.txt` | (deleted 2026-12-12; 118 stages, more than the 115 of the record at order 32; construction described in `realization/moderate/explicit32/NOTES.md`) |

**`realization/checks/recipe_enum_b/batch2.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 11 | `M/moderate/explicit4/data/s32_p16_first.txt` | realization/moderate/explicit4/data/s32_p16_first.txt -> (deleted 2026-12-12; 32 stages, more than the 31 of the record at order 16; construction described in `realization/moderate/explicit4/NOTES.md`); realization/moderate/explicit6/data/s32_p16_first.txt -> (deleted 2026-12-12; 32 stages, more than the 31 of the record at order 16; construction described in `realization/moderate/explicit6/NOTES.md`); realization/moderate/explicit7/data/s32_p16_first.txt -> (deleted 2026-12-12; 32 stages, more than the 31 of the record at order 16; construction described in `realization/moderate/explicit7/NOTES.md`); realization/one_more/order16/methods/s32_p16_first.txt -> (deleted 2026-12-12; 32 stages, more than the 31 of the record at order 16; construction described in `realization/one_more/order16/NOTES.md`) (ambiguous) |
| 12 | `M/one_more/order17c/methods/s35_p17_first.txt` | `search/solutions/s35_p17_realization_first.txt` |
| 13 | `M/one_more/order17b/methods/s36_p17_first.txt` | (deleted 2026-12-12; 36 stages, more than the 35 of the record at order 17; construction described in `realization/one_more/order17b/NOTES.md`) |
| 14 | `M/moderate/explicit18two/methods/s39_p18_first.txt` | `search/solutions/s39_p18_realization_first.txt` |
| 15 | `M/moderate/explicit19two/methods/s43_p19_first.txt` | `search/solutions/s43_p19_realization_first.txt` |
| 16 | `M/moderate/explicit20b/methods/s20_47_a.txt` | `search/solutions/s47_p20_cgpt.txt` |
| 17 | `M/moderate/explicit20to22/methods/s21_52_a.txt` | `search/solutions/s52_p21_realization_a.txt` |
| 18 | `M/moderate/explicit20to22/methods/s22_56_a.txt` | `search/solutions/s56_p22_realization_a.txt` |

**`realization/checks/recipe_enum_b/batch4.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 6 | `M/moderate/explicit12/methods/erk30_100_a.txt` | `search/solutions/s100_p30_certify30.txt` |
| 6 | `M/moderate/explicit13/methods/erk31_107_a.txt` | `search/solutions/s107_p31_exactj31P_94.txt` |
| 6 | `M/moderate/explicit32/methods/erk32_118_a.txt` | (deleted 2026-12-12; 118 stages, more than the 115 of the record at order 32; construction described in `realization/moderate/explicit32/NOTES.md`) |
| 9 | `M/moderate/explicit18two/methods/s39_p18_first.txt` | `search/solutions/s39_p18_realization_first.txt` |

**`realization/checks/recipe_enum_b/batch6.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 6 | `M/explicit13/methods/erk31_107_a.txt` | `search/solutions/s107_p31_exactj31P_94.txt` |
| 7 | `M/explicit32/methods/erk32_118_a.txt` | (deleted 2026-12-12; 118 stages, more than the 115 of the record at order 32; construction described in `realization/moderate/explicit32/NOTES.md`) |
| 8 | `M/explicit13/methods/erk31_107_a.txt` | `search/solutions/s107_p31_exactj31P_94.txt` |
| 9 | `M/explicit32/methods/erk32_118_a.txt` | (deleted 2026-12-12; 118 stages, more than the 115 of the record at order 32; construction described in `realization/moderate/explicit32/NOTES.md`) |

**`realization/checks/tools/spancheck/convert/make_inputs.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 11 | `R/cgpt/order21/s58-p21.txt` | (deleted 2026-12-12; 58 stages, more than the 52 of the record at order 21; construction described in `cgpt/order21/README.md`) |
| 11 | `inputs/cgpt_s58_p21_nf.txt` | (deleted 2026-12-12; 58 stages, more than the 52 of the record at order 21; construction described in `realization/checks/tools/spancheck/NOTES.md`) |
| 12 | `R/cgpt/order21_56/s56-p21.txt` | (deleted 2026-12-12; 56 stages, more than the 52 of the record at order 21; construction described in `cgpt/order21_56/README.md`) |
| 12 | `inputs/cgpt_s56_p21_nf.txt` | (deleted 2026-12-12; 56 stages, more than the 52 of the record at order 21; construction described in `realization/checks/tools/spancheck/NOTES.md`) |
| 13 | `R/cgpt/order22/s62-p22.txt` | (deleted 2026-12-12; 62 stages, more than the 56 of the record at order 22; construction described in `cgpt/order22/README.md`) |
| 13 | `inputs/cgpt_s62_p22_nf.txt` | (deleted 2026-12-12; 62 stages, more than the 56 of the record at order 22; construction described in `realization/checks/tools/spancheck/NOTES.md`) |

**`realization/checks/tools/spancheck/tabio.py`**

| line | cited | proposed replacement |
|---|---|---|
| 14 | `analysis/certify18/s18_p11_exact_lob18_k156A.txt` | (deleted 2026-12-12; 18 stages, more than the 17 of the record at order 11) |

**`realization/checks/tools/spancheck/tests/ws_job2_cgpt21.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 7 | `inputs/cgpt_s58_p21_nf.txt` | (deleted 2026-12-12; 58 stages, more than the 52 of the record at order 21; construction described in `realization/checks/tools/spancheck/NOTES.md`) |
| 8 | `inputs/cgpt_s58_p21_nf.txt` | (deleted 2026-12-12; 58 stages, more than the 52 of the record at order 21; construction described in `realization/checks/tools/spancheck/NOTES.md`) |

**`realization/checks/tools/spancheck/tests/ws_job4_misc.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 14 | `../../../../analysis/certify18/s18_p11_exact_lob18_k156A.txt` | (deleted 2026-12-12; 18 stages, more than the 17 of the record at order 11) |

**`realization/checks/tools/spancheck/tests/ws_job5_nfbrute.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 7 | `../../../../analysis/certify18/s18_p11_exact_lob18_k156A.txt` | (deleted 2026-12-12; 18 stages, more than the 17 of the record at order 11) |

**`realization/checks/tools/spancheck/tests/ws_job6_cgpt_more.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 7 | `inputs/cgpt_s56_p21_nf.txt` | (deleted 2026-12-12; 56 stages, more than the 52 of the record at order 21; construction described in `realization/checks/tools/spancheck/NOTES.md`) |
| 8 | `inputs/cgpt_s56_p21_nf.txt` | (deleted 2026-12-12; 56 stages, more than the 52 of the record at order 21; construction described in `realization/checks/tools/spancheck/NOTES.md`) |
| 9 | `inputs/cgpt_s62_p22_nf.txt` | (deleted 2026-12-12; 62 stages, more than the 56 of the record at order 22; construction described in `realization/checks/tools/spancheck/NOTES.md`) |
| 10 | `inputs/cgpt_s62_p22_nf.txt` | (deleted 2026-12-12; 62 stages, more than the 56 of the record at order 22; construction described in `realization/checks/tools/spancheck/NOTES.md`) |

**`realization/checks/tools/spancheck/tests/ws_rerun_corrections.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 18 | `../../../../analysis/certify18/s18_p11_exact_lob18_k156A.txt` | (deleted 2026-12-12; 18 stages, more than the 17 of the record at order 11) |
| 38 | `inputs/cgpt_s56_p21_nf.txt` | (deleted 2026-12-12; 56 stages, more than the 52 of the record at order 21; construction described in `realization/checks/tools/spancheck/NOTES.md`) |
| 41 | `inputs/cgpt_s58_p21_nf.txt` | (deleted 2026-12-12; 58 stages, more than the 52 of the record at order 21; construction described in `realization/checks/tools/spancheck/NOTES.md`) |
| 42 | `inputs/cgpt_s58_p21_nf.txt` | (deleted 2026-12-12; 58 stages, more than the 52 of the record at order 21; construction described in `realization/checks/tools/spancheck/NOTES.md`) |
| 43 | `inputs/cgpt_s62_p22_nf.txt` | (deleted 2026-12-12; 62 stages, more than the 56 of the record at order 22; construction described in `realization/checks/tools/spancheck/NOTES.md`) |
| 46 | `inputs/cgpt_s56_p21_nf.txt` | (deleted 2026-12-12; 56 stages, more than the 52 of the record at order 21; construction described in `realization/checks/tools/spancheck/NOTES.md`) |
| 47 | `inputs/cgpt_s62_p22_nf.txt` | (deleted 2026-12-12; 62 stages, more than the 56 of the record at order 22; construction described in `realization/checks/tools/spancheck/NOTES.md`) |

**`realization/erk_dirk_map/profiles.py`**

| line | cited | proposed replacement |
|---|---|---|
| 19 | `one_more/order12_opt/methods/s19_p12_smallcoef.txt` | `search/solutions/s19_p12_realization_smallcoef.txt` |
| 20 | `one_more/order12_opt/methods/s19_p12_balanced.txt` | `search/solutions/s19_p12_realization_balanced.txt` |
| 23 | `one_more/order13_nonlinear/methods/s22_p13_first.txt` | `search/solutions/s22_p13_realization_first.txt` |
| 26 | `one_more/order14_nonlinear2/methods/s25_p14_small.txt` | `search/solutions/s25_p14_realization_small.txt` |
| 27 | `one_more/order14_nonlinear2/methods/s25_p14_first.txt` | `search/solutions/s25_p14_realization_first.txt` |
| 30 | `checks/order15_28/cert_s28_p15.txt` | `search/solutions/s28_p15_realization_first.txt` |
| 32 | `one_more/order16_31/methods/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 36 | `one_more/order17c/methods/s35_p17_first.txt` | `search/solutions/s35_p17_realization_first.txt` |

**`realization/erk_dirk_map/profiles_high.py`**

| line | cited | proposed replacement |
|---|---|---|
| 7 | `moderate/explicit18two/methods/s39_p18_first.txt` | `search/solutions/s39_p18_realization_first.txt` |
| 9 | `moderate/explicit19two/methods/s43_p19_first.txt` | `search/solutions/s43_p19_realization_first.txt` |

**`realization/explicit18_38/profiles38.py`**

| line | cited | proposed replacement |
|---|---|---|
| 9 | `moderate/explicit18two/methods/s39_p18_first.txt` | `search/solutions/s39_p18_realization_first.txt` |

**`realization/explicit18_38/profiles38_b.py`**

| line | cited | proposed replacement |
|---|---|---|
| 9 | `realization/moderate/explicit18two/methods/s39_p18_first.txt` | `search/solutions/s39_p18_realization_first.txt` |

**`realization/explicit18_38/run.jl`**

| line | cited | proposed replacement |
|---|---|---|
| 15 | `../moderate/explicit18two/methods/s39_p18_first.txt` | `search/solutions/s39_p18_realization_first.txt` |

**`realization/explicit18_38/tangent.jl`**

| line | cited | proposed replacement |
|---|---|---|
| 4 | `../moderate/explicit18two/methods/s39_p18_first.txt` | `search/solutions/s39_p18_realization_first.txt` |

**`realization/explicit18_38/test1.jl`**

| line | cited | proposed replacement |
|---|---|---|
| 4 | `../moderate/explicit18two/methods/s39_p18_first.txt` | `search/solutions/s39_p18_realization_first.txt` |

**`realization/explicit18_38/test3.jl`**

| line | cited | proposed replacement |
|---|---|---|
| 2 | `../moderate/explicit18two/methods/s39_p18_first.txt` | `search/solutions/s39_p18_realization_first.txt` |

**`realization/explicit33/follow_u.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 9 | `data/s39_p18_first.txt` | `search/solutions/s39_p18_realization_first.txt` |
| 10 | `tmp/erk33_122_A33u_1d.txt` | `search/solutions/s122_p33_exactA33u_1.txt` |
| 11 | `tmp/erk33_122_A33u_1d.txt` | `search/solutions/s122_p33_exactA33u_1.txt` |

**`realization/explicit34/programs/follow_s.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 7 | `data/s39_p18_first.txt` | `search/solutions/s39_p18_realization_first.txt` |

**`realization/game_search2/diag_lookahead.py`**

| line | cited | proposed replacement |
|---|---|---|
| 4 | `s20_47_a.txt` | `search/solutions/s47_p20_cgpt.txt` |

**`realization/moderate/cert15/decimals.py`**

| line | cited | proposed replacement |
|---|---|---|
| 1 | `enclosures.txt` | (deleted 2026-12-12; 30 stages, more than the 28 of the record at order 15; construction described in `realization/moderate/cert15/NOTES.md`) |

**`realization/moderate/explicit12/auto.cfg`**

| line | cited | proposed replacement |
|---|---|---|
| 1 | `data/s19_p12_smallcoef.txt` | `search/solutions/s19_p12_realization_smallcoef.txt` |
| 2 | `data/s19_p12_smallcoef.txt` | `search/solutions/s19_p12_realization_smallcoef.txt` |
| 3 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 4 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 5 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 6 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 7 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 8 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 9 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 10 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 11 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 12 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 13 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 14 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |

**`realization/moderate/explicit13/auto.cfg`**

| line | cited | proposed replacement |
|---|---|---|
| 1 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 2 | `data/s25_p14_minerr.txt` | `search/solutions/s25_p14_realization_minerr.txt` |
| 3 | `data/s25_p14_minerr.txt` | `search/solutions/s25_p14_realization_minerr.txt` |
| 4 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |

**`realization/moderate/explicit14/first14.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 7 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |

**`realization/moderate/explicit14/second14.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 5 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |

**`realization/moderate/explicit17to21/job8.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 12 | `data/s19_p12_smallcoef.txt` | `search/solutions/s19_p12_realization_smallcoef.txt` |

**`realization/moderate/explicit17to21/post8.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 10 | `data/s19_p12_smallcoef.txt` | `search/solutions/s19_p12_realization_smallcoef.txt` |

**`realization/moderate/explicit17to21/post9.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 10 | `data/s19_p12_smallcoef.txt` | `search/solutions/s19_p12_realization_smallcoef.txt` |

**`realization/moderate/explicit20b/post9.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 10 | `data/s19_p12_smallcoef.txt` | `search/solutions/s19_p12_realization_smallcoef.txt` |

**`realization/moderate/explicit20b/postn.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 9 | `data/s19_p12_smallcoef.txt` | `search/solutions/s19_p12_realization_smallcoef.txt` |

**`realization/moderate/explicit20to22/post9.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 10 | `data/s19_p12_smallcoef.txt` | `search/solutions/s19_p12_realization_smallcoef.txt` |

**`realization/moderate/explicit20to22/postn.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 9 | `data/s19_p12_smallcoef.txt` | `search/solutions/s19_p12_realization_smallcoef.txt` |

**`realization/moderate/explicit32/auto.cfg`**

| line | cited | proposed replacement |
|---|---|---|
| 1 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 2 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 3 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 4 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 5 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 6 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 7 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 8 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 9 | `data/s36_p17_first.txt` | (deleted 2026-12-12; 36 stages, more than the 35 of the record at order 17; construction described in `realization/one_more/order17b/NOTES.md`) |
| 10 | `data/s36_p17_first.txt` | (deleted 2026-12-12; 36 stages, more than the 35 of the record at order 17; construction described in `realization/one_more/order17b/NOTES.md`) |
| 11 | `data/s36_p17_first.txt` | (deleted 2026-12-12; 36 stages, more than the 35 of the record at order 17; construction described in `realization/one_more/order17b/NOTES.md`) |
| 12 | `data/s36_p17_first.txt` | (deleted 2026-12-12; 36 stages, more than the 35 of the record at order 17; construction described in `realization/one_more/order17b/NOTES.md`) |

**`realization/moderate/explicit32/post32.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 3 | `data/s36_p17_first.txt` | (deleted 2026-12-12; 36 stages, more than the 35 of the record at order 17; construction described in `realization/one_more/order17b/NOTES.md`) |

**`realization/moderate/explicit8/runsk3.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 4 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 5 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 6 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 7 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 8 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 9 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 10 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 11 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 12 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 13 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 14 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 15 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 16 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 17 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 18 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 19 | `data/s19_p12_smallcoef.txt` | `search/solutions/s19_p12_realization_smallcoef.txt` |
| 20 | `data/s25_p14_minerr.txt` | `search/solutions/s25_p14_realization_minerr.txt` |
| 21 | `data/s25_p14_minerr.txt` | `search/solutions/s25_p14_realization_minerr.txt` |
| 22 | `data/s25_p14_minerr.txt` | `search/solutions/s25_p14_realization_minerr.txt` |
| 23 | `data/s25_p14_minerr.txt` | `search/solutions/s25_p14_realization_minerr.txt` |

**`realization/moderate/explicit9/post7.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 3 | `data/s19_p12_smallcoef.txt` | `search/solutions/s19_p12_realization_smallcoef.txt` |

**`realization/moderate/explicit9/runD.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 4 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 5 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 6 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 7 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 8 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 9 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |

**`realization/moderate/explicit9/runF.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 4 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 5 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 6 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 7 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 8 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 9 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 10 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 11 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 12 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 13 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 14 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 15 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 16 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 17 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 18 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 19 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 20 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 21 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |

**`realization/moderate/explicit9/runH.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 4 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 5 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 6 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 7 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 8 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |

**`realization/moderate/explicit9/runI.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 4 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 5 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 6 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 7 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 8 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 9 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 10 | `data/s25_p14_minerr.txt` | `search/solutions/s25_p14_realization_minerr.txt` |

**`realization/moderate/explicit9/runsk3.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 4 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 5 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 6 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 7 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 8 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 9 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 10 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 11 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 12 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 13 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 14 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 15 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 16 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 17 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 18 | `data/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` |
| 19 | `data/s19_p12_smallcoef.txt` | `search/solutions/s19_p12_realization_smallcoef.txt` |
| 20 | `data/s25_p14_minerr.txt` | `search/solutions/s25_p14_realization_minerr.txt` |
| 21 | `data/s25_p14_minerr.txt` | `search/solutions/s25_p14_realization_minerr.txt` |
| 22 | `data/s25_p14_minerr.txt` | `search/solutions/s25_p14_realization_minerr.txt` |
| 23 | `data/s25_p14_minerr.txt` | `search/solutions/s25_p14_realization_minerr.txt` |

**`realization/one_more/order15_27c/test_linwords.py`**

| line | cited | proposed replacement |
|---|---|---|
| 24 | `order13_14_opt/methods/s25_p14_minerr.txt` | `search/solutions/s25_p14_realization_minerr.txt` |

**`realization/order11/test_methods.py`**

| line | cited | proposed replacement |
|---|---|---|
| 74 | `analysis/certify18/s18_p11_exact_lob18_k156A.txt` | (deleted 2026-12-12; 18 stages, more than the 17 of the record at order 11) |
| 80 | `data/zhang16_order10_A1.txt` | (deleted 2026-12-12; 16 stages, more than the 15 of the record at order 10; construction described in `data/README.md`) |
| 80 | `search/solutions/s20_p11_rad20_k10_hp130.txt` | (deleted 2026-12-12; 20 stages, more than the 17 of the record at order 11; source: `analysis/certify_p11/refine_G.py`) |
| 80 | `search/solutions/s21_p11_rad21_k23_hp130.txt` | (deleted 2026-12-12; 21 stages, more than the 17 of the record at order 11; source: `analysis/certify_p11/refine_G.py`) |

**`realization/order9/test_methods.py`**

| line | cited | proposed replacement |
|---|---|---|
| 98 | `data/zhang16_order10_A1.txt` | (deleted 2026-12-12; 16 stages, more than the 15 of the record at order 10; construction described in `data/README.md`) |

**`realization/parallel/high_order/survey.py`**

| line | cited | proposed replacement |
|---|---|---|
| 18 | `realization/moderate/cert15/erk15_30_cert.txt` | (deleted 2026-12-12; 30 stages, more than the 28 of the record at order 15; construction described in `realization/moderate/cert15/NOTES.md`) |

**`realization/quadratic/construct/ranks_numeric.py`**

| line | cited | proposed replacement |
|---|---|---|
| 31 | `s13_p9_reduced_seed2_57.txt` | `search/solutions/s13_p9_reduced_seed2_57_mp150.txt` |
| 31 | `s18_p11_exact_lob18_k156A.txt` | analysis/certify18/s18_p11_exact_lob18_k156A.txt -> (deleted 2026-12-12; 18 stages, more than the 17 of the record at order 11); search/solutions/s18_p11_exact_lob18_k156A.txt -> (deleted 2026-12-12; 18 stages, more than the 17 of the record at order 11; source: `analysis/certify18/verify18.py`) (ambiguous) |
| 31 | `s20_p11_nsgeo_rad20_k10.txt` | (deleted 2026-12-12; 20 stages, more than the 17 of the record at order 11; source: `search/designs_hi.py`) |

**`realization/real_certificates/batch1.sh`**

| line | cited | proposed replacement |
|---|---|---|
| 8 | `methods/s19_p12_small.txt` | `search/solutions/s19_p12_realization_small.txt` |
| 10 | `methods/s25_p14_small.txt` | `search/solutions/s25_p14_realization_small.txt` |

### 7.2 Folders that become empty, cited as folders (58 citations)

| file | line | cited folder | proposed replacement |
|---|---|---|---|
| `FINDINGS.md` | 660 | `realization/moderate/explicit2/methods` | `search/solutions/` (the kept copies are listed in Section 3) |
| `FINDINGS.md` | 666 | `realization/one_more/order12_nonlinear/methods` | `search/solutions/` (the kept copies are listed in Section 3) |
| `FINDINGS.md` | 684 | `realization/one_more/order12_opt/methods` | `search/solutions/` (the kept copies are listed in Section 3) |
| `FINDINGS.md` | 691 | `realization/one_more/order14_nonlinear2/methods` | `search/solutions/` (the kept copies are listed in Section 3) |
| `FINDINGS.md` | 698 | `realization/dirk/order16/methods` | `search/solutions/` (the kept copies are listed in Section 3) |
| `FINDINGS.md` | 707 | `realization/one_more/order13_14_opt/methods` | `search/solutions/` (the kept copies are listed in Section 3) |
| `FINDINGS.md` | 770 | `realization/moderate/explicit4/methods` | `search/solutions/` (the kept copies are listed in Section 3) |
| `FINDINGS.md` | 863 | `realization/one_more/order17c/methods` | `search/solutions/` (the kept copies are listed in Section 3) |
| `FINDINGS.md` | 869 | `realization/moderate/explicit8/methods` | `search/solutions/` (the kept copies are listed in Section 3) |
| `README.md` | 63 | `realization/one_more/order12_opt/methods` | `search/solutions/` (the kept copies are listed in Section 3) |
| `README.md` | 63 | `realization/one_more/order12_nonlinear/methods` | `search/solutions/` (the kept copies are listed in Section 3) |
| `README.md` | 64 | `realization/one_more/order13_nonlinear/methods` | `search/solutions/` (the kept copies are listed in Section 3) |
| `README.md` | 64 | `realization/one_more/order14_nonlinear2/methods` | `search/solutions/` (the kept copies are listed in Section 3) |
| `README.md` | 64 | `realization/one_more/order13_14_opt/methods` | `search/solutions/` (the kept copies are listed in Section 3) |
| `README.md` | 66 | `realization/one_more/order16_31/methods` | `search/solutions/` (the kept copies are listed in Section 3) |
| `README.md` | 67 | `realization/one_more/order17c/methods` | `search/solutions/` (the kept copies are listed in Section 3) |
| `README.md` | 67 | `realization/moderate/explicit18two/methods` | `search/solutions/` (the kept copies are listed in Section 3) |
| `README.md` | 67 | `realization/moderate/explicit19two/methods` | `search/solutions/` (the kept copies are listed in Section 3) |
| `README.md` | 68 | `realization/moderate/explicit13/methods` | `search/solutions/` (the kept copies are listed in Section 3) |
| `README.md` | 68 | `realization/moderate/explicit12/methods` | `search/solutions/` (the kept copies are listed in Section 3) |
| `README.md` | 69 | `realization/dirk/order15/methods` | `search/solutions/` (the kept copies are listed in Section 3) |
| `THIRD_PARTY.md` | 18 | `realization/moderate/explicit2/methods` | `search/solutions/` (the kept copies are listed in Section 3) |
| `THIRD_PARTY.md` | 20 | `realization/moderate/explicit3/methods` | `search/solutions/` (the kept copies are listed in Section 3) |
| `THIRD_PARTY.md` | 21 | `realization/moderate/explicit20to22/methods` | `search/solutions/` (the kept copies are listed in Section 3) |
| `cgpt/certify-17-20-23/visible17.py` | 6 | `realization/one_more/order17c/methods` | `search/solutions/` (the kept copies are listed in Section 3) |
| `cgpt/certify-26-27/README.md` | 10 | `realization/moderate/explicit8/methods` | `search/solutions/` (the kept copies are listed in Section 3) |
| `cgpt/certify-26-27/build.py` | 54 | `realization/moderate/explicit8/methods` | `search/solutions/` (the kept copies are listed in Section 3) |
| `cgpt/exact33-34/correct.py` | 12 | `realization/diag32/methods` | `search/solutions/` (the kept copies are listed in Section 3) |
| `cgpt/order14-24/interior/end_checks/flag_cubic.py` | 105 | `realization/one_more/order13_14_opt/methods` | `search/solutions/` (the kept copies are listed in Section 3) |
| `cgpt/order14-24/interior/stored.py` | 98 | `realization/one_more/order13_14_opt/methods` | `search/solutions/` (the kept copies are listed in Section 3) |
| `cgpt/order14-24/tableaux.py` | 152 | `order13_14_opt/methods` | `search/solutions/` (the kept copies are listed in Section 3) |
| `cgpt/order16-proof-check/check.py` | 98 | `realization/one_more/order12_opt/methods` | `search/solutions/` (the kept copies are listed in Section 3) |
| `realization/checks/cgpt_records28_32_a/CHECK.md` | 14 | `cgpt/certify-records-28-32/tableaux` | `search/solutions/` (the kept copies are listed in Section 3) |
| `realization/checks/cgpt_records28_32_a/code/files_check.py` | 20 | `cgpt/certify-records-28-32/tableaux` | `search/solutions/` (the kept copies are listed in Section 3) |
| `realization/checks/cgpt_records28_32_a/code/trees_all.sh` | 4 | `R/cgpt/certify-records-28-32/tableaux` | `search/solutions/` (the kept copies are listed in Section 3) |
| `realization/checks/cgpt_records28_32_b/CHECK.md` | 9 | `cgpt/certify-records-28-32/tableaux` | `search/solutions/` (the kept copies are listed in Section 3) |
| `realization/checks/cgpt_records28_32_b/NOTES.md` | 13 | `cgpt/certify-records-28-32/tableaux` | `search/solutions/` (the kept copies are listed in Section 3) |
| `realization/checks/cgpt_records28_32_b/compare_archive.py` | 10 | `cgpt/certify-records-28-32/tableaux` | `search/solutions/` (the kept copies are listed in Section 3) |
| `realization/checks/explicit33_a/CHECK.md` | 6 | `../../explicit33/methods` | `search/solutions/` (the kept copies are listed in Section 3) |
| `realization/checks/order14_24_a/numctl.py` | 12 | `(absolute path to the project)/realization/one_more/order13_14_opt/methods` | `search/solutions/` (the kept copies are listed in Section 3) |
| `realization/checks/order17_32a/CHECK.md` | 115 | `realization/one_more/order17c/methods` | `search/solutions/` (the kept copies are listed in Section 3) |
| `realization/checks/order17_exact/CHECK.md` | 9 | `one_more/order17c/methods` | `search/solutions/` (the kept copies are listed in Section 3) |
| `realization/checks/order17_exact/CHECK.md` | 155 | `../../one_more/order17c/methods` | `search/solutions/` (the kept copies are listed in Section 3) |
| `realization/checks/order17_exact/PROOF.md` | 6 | `realization/one_more/order17c/methods` | `search/solutions/` (the kept copies are listed in Section 3) |
| `realization/checks/orders26_27_exact/PROOF.md` | 13 | `realization/moderate/explicit8/methods` | `search/solutions/` (the kept copies are listed in Section 3) |
| `realization/explicit34/NOTES.md` | 270 | `../checks/explicit34_b/methods` | `search/solutions/` (the kept copies are listed in Section 3) |
| `realization/moderate/explicit14/NOTES.md` | 14 | `../../one_more/order17c/methods` | `search/solutions/` (the kept copies are listed in Section 3) |
| `realization/moderate/explicit14/NOTES.md` | 15 | `../../one_more/order17b/methods` | `search/solutions/` (the kept copies are listed in Section 3) |
| `realization/moderate/explicit20b/post8j.sh` | 10 | `data/seeds9` | `search/solutions/` (the kept copies are listed in Section 3) |
| `realization/moderate/explicit20b/tquad.py` | 5 | `data/seeds9` | `search/solutions/` (the kept copies are listed in Section 3) |
| `realization/moderate/explicit20to22/NOTES.md` | 115 | `data/seeds9` | `search/solutions/` (the kept copies are listed in Section 3) |
| `realization/moderate/explicit20to22/post8j.sh` | 10 | `data/seeds9` | `search/solutions/` (the kept copies are listed in Section 3) |
| `realization/moderate/explicit20to22/tquad.py` | 5 | `data/seeds9` | `search/solutions/` (the kept copies are listed in Section 3) |
| `realization/one_more/order14_24_branches/cgpt_copy/tableaux.py` | 152 | `order13_14_opt/methods` | `search/solutions/` (the kept copies are listed in Section 3) |
| `realization/parallel/high_order/survey.py` | 20 | `realization/explicit33/methods` | `search/solutions/` (the kept copies are listed in Section 3) |
| `realization/parallel/high_order/survey.py` | 21 | `realization/diag32/methods` | `search/solutions/` (the kept copies are listed in Section 3) |
| `realization/prompts/chatgpt_2026-12-09_order14_24.md` | 1 | `realization/one_more/order13_14_opt/methods` | `search/solutions/` (the kept copies are listed in Section 3) |
| `realization/strategy_review/NEW_APPROACHES.md` | 183 | `realization/dirk/order16/methods` | `search/solutions/` (the kept copies are listed in Section 3) |

### 7.3 Logs, job lists and generated outputs (`.txt`): no edit proposed

These record finished runs (process lists, job lists of finished checks, generated surveys, the history dump). 389 lines in 27 files:

- `analysis/cs_conjecture/jobs1.txt` (4)
- `analysis/cs_conjecture/jobs2.txt` (4)
- `figures/structure/final/survey.txt` (85)
- `realization/checks/cgpt_records28_32_a/logs/files_read.txt` (16)
- `realization/checks/cgpt_reduced33_38_a/logs/workstation/status_b2.txt` (9)
- `realization/checks/explicit33_a/jobs14.txt` (1)
- `realization/checks/explicit33_a/jobs14b.txt` (1)
- `realization/checks/explicit33_a/jobs15.txt` (1)
- `realization/checks/explicit33_a/jobs15b.txt` (9)
- `realization/checks/explicit33_a/jobs15c.txt` (1)
- `realization/checks/explicit33_a/jobs16.txt` (1)
- `realization/checks/explicit33_a/jobs16b.txt` (5)
- `realization/checks/explicit33_a/jobs16c.txt` (3)
- `realization/checks/explicit33_a/jobs16d.txt` (1)
- `realization/checks/explicit33_a/jobs17.txt` (1)
- `realization/checks/explicit33_a/jobs17b.txt` (4)
- `realization/checks/explicit33_a/jobs17c.txt` (2)
- `realization/checks/explicit33_a/jobs17d.txt` (1)
- `realization/checks/history_a/items_dump.txt` (80)
- `realization/checks/history_a/items_dump2.txt` (66)
- `realization/checks/zhang_review_b/logs/negctrl_s19_small_a10_3_plus1e-20.txt` (1)
- `realization/checks/zhang_review_b/logs/negctrl_s19_small_a10_3_plus1e-3.txt` (1)
- `realization/end_profiles/list.txt` (18)
- `realization/explicit33/logs/pids_workstation.txt` (27)
- `realization/moderate/explicit2/logs/pids.txt` (27)
- `realization/parallel/high_order/records.txt` (19)
- `realization/recipe_enum/logs/pids_workstation.txt` (1)

## 8. Done 2026-12-12 (phase 2, finished 2026-12-12 08:55 +03)

Labels as above. Phase 2 applied Sections 2-7 with the user's decisions of 2026-12-12 (F1-F5, F11, F12 as proposed; F6 delete; F7 applied after the supervisor released it when the order-39/40 checks had finished; F8 delete and repoint; F9 delete and fix current-state documents; F10 left alone; every citation edited except raw program output).

**Rescan.** The scan of Section 0.3 was rerun on the tree after commits `1986eb4` and `f80dcca` (before any change): the parsed tableaux, groups (`table` output), the actions of all 505 rows (path, action, target, size, tracked state, md5) and the 1815 citation lines of Section 7 and the 58 folder citations of 7.2 were identical to the plan [X]. Sections 1-7 above therefore needed no update. Two commits of other sessions (`421d44f`, order-39/40 records; `a4ff536`) landed during phase 2; they added no citation of a removed or moved file (rechecked at the end).

**Deleted.** 345 files, 110.9 MB: 229 tracked (61.4 MB) and 116 untracked (49.6 MB, gone for good). Of these 215 non-record methods, 124 copies of a kept method (including `realization/moderate/explicit20b/methods/s20_47_a.txt`, F7) and the 6 scratch points of F5. In addition three tracked files of `search/solutions/` were overwritten by their more accurate copies (path kept): `s19_p12_realization_first.txt`, `s19_p12_realization_small.txt` (by the `cert_*` files), `s25_p14_realization_small.txt` (by `small240.txt`, F2). Empty folders left by the deletions were not removed (git does not track them).

**Moved** (32 files: 25 tracked, 7 untracked) with `mv`; `git status` shows the tracked ones as deleted plus new untracked files:

| old path | new path | T/U |
|---|---|---|
| `realization/certify30/data/out30/tableau.txt` | `search/solutions/s100_p30_certify30.txt` | T |
| `realization/checks/one_more_order12_nonlinear/cert_s19_p12_first.txt` | `search/solutions/s19_p12_realization_first.txt` | T |
| `realization/one_more/order12_opt/tmp/try1.txt` | `search/solutions/s19_p12_realization_opt_try1.txt` | U |
| `realization/checks/one_more_order12_nonlinear/cert_s19_p12_small.txt` | `search/solutions/s19_p12_realization_small.txt` | T |
| `realization/one_more/order14_nonlinear2/methods/s25_p14_first.txt` | `search/solutions/s25_p14_realization_first.txt` | T |
| `realization/one_more/order13_14_opt/methods/s25_p14_medium.txt` | `search/solutions/s25_p14_realization_medium.txt` | T |
| `realization/one_more/order13_14_opt/methods/s25_p14_minerr.txt` | `search/solutions/s25_p14_realization_minerr.txt` | T |
| `realization/checks/order14_nonlinear/tmp/small240.txt` | `search/solutions/s25_p14_realization_small.txt` | U |
| `realization/one_more/order13_14_opt/methods/s25_p14_smallcoef.txt` | `search/solutions/s25_p14_realization_smallcoef.txt` | T |
| `realization/one_more/order14_nonlinear2/methods/s25_p14_smaller.txt` | `search/solutions/s25_p14_realization_smaller.txt` | T |
| `realization/checks/order15_28/cert_s28_p15.txt` | `search/solutions/s28_p15_realization_first.txt` | T |
| `realization/one_more/order16_31/methods/s31_p16_first.txt` | `search/solutions/s31_p16_realization_first.txt` | T |
| `realization/checks/order17_exact/tmp/s35_a_300.txt` | `search/solutions/s35_p17_realization_a.txt` | U |
| `realization/checks/order17_exact/tmp/s35_b_300.txt` | `search/solutions/s35_p17_realization_b.txt` | U |
| `realization/checks/order17_exact/tmp/s35_c_300.txt` | `search/solutions/s35_p17_realization_c.txt` | U |
| `realization/checks/order17_exact/tmp/s35_first_300.txt` | `search/solutions/s35_p17_realization_first.txt` | U |
| `realization/moderate/explicit18two/methods/s39_p18_first.txt` | `search/solutions/s39_p18_realization_first.txt` | T |
| `realization/moderate/explicit19two/methods/s43_p19_first.txt` | `search/solutions/s43_p19_realization_first.txt` | T |
| `cgpt/certify-17-20-23/s47-p20.txt` | `search/solutions/s47_p20_cgpt.txt` | T |
| `cgpt/priority-work/s52-p21.txt` | `search/solutions/s52_p21_cgpt.txt` | T |
| `realization/moderate/explicit20to22/methods/s21_52_a.txt` | `search/solutions/s52_p21_realization_a.txt` | T |
| `realization/moderate/explicit20to22/methods/s21_52_b.txt` | `search/solutions/s52_p21_realization_b.txt` | T |
| `cgpt/priority-work/s56-p22.txt` | `search/solutions/s56_p22_cgpt.txt` | T |
| `realization/moderate/explicit20to22/methods/s22_56_a.txt` | `search/solutions/s56_p22_realization_a.txt` | T |
| `realization/moderate/explicit20to22/tmp/methods_ws/s22_56_d1_1.txt` | `search/solutions/s56_p22_realization_d1_1.txt` | U |
| `cgpt/certify-17-20-23/s60-p23.txt` | `search/solutions/s60_p23_cgpt.txt` | T |
| `cgpt/certify-24/s65-p24.txt` | `search/solutions/s65_p24_cgpt.txt` | T |
| `cgpt/certify-24/s71-p25.txt` | `search/solutions/s71_p25_cgpt.txt` | T |
| `cgpt/certify-26-27/s76-p26.txt` | `search/solutions/s76_p26_cgpt.txt` | T |
| `cgpt/certify-26-27/s83-p27.txt` | `search/solutions/s83_p27_cgpt.txt` | T |
| `realization/certify29/data/out29/tableau.txt` | `search/solutions/s94_p29_certify29_c29.txt` | T |
| `realization/certify29/data/out29s/tableau.txt` | `search/solutions/s94_p29_certify29_c29s.txt` | T |

**Headers.** Added (F3, F11): the four `s35_p17_realization_*.txt` (source `b17.py`, the 110-digit predecessor, its largest difference: first 2.2e-99, a 1.2e-97, b 5.9e-101, c 1.2e-101 absolute; 1.3e-107, 1.5e-107, 1.8e-109, 2.9e-108 divided by max(1,|entry|) [N, 350 digits]) and the four ChatGPT exports `s65_p24_cgpt.txt`, `s71_p25_cgpt.txt`, `s76_p26_cgpt.txt`, `s83_p27_cgpt.txt` (source folder, accuracy and distance quoted from its README [Q], existence proof folder). Not in the plan: the header lines with the construction parameters of the deleted 100-115-digit predecessors were copied into the kept files `s19_p12_realization_first.txt`, `s19_p12_realization_small.txt`, `s25_p14_realization_small.txt`, `s28_p15_realization_first.txt` and (lines 2-3, the positions read by `cgpt/certify-17-20-23/visible17.py`) the four `s35_p17_realization_*.txt`, so that no parameter information is lost; a header line says where they come from. The headers of the deleted numerical predecessors of the exact exports at orders 20-34 (build parameters) are only in git history.

**Citations edited.** 296 files: 136 `.md`, 68 `.py`, 69 `.sh`, 4 `.jl`, 3 `.cfg`, 14 job lists (`.txt`: `realization/checks/explicit33_a/jobs*.txt`, `realization/end_profiles/list.txt`, `realization/parallel/high_order/records.txt`), plus the headers of 12 files in `search/solutions/`. Rules used:
- moved file or deleted copy: path replaced by the kept copy's path; in prose the repository path, in commands and code a path relative to the same base (or, for scripts that `cd` into a workstation folder with a flat `methods/` or `data/` copy, only the file name in that folder);
- deleted copy cited where the sentence describes the deleted numerical file itself (its digits, its distance to the exact method, a hash, "the stored numerical method"): path kept and "(removed 2026-12-12; kept copy `...`; see realization/cleanup/METHODS.md)" appended; hashes of files that got a header now name the old file "(moved ... with a header added)";
- deleted non-record method: path kept and "(removed 2026-12-12; see realization/cleanup/METHODS.md)" appended; in code a trailing comment (or a comment line before a continued command, a heredoc or a job-list block), so a rerun fails with a missing file instead of using another one; outputs written by a script (export, `tmp/`, `$out/`, `$dir/`, `data/outNN/tableau.txt` of `certify28`-`30`) were not changed;
- current-state documents: `README.md` (the 18-stage order-11 sentence removed; the list of coefficient files now points to `search/solutions/`), `stage_bounds.md` ("are in" -> "were in" for the BUILD methods), `THIRD_PARTY.md`, `data/README.md`, folder READMEs.
- globs over emptied folders were replaced by explicit lists of the kept files in the old order (`realization/moderate/explicit20b`, `explicit20to22`: `tquad.py`, `post8j.sh`; `cgpt/order14-24/tableaux.py`, `interior/stored.py`, `interior/end_checks/flag_cubic.py`, `realization/one_more/order14_24_branches/cgpt_copy/tableaux.py`) or annotated (`analysis/construct19/gammas.py`: the glob now matches nothing); `realization/parallel/high_order/survey.py` already includes `search/solutions/*.txt`.

**Not edited.** `figures/structure/rkstruct.py`, `figures/structure/final/common.py` (20 method paths each, several now removed or moved) and `figures/structure/final/survey.txt`: the folder is excluded from this task; the figure scripts fail on a rerun until their lists are updated. Raw output (Section 7.3 logs, pid lists, `items_dump*.txt`, `survey.txt`, `files_read.txt`, `status_b2.txt`). Job lists whose entries name removed methods were left unchanged (a comment line would be run as a job): `analysis/cs_conjecture/jobs1.txt` (lines 37-40), `jobs2.txt` (35-38), `realization/checks/explicit33_a/jobs17.txt` (line 1), `jobs17b.txt` (line 1), `realization/end_profiles/list.txt` (line 24). Writeup, literature, external, prompts: untouched. Names of methods without a path (`s20_47_a`, `erk24_65_a` as labels) were left.

**Scripts whose reproduction may now differ (F8)** [H unless stated; none was rerun]:
- `cgpt/order33`-`38/run.sh`, `cgpt/reduced33-38/run.sh`, `realization/checks/cgpt_orders33_37_a/code/reflection.py`, `realization/checks/cgpt_reduced33_38_a/code/batch2.sh`: the order-14 seed is now the 240-digit `search/solutions/s25_p14_realization_small.txt` (with a 5-line header) instead of the 110-digit `cert_s25_p14_small.txt`; the `cmp` with the stored record tableaux may fail; the `cmp` with the removed dense non-record tableaux (orders 34-38, line 17-18) fails.
- `cgpt/certify-24/run.sh`, `cgpt/certify-26-27/run.sh`, `cgpt/certify-17-20-23` (`export20.py`, `export23.py`), `cgpt/priority-work/export21.py`, `export22.py`: they still write the exports into their own folders (outputs not repointed); the stored copies are in `search/solutions/`, and four of them got a header, so `realization/checks/orders24_25_exact/run.sh` and `orders26_27_exact/run.sh` (which now copy the stored files from `search/solutions/` into `before/`) will report a byte difference; `orders20_23_exact/run.sh` (s47, s60: no header change; also `rm` -> `rm -f` because the files are no longer in the cgpt folder) should still match.
- Comparisons with the deleted numerical predecessors now compare the exact export with itself or with another export: `cgpt/certify-24/build.py`, `cgpt/certify-26-27/build.py`, `export20.py`, `export23.py` (ref), `realization/checks/orders20_23_exact/run.sh` + `second20.py`/`second23.py`, `orders24_25_exact/run.sh`, `orders26_27_exact/run.sh` (STORED argument), `cgpt/exact33-34/seed20.py` (both arguments of `second20.py` are now the same file; not tested whether `second20.py` accepts that), `realization/certify29/run.sh`, `certify30/run.sh` (`CERT_COMPARE`), `realization/certify28/run.sh` (`CERT_COMPARE` names a removed file: fails), `realization/checks/certify28_a/cert_runs.sh`, `certify28_b/pipeline2.sh` (same), `certify29_b/compare29.py`, `opening_nodes.py`, `certify30_a/run.sh`, `trees_own.py` docstring, `certify30_b/after.sh`, `compare30.py`, `cgpt_exact33_34_a/code/files_check.py`, `trees_all.sh` (archive branch), `cgpt_exact33_34_b/compare_archive.py`, `cgpt_records28_32_a/code/files_check.py`, `trees_all.sh`, `regen.sh`, `cgpt_records28_32_b/compare_archive.py`, `end_profiles_b/run_core19.sh` (the 310-digit order-20 test now runs on the 85-digit export).
- Constructions that read a numerical archive as start or opening now read the exact export: `cgpt/exact33-34/correct.py` and `run.sh` (`open.py`), `cgpt/certify-records-28-32/run.sh` and `recover32.py`; `cgpt/certify-17-20-23/visible17.py`, `table17.py` read the 300-digit order-17 files (parameter lines kept at lines 2-3; distances printed by `table17.py` change).
- Scripts run in workstation folders now name the new file names in their local `methods/`/`data/` copies, which must be refreshed before a rerun: `realization/checks/end_profiles_a/run/q*.sh`, `explicit33_a/jobs*.txt`, `explicit33_b/run_rest19.sh`, `run_rest20.sh`, `game_search2_b/run_ends.sh`, `real_certificates_b/batch_full.sh`, `realization/real_certificates/batch1.sh`, `realization/game_search2/run_plays.sh`, `realization/explicit33/follow_u.sh`, `realization/explicit34/programs/follow_s.sh`.
- Fail on a rerun because they read removed non-record methods (commented): `cgpt/order21`, `order21_56`, `order22`, `order22_60`, `order23` `construct.py` (comparison with the saved tableau), `cgpt/order24/check_tableau.py`, `cgpt/order18-34/check.py` (entries 28, 30, 31), `cgpt/order31/construct.py`, `cgpt/certify-order15-join.py`, `cgpt/construct-order15-29.py`, `realization/checks/cert15/run15.py`, `other15.py`, `check_methods.py`, `connections.py`, `growth/test_stored.py`, `order11/realizations.py`, `short_proofs_check.py`, `order9/methods.py`, `realization/order9/test_methods.py`, `realization/order11/test_methods.py`, `realization/cat10_theory/verify_lemmas.py`, `realization/quadratic/construct/ranks_numeric.py`, `realization/parallel/high_order/survey.py` (one pattern), `analysis/construct19/open_deg.py`, `open_sym.py`, `realization/checks/end_profiles_a/run/q*.sh`, `end_profiles_b/run_core20.sh`, `run_stage3.sh`, `game_search2_b/run_ends.sh`, `recipe_enum_b/batch1.sh`, `batch2.sh`, `batch4.sh`, `batch6.sh`, `order17_32b/run_ends.sh`, `realization/moderate/explicit32/auto.cfg` (W33a-Y32b), `post32.sh`; not rerunnable (F6): `realization/checks/tools/spancheck/tests/ws_job2_cgpt21.sh`, `ws_job6_cgpt_more.sh`, the cgpt lines of `ws_rerun_corrections.sh`, `convert/make_inputs.sh`; `ws_job4_misc.sh`, `ws_job5_nfbrute.sh` (the exact 18-stage order-11 file).

**Checks run** (laptop, each under 15 s): every edited `.py` file parses (`ast.parse`, used instead of `py_compile` to avoid writing `__pycache__` into the tree); `bash -n` passes for every edited `.sh`; the four edited `.jl` files parse (`Meta.parseall`); a final scan for the file names of all 377 removed or moved files in `.md`, scripts and the edited job lists finds only the intended cases listed above (outputs, comments, job lists, `figures/structure/`) [X]. Order-condition residuals of moved files with 60-digit arithmetic over all rooted trees [N]: `s19_p12_realization_first.txt` through order 12 (7813 trees) 1.4e-58, order 13 4.9e-5 (negative control); `s25_p14_realization_small.txt` through 11: 2.6e-58; `s19_p12_realization_opt_try1.txt` through 9: 2.4e-61; `s28_p15_realization_first.txt`, `s35_p17_realization_a.txt` through 8: 6.3e-55, 1.1e-54; `s47_p20_cgpt.txt`, `s65_p24_cgpt.txt`, `s56_p22_realization_d1_1.txt` through 7: 1.7e-52, 9.4e-52, 1.9e-58 (the files read correctly with the new headers). SHA-1 of `search/solutions/s47_p20_cgpt.txt` equals the one recorded in `realization/checks/orders20_23_exact/CHECK.md` (a546b4534052) [X].

Files of other sessions edited (untracked, citation edits only): `realization/explicit18_38/` (NOTES.md, 2 .py, 4 .jl), `analysis/construct19/open_deg.py`, `gammas.py`, `realization/checks/order14_24_a/numctl.py`, `realization/one_more/order15_27c/` (NOTES.md, test_linwords.py), `realization/moderate/explicit14/` (NOTES.md, first14.sh, second14.sh), several `realization/moderate/explicit9`, `explicit20b`, `explicit20to22` run scripts, `cgpt/order14-24/`, `cgpt/order16-end/check.py`, `cgpt/priority-work/README.md`, `order22-and-IIbeta.md`.
