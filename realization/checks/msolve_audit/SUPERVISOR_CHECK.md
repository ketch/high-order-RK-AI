# Supervisor's check of the audit (2026-12-09)

The one statement the audit found wrong is the A1 / Ia-F2 system of `one_more/order14_proof4` (AUDIT.md, Section 3). Rerun on the
workstation (copies of `~/rk_o14proof4/tmp/aa_A1_fIa_F2_{noK,any}_1073741827.{ms,sing}`), single thread:

| system | program | result | time, peak memory |
|---|---|---|---|
| `aa_A1_fIa_F2_noK_1073741827.ms` | msolve from current source (f5216f9), `-t 1 -P 1` | dimension 0, degree 42 [M] | 8 s, 52 MB |
| `aa_A1_fIa_F2_any_1073741827.ms` | same | dimension 0, degree 42 [M] | 33 s, 107 MB |
| `aa_A1_fIa_F2_noK_1073741827.sing` | Singular 4.4.1, `std` in `dp` | `dim 0 vdim 42`, 119 basis elements [M] | 193 s |

Singular reads large integers correctly, so it is independent of the msolve defect; it agrees with the fixed msolve (degree 42 and the
119-element basis size of AUDIT.md). This agrees with the 42 solutions of [N3] cited in `order14_proof4/NOTES.md`.
Also checked: no IP address, account name or home path in the files of this folder.
