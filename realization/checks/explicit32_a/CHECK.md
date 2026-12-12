# Supervisor's check of the order-32 methods (2026-12-10)

Files: `realization/moderate/explicit32/methods/erk32_118_a.txt`, `erk32_118_b.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) (copies of the committed files, md5 checked).
Programs: `realization/checks/tools/forest_random.py FILE 118 33 23 110` (seed 23; the search agent used 11) and
`series_456.py` = `realization/checks/tools/series_test_own.py` with the random systems 4, 5, 6 instead of 1, 2, 3.

| method | trees through order 32 (largest relative defect) | order 33 | series, three systems, through order 32 | order 33 |
|---|---|---|---|---|
| a | 2.2e-73 | 2.6e-14 | 3.8e-49, 2.6e-46, 3.6e-47 | 7.2e4, 2.3e4, 2.8e4 |
| b | 3.2e-72 | 3.5e-15 | 2.1e-47, 1.4e-44, 2.9e-45 | 6.4e4, 1.8e4, 6.1e3 |

Logs in this folder. Verdict: both methods have classical order 32 to the accuracy of the stored digits [N], not 33.
