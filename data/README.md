# Methods by other authors

Sources of the files in this folder:

- `moenius13_order9_tower.json`, `moenius13_order9_16_embeddings.json`, `khashin13_order9_refined_S1.txt`: ancillary files of M. Moenius, doi:10.5281/zenodo.23874041 (CC BY 4.0). The last one is Khashin's 13-stage method of order 9, refined by Moenius.
- `stepanov15_order10.txt`: M. Stepanov, doi:10.5281/zenodo.15429897 (CC0).
- `rk79_F4_order7.txt`: the 9-stage method of order 7 with rational coefficients named F4 in https://github.com/Shonanu/rk79-structure (Mo Qing, doi:10.5281/zenodo.25160936), commit ef605e6a, `examples/tableaux.json`, converted to the `a i j` / `b i` layout with values unchanged; Apache License 2.0, whose text is in `rk79_F4_LICENSE.txt`.

**Not included:** `zhang16_order10_A1.txt` and `zhang16_order10_A2.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md), the two 16-stage methods of order 10 printed in Appendices A.1 and A.2 of D. K. Zhang's thesis (arXiv:1911.00318), because the thesis has no license that allows redistribution. They were used only as test cases.
These scripts read them and stop with "file not found" without them:
`analysis/mp_type.py` and `analysis/stepanov_structure.py` (only for Zhang's methods), the jobs `zhang16_*` in `analysis/cs_conjecture/`, `realization/order9/test_methods.py`, `realization/order11/test_methods.py`, and in `realization/checks/`: `check_methods.py`, `growth/test_stored.py`, `order9/methods.py`, `order11/realizations.py`, `order11/short_proofs_check.py`.
To run them, copy the coefficients from the thesis into files with lines `a i j value` and `b i value`, or delete the two entries from the list of methods in the script.
