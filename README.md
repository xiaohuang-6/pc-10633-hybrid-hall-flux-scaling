# PC-10633: Scaling of Flux Transfer in Hybrid Multiple-X-Line Reconnection (Partial Hall-MHD Survey, Revision 2)

This repository archives a self-contained, verified **partial computational result** for Physics Commons problem **PC-010633** (*Scaling of flux transfer in hybrid multiple-X-line reconnection*).

It combines the original 16-run 2.5D compressible resistive + Hall-MHD sweep (`S ∈ {1000, 2000, 4000, 8000}`, `d_i ∈ {0.004, 0.012}`, `v_drive = 0.02`, 2 seeds), 6 earlier extension runs (`ext_*.json.gz`), and **22 new revision-2 controlled, refinement, fixed-`Pm_eff`, and diagnostic runs** (`r2_*.json.gz`, `40` total manifest `.gz` artifacts, `21/22` completing `t_end = 9.0`).

> **Scope note:** Partial 2.5D antiparallel (`B_g = 0`) Hall-MHD result; does **not** resolve 3D oblique modes, kinetic/pressure-tensor physics, or a universal asymptotic scaling law.

## Key Verified Findings (Revision 2)

1. **Controlled `S > S_c ~ 10⁴` factorial varying `S` and `L/d_i` one at a time** (`v_drive = 0.04, rus = 0.15, nu = 5×10⁻⁴, η_H = 10⁻⁸`, `320×640`, all `ok = true, t = 9.0`, `r_89 = 0.021–0.028 < v_drive B₀ = 0.04`):
   - **Varying `S` (`16k → 32k`):** `r_full` rises `0.01356 → 0.01497` (**+10.4%**) at `d_i = 0.006` and `0.01519 → 0.01782` (**+17.3%**) at `d_i = 0.008`, with persistence `(N_X, N_O): (4, 3) → (5, 4)` (`N_X_act = 4`).
   - **Varying `d_i` (`0.006 → 0.008`, `L_x/d_i: 166.7 → 125.0`):** `r_full` rises **+12.0%** at `S = 16000` and **+19.0%** at `S = 32000`.
   - Stronger `η_H = 10⁻⁷` stabilizes `S = 16000, d_i = 0.012` through `t = 9.0` (`ok = true, r_full = 0.02228, p5e5 = (3, 2)`), though hyper-resistivity contributes `~89%` of X-point `E_z`, suppresses plasmoids at `d_i = 0.006`, and pushes `r_89` above `v_drive B₀`. (At `η_H = 10⁻⁸`, `S = 16000, d_i = 0.012` aborts at `t = 6.99`.)
2. **Grid refinement (`d_i = 0.004`), constant `Pm_eff = 5.05`, and `v_drive` saturation checks:**
   - **`d_i = 0.004` grid refinement (`S = 8000, v_drive = 0.02`):** `240×480` (`0.00490`) → `320×640` (`0.00466`, `−5.0%`) → `400×800` (`0.00453`, `−2.7%`), with grid-invariant `p5e5 = (3, 2), N_X_act = 3` on all three grids.
   - **Exact constant `Pm_eff = 5.05` (`d_i = 0.008, v_drive = 0.04, rus = 0.15, η_H = 10⁻⁸`):** `S = 4000` (`0.00944`, `(2,1)`) < `S = 8000` (`0.01494`, `(4,3)`) < `S = 16000` (`0.01749`, `(5,4)`).
   - **`v_drive` (`0.02 → 0.04`) at `d_i = 0.008, η_H = 10⁻⁸`:** drive-limited at `S = 8000` (`r_full 2.079×, r_89 1.953×`), whereas **above `S_c` at `S = 16000`**, `r_89` decouples (`0.02384` vs. `0.02348`, **`0.985×`**, `0.59 × v_drive B₀`) and `r_full` scales sublinearly (`1.522×`).
3. **Grid-independent `(N_X, N_O)` and active X-point counts (`solve_mhd_diag.cpp.gz`):** 1D adjacent-pair persistence cancellation guarantees `|N_O - N_X| ≤ 1` on **100% of samples (`0` violations across all 22 runs)**, eliminating `50/73` broken samples in `S = 16000, η_H = 0` (`p5e5 = (6, 6), N_X_act = 5`) and `20/36` in original task 7 (`(4, 3), N_X_act = 4`). Earlier statements that `N_X = N_O = 0` in 7/8 original pairs are **withdrawn** (recomputed tasks 0–3 all contain `(2, 1)`–`(3, 2)` smooth active X/O-points).

## Reproducible Verification

```bash
./verify.sh
```

Pure Python 3 stdlib (zero external dependencies). Verifies SHA-256 digests for all **40** `.gz` files in `data/`, confirms bit-identicality (`max_diff = 0.0`) of 6 exact reruns against archived series, checks `|N_O - N_X| ≤ 1` on every sample of all 22 revision-2 runs, and verifies all scaling, refinement, fixed-`Pm_eff`, and `v_drive` invariants. Expected stdout is in [check_output.txt](check_output.txt).

## References

- Ji, H., Daughton, W., Jara-Almonte, J., et al., *Nature Reviews Physics* **4**, 263–282 (2022), https://doi.org/10.1038/s42254-021-00419-x
- Stanier, A., Daughton, W., Le, A., Li, X., and Bird, R., *Physics of Plasmas* **26**, 072121 (2019), https://arxiv.org/abs/1906.04867
- Huang, Y.-M., and Bhattacharjee, A., *Physics of Plasmas* (2024), https://arxiv.org/abs/2404.19285
- Ji, H., Yamada, M., et al., *The FLARE Facility*, arXiv preprint (2026), https://arxiv.org/abs/2608.17332
