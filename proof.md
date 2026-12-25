# Quantitative Analysis and Scope — PC-010633 (Revision 2)

## 1. Problem Context and Revision-2 Summary

Physics Commons problem **PC-010633** asks how the normalized net flux transfer rate (reconnected flux per unit time and unit span divided by $B_{\mathrm{rec}} V_A$) and the number of concurrently active reconnection sites depend on the Lundquist number $S = L V_A / \eta_m$ and normalized system size $L / \ell_i$ in the hybrid multiple-X-line regime (Ji et al. 2022; Stanier et al. 2019; Huang & Bhattacharjee 2024; Ji, Yamada et al. 2026).

This archive provides a **partial computational result** using a 2.5D compressible resistive + Hall-MHD solver (`data/solve.cpp.gz`, plus bit-identical diagnostic wrapper `data/solve_mhd_diag.cpp.gz`). It does **not** resolve the full 3D collisionless/kinetic hybrid scaling law.

**Revision 2 adds 22 new diagnostic/controlled runs (`40` total manifest `.gz` artifacts, `21/22` completing `t_end = 9.0`) directly addressing all three revision-2 review points:**
1. **Controlled `S > S_c ~ 10⁴` factorial varying `S` and `L/d_i` one at a time** at identical `v_drive = 0.04, rus = 0.15, nu = 5e-4, eta_H = 1e-8`: full `3×2` matrix `{S = 8k, 16k, 32k} × {d_i = 0.006, 0.008}` (all `ok = true, t = 9.0`), plus `eta_H = 1e-7` stabilization reaching `ok = true, t = 9.0` at `S = 16000, d_i = 0.012`.
2. **Grid-refinement, `v_drive`, and fixed-`Pm_eff` checks:** `240×480 → 320×640 → 400×800` grid refinement on `d_i = 0.004` (`0.96 → 1.28 → 1.60` cells/`d_i`), `v_drive = 0.02` vs. `0.04` comparisons at both `S = 8000` and `S = 16000` (`d_i = 0.008, eta_H = 1e-8`), and an exact constant **`Pm_eff = 5.05`** ladder across `S = 4000, 8000, 16000`.
3. **Grid-independent topological extrema count `(N_X, N_O)` and active X-point count `N_X_act`:** Replaced the legacy 2-cell `5e-5` test with 1D adjacent-pair persistence cancellation along `ψ(x_c, y)` (`|N_O - N_X| ≤ 1` guaranteed on **100% of samples — `0` violations across all 22 runs**), and **withdrew** earlier claims that `N_X = N_O = 0` in 7/8 original pairs.

## 2. Numerical Model and Original Parameter Grid

The solver evolves $(\rho, m_x, m_y, m_z, u_{\mathrm{int}}, \psi, B_z)$ with exact $\nabla \cdot \mathbf{B} = 0$ via $\mathbf{B} = (\partial_y \psi, -\partial_x \psi, B_z)$ and SSP-RK3 time integration with local Rusanov stabilization:

$$\mathbf{E} = -\mathbf{v} \times \mathbf{B} + \frac{d_i}{\rho}(\mathbf{J} \times \mathbf{B}) + \eta_0 \mathbf{J} - \eta_H \nabla^2 \mathbf{J}_z \hat{\mathbf{z}}.$$

Original 8-shard sweep: `(nx, ny) = (320, 640)`, `(Lx, Ly) = (1.0, 2.0)`, Harris sheet (`B0=1, rho0=1, rhoc=0.5, w0=0.025, beta0=0.2, bg=0`), `gamma=5/3`, `nu=5e-4`, `D_rho=2e-4`, `eta_anom=0`, `eta_H=0`, `v_drive=0.02`, `rus=0.15`, `t_end=9.0`, `diag_dt=0.08` (114 samples/seed), seeds `{31710001, 31710098}`, `S ∈ {1000, 2000, 4000, 8000}`, `d_i ∈ {0.004, 0.012}`.

## 3. Diagnostic Definitions (Including Grid-Independent Extrema)

All centerline diagnostics are evaluated along `i_c = NG + n_x/2` (`x_c = +0.5 Δx`):
- `Phi_rec(t) = max_y ψ(x_c, y, t) - min_y ψ(x_c, y, t)`.
- `r_full = (Phi_rec(9) - Phi_rec(0)) / 9`; `r_49`, `r_69`, `r_89` are OLS slopes over `t ∈ [4,9]`, `[6,9]`, `[8,9]`.
- `ez_domX`: `E_z(x_c, y_X)` at the deepest surviving X-point (`τ = 5 × 10⁻⁵`), decomposed into `E_res`, `E_hall`, `E_mot`, and `E_hyp = E_z - E_res - E_hall - E_mot`.
- **Persistence-based `(N_X, N_O)_{p5e5}` (grid-independent):** Collapse flat plateaus of `ψ(x_c, y)`, extract strictly alternating interior local minima (X-points) and maxima (O-points), and iteratively cancel the smallest adjacent interior pair with `|Δψ| < τ` (`τ = 5×10⁻⁵, 10⁻⁴, 5×10⁻⁴`). Removing adjacent `(X, O)` pairs mathematically guarantees `|N_O - N_X| ≤ 1` at every sample independent of `Δy`.
- **Active X-points `N_X_act`:** Surviving interior X-points at `τ = 5 × 10⁻⁵` with `E_z(x_c, y_X) > max(0.002, 0.25 v_drive B_0)`.
- Legacy 2-cell counts (`Δψ > 5e-5` within 2 cells) are retained in tables **solely for backward audit**.

## 4. Original Seed-Averaged Results (16/16 Runs, `320×640, v_drive = 0.02, rus = 0.15, eta_H = 0`)

| Task | `S` | `d_i` | `r_full` | `r_49` | `r_69` | `r_89` | `Phi_end` | `J_max` | Legacy `N_X, N_O` (audit) | `drift_end` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---:|---:|
| 0 | 1000 | 0.004 | 0.000975 | 0.001271 | 0.001448 | 0.001889 | 0.00929 | 40.09 | `0.0, 0.0` | 0.1233 |
| 1 | 2000 | 0.004 | 0.003471 | 0.005385 | 0.007439 | 0.010833 | 0.03176 | 40.66 | `0.0, 0.0` | 0.3104 |
| 2 | 4000 | 0.004 | 0.004751 | 0.007849 | 0.010670 | 0.013586 | 0.04327 | 72.78 | `0.0, 0.0` | 0.4008 |
| 3 | 8000 | 0.004 | 0.004678 | 0.007654 | 0.009950 | 0.013366 | 0.04262 | 116.41 | `0.0, 0.0` | 0.4502 |
| 4 | 1000 | 0.012 | 0.001183 | 0.001601 | 0.001890 | 0.002593 | 0.01117 | 40.09 | `0.0, 0.0` | 0.1292 |
| 5 | 2000 | 0.012 | 0.004349 | 0.006867 | 0.009541 | 0.013468 | 0.03966 | 43.56 | `0.0, 0.0` | 0.3163 |
| 6 | 4000 | 0.012 | 0.006115 | 0.010183 | 0.013376 | 0.016612 | 0.05555 | 82.84 | `0.0, 0.0` | 0.3944 |
| 7 | 8000 | 0.012 | 0.007977 | 0.013294 | 0.015975 | 0.019151 | 0.07231 | 129.60 | `0.5, 2.0` | 0.4525 |

*(Hall enhancement ratios `d_i=0.012 / 0.004` on `r_full`: `1.2135, 1.2529, 1.2871, 1.7051` at `S = 1000, 2000, 4000, 8000`. Note: exact `r_89` values for every shard are printed by `./verify.sh` in `check_output.txt`. Legacy `N_X = N_O = 0` statements for tasks 0–6 are **withdrawn**; see Section 8.)*

## 5. Controlled `S > S_c ~ 10⁴` Factorial (`320×640, v_drive = 0.04, rus = 0.15, nu = 5×10⁻⁴`, seed `31710001`)

### 5.1 Matched `η_H = 10⁻⁸` Matrix (Full `3×2`: `{S = 8k, 16k, 32k} × {d_i = 0.006, 0.008}`, all `ok = true, t = 9.00`)

| `S` | `d_i` (`L_x/d_i`, cells/`d_i`) | `r_full` | `r_49` | `r_69` | `r_89` | `max E_z(y_X)` | `max dΦ/dt` | `p5e5 (N_X, N_O)` | `N_X_act` | `|N_O - N_X| > 1` |
|---:|---:|---:|---:|---:|---:|---:|---:|:---:|---:|---:|
| 8000 | `0.006` (`166.7`, `1.92`) | 0.01273 | 0.02195 | 0.02811 | 0.03612 | 0.04316 | 0.03980 | `(3, 2)` | 3 | 0 |
| 8000 | `0.008` (`125.0`, `2.56`) | 0.01446 | 0.02506 | 0.03199 | 0.04081 | 0.04562 | 0.04232 | `(4, 3)` | 4 | 0 |
| **16000** | `0.006` (`166.7`, `1.92`) | **0.01356** | 0.02430 | 0.02578 | **0.02842** | 0.03502 | 0.03231 | **`(4, 3)`** | 4 | 0 |
| **16000** | `0.008` (`125.0`, `2.56`) | **0.01519** | 0.02755 | 0.02756 | **0.02348** | 0.03670 | 0.03450 | **`(4, 3)`** | 4 | 0 |
| **32000** | `0.006` (`166.7`, `1.92`) | **0.01497** | 0.02724 | 0.02687 | **0.02111** | 0.03541 | 0.03436 | **`(5, 4)`** | 4 | 0 |
| **32000** | `0.008` (`125.0`, `2.56`) | **0.01782** | 0.03149 | 0.03094 | **0.02653** | 0.04317 | 0.04055 | **`(5, 4)`** | 4 | 0 |

**One-factor-at-a-time trends strictly above `S_c ~ 10⁴` (`v_drive = 0.04, rus = 0.15, nu = 5e-4, eta_H = 1e-8`):**
- **Varying `S` (`16k → 32k`):** `r_full` rises **`+10.4%`** at `d_i = 0.006` and **`+17.3%`** at `d_i = 0.008`; `r_49` rises **`+12.1%`** and **`+14.3%`**; persistence site count rises **`(4, 3) → (5, 4)`** (`N_X_act = 4`).
- **Varying `d_i` (`0.006 → 0.008`, `L_x/d_i: 166.7 → 125.0`):** `r_full` rises **`+12.0%`** at `S = 16000` and **`+19.0%`** at `S = 32000`; `r_49` rises **`+13.4%`** and **`+15.6%`**.
- **Late-time slope saturation below boundary drive:** In all four `S = 16k, 32k` runs at `eta_H = 1e-8`, `r_89 = 0.0211–0.0284` is **well below `v_drive B₀ = 0.04`** (and `≤ r_69` in 3/4 runs!).

### 5.2 Stabilization Check (`η_H = 0, 10⁻⁸, 10⁻⁷` at `S = 16000, v_drive = 0.04, rus = 0.15`)

- `S = 16000, d_i = 0.008, η_H = 0`: `ok = true, t = 9.00, r_full = 0.01395, r_89 = 0.03614, p5e5 = (6, 6), act = 5`.
- `S = 16000, d_i = 0.012, η_H = 10⁻⁸`: **aborts** at `t = 6.99` (`ok = false`, `p5e5 = (6, 5)`).
- `S = 16000, d_i = 0.006, η_H = 10⁻⁷`: `ok = true, t = 9.00, r_full = 0.01865, r_89 = 0.04900, p5e5 = (2, 1), act = 2`.
- `S = 16000, d_i = 0.012, η_H = 10⁻⁷`: `ok = true, t = 9.00, r_full = 0.02228, r_89 = 0.05372, p5e5 = (3, 2), act = 3`.

**Honest closure caveat:** While `η_H = 10⁻⁸` keeps `r_89 < v_drive B₀` and preserves multi-X-line fragmentation `(4,3)–(5,4)`, hyper-resistivity already supplies `69–74%` of `E_z(x_c, y_X)` at `t = 9` (`0.0241–0.0320` out of `0.0350–0.0432`). At `η_H = 10⁻⁷`, hyper-resistivity supplies `~89%` (`0.0470–0.0501`), stabilizes `d_i = 0.012`, suppresses plasmoids (`(4,3) → (2,1)` at `d_i = 0.006`), and lifts `r_89` above `v_drive B₀`.

## 6. Grid Refinement (`d_i = 0.004`), Fixed-`Pm_eff` Ladder, and `v_drive` Checks

### 6.1 Grid Refinement Covering `d_i = 0.004` (`S = 8000, v_drive = 0.02, rus = 0.15, nu = 5×10⁻⁴, η_H = 0`)

| Grid (`cells/d_i`) | `ok` | `r_full` | `r_49` | `r_69` | `r_89` | `max E_z(y_X)` | `max dΦ/dt` | Legacy `N_O` (audit) | `p5e5 (N_X, N_O)` | `N_X_act` |
|---:|:---:|---:|---:|---:|---:|---:|---:|---:|:---:|---:|
| `240×480` (`0.96`) | true | `0.00490` | `0.00802` | `0.01107` | `0.01441` | `0.01728` | `0.01483` | `2` (`9` broken) | **`(3, 2)`** | **3** |
| `320×640` (`1.28`) | true | `0.00466` (`-5.0%`) | `0.00760` | `0.01048` | `0.01375` | `0.01679` | `0.01438` | `0` | **`(3, 2)`** | **3** |
| `400×800` (`1.60`) | true | `0.00453` (`-2.7%`) | `0.00739` | `0.01019` | `0.01341` | `0.01659` | `0.01422` | `0` | **`(3, 2)`** | **3** |

Refining `d_i = 0.004` moves `r_full` monotonically **downward** by `−5.0%` then `−2.7%` (and `E_z(y_X)` by `−2.8%` then `−1.2%`), while legacy `N_O` jumps `2 → 0 → 0` and persistence `p5e5` stays **identically `(3, 2), N_X_act = 3`** on all three grids. Thus the Hall enhancement ratio (`d_i = 0.012 / 0.004`) is **not** artificially created by coarse `d_i = 0.004` resolution (if anything, finer grids slightly strengthen it).

### 6.2 `S` Scaling at Strictly Constant Effective `Pm_eff = (ν + d_rus) / η₀ = 5.05` (`320×640, d_i = 0.008, v_drive = 0.04, rus = 0.15, η_H = 10⁻⁸`)

With `c_f = 1.080123`, `d_rus = 2.53154×10⁻⁴` is fixed across `rus = 0.15`, so choosing `ν = 5.05046 η₀ − d_rus` holds `Pm_eff` exact:

| `S` | `ν` | `Pm_nom` | `Pm_eff` | `r_full` | `r_49` | `r_69` | `r_89` | `p5e5 (N_X, N_O)` | `N_X_act` |
|---:|---:|---:|---:|---:|---:|---:|---:|:---:|---:|
| 4000 | `1.009e-3` | 4.04 | **5.05** | `0.00944` | `0.01598` | `0.02285` | `0.02941` | **`(2, 1)`** | 2 |
| 8000 | `3.782e-4` | 3.03 | **5.05** | `0.01494` | `0.02593` | `0.03235` | `0.03946` | **`(4, 3)`** | 4 |
| 16000 | `6.250e-5` | 1.00 | **5.05** | `0.01749` | `0.02781` | `0.03010` | `0.03462` | **`(5, 4)`** | 4 |

Both `r_full` (`+58.3%`, `+17.1%`) and `(N_X, N_O)` (`(2,1) → (4,3) → (5,4)`) increase monotonically with `S` even at strictly constant `Pm_eff = 5.05`.

### 6.3 Boundary-Drive (`v_drive`) Comparison at Fixed `(S, d_i)` (`320×640, d_i = 0.008, rus = 0.15, ν = 5×10⁻⁴, η_H = 10⁻⁸`)

| `S` | `v_drive = 0.02` (`r_full, r_49, r_69, r_89, ezX`) | `v_drive = 0.04` (`r_full, r_49, r_69, r_89, ezX`) | Ratios (`0.04 / 0.02`) | `p5e5` |
|---:|:---:|:---:|:---:|:---:|
| 8000 | `(0.00695, 0.01118, 0.01493, 0.02089, 0.02395)` | `(0.01446, 0.02506, 0.03199, 0.04081, 0.04562)` | **`rf 2.079×, r_89 1.953×, ezX 1.905×`** (drive-limited) | `(4,3)` both |
| **16000** | `(0.00998, 0.01697, 0.02023, 0.02384, 0.02844)` | `(0.01519, 0.02755, 0.02756, 0.02348, 0.03670)` | **`rf 1.522×, r_89 0.985×, ezX 1.290×`** (late slope decoupled!) | `(4,3)` both |

Below `S_c` (`S = 8000`), doubling `v_drive` nearly doubles `r_89` (`1.95×`). Above `S_c` (`S = 16000`), `r_89` is **virtually independent of `v_drive` (`0.02384` vs. `0.02348`, `0.985×`)**, sitting at `0.59 × v_drive B₀` at `v_drive = 0.04`!

## 7. Recomputed Grid-Independent `N_X`, `N_O`, and Active X-Points (Correcting Legacy 7/8-Pair Claim)

All six exact bit-identical reruns (`max_diff = 0.0`) eliminate **every** `N_O > N_X + 1` artifact:

| Archived Run (`seed = 31710001`) | Legacy `N_O > 0` | Legacy `N_O > N_X + 1` | Recomputed `p5e5 max(N_X, N_O)` | `N_X_act` | `|N_O - N_X| > 1` |
|---|---:|---:|:---:|---:|---:|
| `results_0.json.gz` (`S=1k, d_i=0.004`) | 0 | 0 | **`(2, 1)`** | 2 | **0** |
| `results_1.json.gz` (`S=2k, d_i=0.004`) | 0 | 0 | **`(2, 1)`** | 2 | **0** |
| `results_2.json.gz` (`S=4k, d_i=0.004`) | 0 | 0 | **`(2, 1)`** | 2 | **0** |
| `results_3.json.gz` (`S=8k, d_i=0.004`) | 0 | 0 | **`(3, 2)`** | 3 | **0** |
| `results_7.json.gz` (`S=8k, d_i=0.012`) | 36 | **20** | **`(4, 3)`** | 4 | **0** |
| `ext_S16000_di008_Pm8_v04_r015.json.gz` | 73 | **50** | **`(6, 6)`** | 5 | **0** |

The earlier statement that `N_X = N_O = 0` in 7/8 original pairs is **withdrawn**: the `cos(2πy/L_y)` tearing seed creates smooth primary X/O-points from `t = 0`, and secondary islands form smoothly as `S` increases, all missed by the legacy `5e-5`-in-2-cells test. (Original tasks 4–6 at `d_i = 0.012, S = 1000–4000` were not rerun due to wall time and share the same legacy artifact.)

## 8. Limitations and References

- 2.5D Hall-MHD only (no 3D oblique modes, kinetic closure, or super-Dreicer transition); zero guide field; finite horizon `t_end = 9.0`; single seed (`31710001`) for revision-2 extensions; `480×960` convergence runs remain queued/pending; `d_i = 0.004` refined to `1.60 cells/d_i` (`400×800`).
- Legacy solver stdout prints `PC-7889` prefix while JSON records `"pc": "PC-10633"`.

1. Ji, H., Daughton, W., Jara-Almonte, J., et al., *Nature Reviews Physics* **4**, 263–282 (2022). https://doi.org/10.1038/s42254-021-00419-x
2. Stanier, A., Daughton, W., Le, A., Li, X., and Bird, R., *Physics of Plasmas* **26**, 072121 (2019). https://arxiv.org/abs/1906.04867
3. Huang, Y.-M., and Bhattacharjee, A., *Physics of Plasmas* (2024). https://arxiv.org/abs/2404.19285
4. Ji, H., Yamada, M., et al., *The FLARE Facility*, arXiv preprint (2026). https://arxiv.org/abs/2608.17332
