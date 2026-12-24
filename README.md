# PC-10633: Scaling of Flux Transfer in Hybrid Multiple-X-Line Reconnection (Partial Hall-MHD Survey)

This repository archives a self-contained, verified **partial computational result** for Physics Commons problem **PC-010633** (*Scaling of flux transfer in hybrid multiple-X-line reconnection*).

It reports a completed 2.5D compressible resistive + Hall-MHD factorial survey spanning four Lundquist numbers (`S = 1/eta0 ∈ {1000, 2000, 4000, 8000}`) and two ion inertial lengths (`d_i ∈ {0.004, 0.012}`, corresponding to `L_x/d_i ∈ {250, 83.33}` and `L_y/d_i ∈ {500, 166.67}`) with 2 random-phase seeds per pair (16 total runs, every run reaching the requested horizon `t_end = 9.0` with `converged_ok = true` and 114 diagnostic samples at `diag_dt = 0.08`).

> **Scope note:** This is a **partial result**, not a resolution of the full open problem. It models 2.5D antiparallel (`B_g = 0`) Hall-MHD with fixed viscosity (`nu = 5e-4`) and driven inflow (`v_drive = 0.02`), without 3D oblique modes, electron kinetic physics, or super-Dreicer transition. It does **not** establish a universal asymptotic scaling law for the net flux transfer rate or active-site count over the hybrid regime.

## Key Findings

1. **Global flux transfer rate increases with Hall dispersion at every `S`:** Comparing `d_i = 0.012` (`L_x/d_i = 83.33`) to `d_i = 0.004` (`L_x/d_i = 250`) at fixed `S`, the seed-averaged global rate `r_full = (Phi_rec(9) - Phi_rec(0)) / 9` is enhanced by a factor that grows monotonically with `S`: `1.2135` (`S=1000`), `1.2529` (`S=2000`), `1.2871` (`S=4000`), and `1.7051` (`S=8000`).
2. **High-`S` plateau at weak Hall length vs. continued growth at stronger Hall length:** At `d_i = 0.004` (1.28 grid cells per `d_i`), `r_full` rises from `0.000975` (`S=1000`) to `0.004751` (`S=4000`) and plateaus at `0.004678` (`S=8000`). At `d_i = 0.012` (3.84 grid cells per `d_i`), `r_full` increases monotonically through `S=8000` (`0.001183 -> 0.004349 -> 0.006115 -> 0.007977`).
3. **Peak electric field is not equal to global flux transfer rate:** `r_full / M_R_peak` ranges from `0.0243` to `0.2236` across all 8 parameter pairs (and the late-time mean ratio `r_49 / M_R_49` over `t ∈ [4, 9]` ranges from `0.0718` to `0.6129`). At `t = 0`, `M_R = eta0 * J_max` reflects initial resistive diffusion of the Harris sheet before inflow ramps up.
4. **Thresholded active-site counts remain sparse in original `S ≤ 8000` runs:** Under the solver's centerline extrema threshold `0.002 B_0 w_0 = 5e-5` on `psi(x=0, y)`, `N_X = N_O = 0` in all 7 lower-`(S, d_i)` pairs (tasks 0–6). Supra-threshold secondary extrema appear only at `S = 8000, d_i = 0.012` (task 7: seed `31710001` reaches `N_X = 1`, `N_O = 3`; seed `31710098` reaches `N_X = 0`, `N_O = 1`).
5. **Extended `S = 8000, 16000`, resolved `d_i = 0.008`, `Pm = 1`, and numerical-dissipation audit (`ext_*.json.gz`, `solve_mhd_ext.cpp.gz`):**
   - Reported exact upstream `d_rus`, `d_bz`, and effective `Pm_eff = (ν + d_rus) / η₀` (`0.75–6.03` across original runs).
   - At `S = 8000, v = 0.02, seed = 31710001`, `r_full` grows monotonically across resolved Hall lengths (`d_i = 0.008` [`2.56` cells]: `0.005806`, `N_X=1, N_O=2`; `d_i = 0.012` [`3.84` cells]: `0.008137`, ratio **`1.4015×`**), and lowering `ν` to `Pm_nom = 1` (`Pm_eff = 3.03`) raises `r_full` to `0.009299` (**+14.3%**) and `M_R_pk` to `0.08176` (**+40.0%**, `N_X=2, N_O=2`).
   - At `S = 16000 > S_c ~ 10^4`, `d_i = 0.008, v = 0.04, rus = 0.15` completes cleanly (`ok=true, t=9.00, N_X=1, N_O=4, M_R_pk=0.21635, r_full=0.013952`). All three `d_i = 0.012, S = 16000` runs form multiple islands (up to `N_X=6, N_O=8`) before explicit-Hall NaN/Inf abort (`η_H = 0`) at `t = 3.34–7.30`. Higher-resolution `480×960` and full-horizon `S = 16k–32k, Pm = 1` runs remain queued/incomplete.

## Repository Contents

- `proof.md` — Model formulation, definitions, complete quantitative tables, scaling fits, and explicit limitations.
- `log.md` — Provenance and verification summary.
- `candidate.json` — Machine-readable summary of parameters, claims, and scope limitations.
- `data/` — Lossless deterministic gzip archives (`problem.json.gz`, `results_0.json.gz`–`results_7.json.gz`, comment-sanitized `solve.cpp.gz`) and `manifest.json` with SHA-256 hashes.
- `verify.py` / `verify.sh` — Pure Python 3 standard-library verifier (zero external dependencies) that validates checksums, completeness, finiteness, and recomputes all reported metrics and fits.
- `check_output.txt` — Captured deterministic output of `./verify.sh`.

## Verification

Run the standalone verifier (requires only Python 3 standard library):

```bash
./verify.sh
```

`verify.py` checks every compressed and uncompressed SHA-256 digest in `data/manifest.json`, confirms all 8 shards × 2 seeds × 114 samples reach `t_end = 9.0` with `converged_ok = true`, and recomputes every reported table entry, Hall enhancement ratio, power-law fit, and diagnostic flag.

## References

- Ji, H., Daughton, W., Jara-Almonte, J., et al., *Nature Reviews Physics* **4**, 263–282 (2022), https://doi.org/10.1038/s42254-021-00419-x
- Stanier, A., Daughton, W., Le, A., Li, X., and Bird, R., *Physics of Plasmas* **26**, 072121 (2019), https://arxiv.org/abs/1906.04867
- Huang, Y.-M., and Bhattacharjee, A., *Physics of Plasmas* (2024), https://arxiv.org/abs/2404.19285
- Ji, H., Yamada, M., et al., *The FLARE Facility*, arXiv preprint (2026), https://arxiv.org/abs/2608.17332
