# Provenance and Verification Log — PC-010633

## Dataset Assembly

- Original 11 deterministic gzip artifacts (`mtime=0`, level 9): `problem.json.gz`, `results_0.json.gz`–`results_7.json.gz`, comment-sanitized `solve.cpp.gz`, and `manifest.json`.
- Revision-1 additions (`17` total artifacts): `solve_mhd_ext.cpp.gz`, 6 `ext_*.json.gz` runs, and exact upstream `d_rus`, `d_bz`, `Pm_eff` audit.
- Revision-2 additions (`40` total artifacts):
  - `solve_mhd_diag.cpp.gz` (bit-identical physics; adds dominant-X `E_z` decomposition and grid-independent 1D persistence `(N_X, N_O)` + `N_X_act`).
  - 22 `r2_*.json.gz` runs (`21/22` `ok = true, t = 9.00`; `0` topology violations across all samples):
    - Controlled `3×2` matrix `{S=8k,16k,32k} × {d_i=0.006,0.008}` at `v_drive=0.04, rus=0.15, nu=5e-4, η_H=1e-8`, plus `η_H=1e-7` stabilization (`d_i=0.006, 0.012` at `S=16k`) and `η_H=1e-8` abort (`S=16k, d_i=0.012`, `t=6.99`).
    - 3-point grid refinement for `d_i=0.004` (`240×480`, `320×640`, `400×800`).
    - Exact constant `Pm_eff = 5.05` ladder (`S=4k, 8k, 16k`, `d_i=0.008, v_drive=0.04, η_H=1e-8`).
    - `v_drive = 0.02 vs 0.04` comparisons at both `S=8k` and `S=16k` (`d_i=0.008, η_H=1e-8`).
    - 6 exact bit-identical (`max_diff = 0.0`) diagnostic reruns of `results_0..3`, `results_7`, and `ext_S16000_di008_Pm8_v04_r015`, withdrawing the legacy `N_X = N_O = 0` in 7/8 pairs claim.
- Excluded: batch scripts, compiled binaries, runtime stdout/stderr logs.

## Verification Checks

- `./verify.sh` (pure Python 3 stdlib) verified byte-identical across 2 consecutive runs.
- Strict privacy/leak scan run across all text files and decompressed `data/*.gz` archives.
- All four cited references verified via web search (`10.1038/s42254-021-00419-x`, `arXiv:1906.04867`, `arXiv:2404.19285`, `arXiv:2608.17332`).
