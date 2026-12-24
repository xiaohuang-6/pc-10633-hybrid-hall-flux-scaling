# Provenance and Verification Log — PC-010633

## Dataset Assembly

- Source artifacts archived losslessly with deterministic gzip (`mtime=0`, level 9):
  - `data/problem.json.gz` (original problem record)
  - `data/results_0.json.gz` through `data/results_7.json.gz` (all 8 parameter shards, 2 seeds each, 114 diagnostic samples per seed, `t_end = 9.0`, `diag_dt = 0.08`)
  - `data/solve.cpp.gz` (C++17/OpenMP 2.5D resistive + Hall-MHD solver source; 2 comment lines mentioning compute-facility names were sanitized with zero code or numerical changes)
  - `data/manifest.json` (compressed and uncompressed byte sizes, SHA-256 checksums, and shard metadata)
- Excluded artifacts: batch submission scripts, compiled binaries, and runtime stdout/stderr logs.

## Literature Verification

All four cited references were verified via web search before inclusion:

1. `10.1038/s42254-021-00419-x` — Ji, H., Daughton, W., Jara-Almonte, J., et al., *Nature Reviews Physics* **4**, 263–282 (2022).
2. `arXiv:1906.04867` — Stanier, A., Daughton, W., Le, A., Li, X., and Bird, R., *Physics of Plasmas* **26**, 072121 (2019).
3. `arXiv:2404.19285` — Huang, Y.-M., and Bhattacharjee, A., *Physics of Plasmas* (2024).
4. `arXiv:2608.17332` — Ji, H., Yamada, M., et al., *The FLARE Facility* (2026).

## Verification Checks

- `./verify.sh` (pure Python 3 standard library) verified byte-identical across 2 consecutive runs; SHA-256 recorded during packaging.
- Fail-closed tamper tests exercised temporarily (corrupted manifest digest, perturbed JSON sample value) and reverted cleanly.
- Privacy/leak scan run across repository text files and decompressed `data/*.gz` archives.
- Added exact upstream `d_rus`, `d_bz`, and `Pm_eff = (ν + d_rus) / η₀` audit, parameterized `data/solve_mhd_ext.cpp.gz`, and 6 extended `320×640` runs (`ext_*.json.gz`, 17 manifest artifacts total): resolved `d_i=0.008` at `S=8000`, `Pm=1.0` at `S=8000`, completed `S=16000, d_i=0.008, v=0.04` (`ok=true, N_O=4, M_R_pk=0.21635`), and 3 `S=16000, d_i=0.012` multi-plasmoid runs (`N_O=2..8`) that aborted with explicit-Hall NaN/Inf (`eta_H=0`) at `t=3.34–7.30`. `480×960` convergence runs remain queued.
