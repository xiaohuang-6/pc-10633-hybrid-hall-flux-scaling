# Quantitative Analysis and Scope — PC-010633

## 1. Problem Context

Physics Commons problem **PC-010633** asks how the normalized net flux transfer rate (reconnected flux per unit time and unit span divided by $B_{\mathrm{rec}} V_A$) and the number of concurrently active reconnection sites depend on the Lundquist number $S = L V_A / \eta_m$ and normalized system size $L / \ell_i$ in the hybrid multiple-X-line regime (Ji et al. 2022; Stanier et al. 2019; Huang & Bhattacharjee 2024; Ji, Yamada et al. 2026).

This archive provides a **partial computational result** using a 2.5D compressible resistive + Hall-MHD solver (`data/solve.cpp.gz`) that adapts a paired Hall-control Harris-sheet configuration. It does **not** resolve the full 3D collisionless/kinetic hybrid scaling law.

## 2. Numerical Model and Parameter Grid

The solver evolves $(\rho, m_x, m_y, m_z, u_{\mathrm{int}}, \psi, B_z)$ with exact $\nabla \cdot \mathbf{B} = 0$ via the flux function $\psi = A_z$ ($\mathbf{B} = (\partial_y \psi, -\partial_x \psi, B_z)$) and SSP-RK3 time integration with local Rusanov stabilization:

$$\mathbf{E} = -\mathbf{v} \times \mathbf{B} + \frac{d_i}{\rho}(\mathbf{J} \times \mathbf{B}) + \eta_0 \mathbf{J}.$$

Anomalous resistivity ($\eta_{\mathrm{anom}}$) and electron hyper-resistivity ($\eta_H$) are both set to zero, and the guide field is zero ($B_{z,0} = 0$, antiparallel inflow).

| Parameter | Value |
|---|---|
| Grid `(nx, ny)` | `(320, 640)` |
| Domain `(Lx, Ly)` | `(1.0, 2.0)` ($\Delta x = \Delta y = 0.003125$) |
| Equilibrium | Harris sheet: $B_0 = 1.0$, $\rho_0 = 1.0$, $\rho_c = 0.5$, $w_0 = 0.025$, $\beta_0 = 0.2$, $B_g = 0.0$ |
| EOS & dissipation | $\gamma = 5/3$, $\nu = 5 \times 10^{-4}$, $D_\rho = 2 \times 10^{-4}$, $\eta_{\mathrm{anom}} = 0$, $\eta_H = 0$ |
| Boundary drive | Converging inflow $v_{\mathrm{drive}} = 0.02 \tanh(t) \exp(-(2y/L_y)^6)$ at $x = \pm L_x/2$; open outflow with reverse-flow clamp at $y = \pm L_y/2$ |
| Perturbation | Central tearing mode ($\epsilon_{\mathrm{pert}} = 0.015$) plus 12-mode random-phase noise ($\epsilon_{\mathrm{noise}} = 0.002$) |
| Time horizon | $t_{\mathrm{end}} = 9.0$, diagnostic cadence $\Delta t_{\mathrm{diag}} = 0.08$ (114 samples/seed, including $t = 0$) |
| Seeds per task | 2 (`31710001`, `31710098`) |
| `eta0` ($S = 1/\eta_0$) | `0.001` (`1000`), `0.0005` (`2000`), `0.00025` (`4000`), `0.000125` (`8000`) |
| `d_i` (`Lx/d_i`, `Ly/d_i`) | `0.004` (`250.0`, `500.0`; 1.28 cells/$d_i$), `0.012` (`83.33`, `166.67`; 3.84 cells/$d_i$) |

Note on length normalization: the solver defines `S = 1 / eta0` and `L_over_di = Lx / d_i` using $L_x = 1.0$, $B_0 = 1.0$, $\rho_0 = 1.0$ ($V_A = 1.0$). Along the outflow direction $L_y = 2.0$, so $L_y / d_i = 2 (L_x / d_i)$ and $S_y = L_y V_A / \eta_0 = 2 S$.

## 3. Diagnostic Definitions

At each diagnostic time along the centerline $x = 0$:

- **Reconnected flux:** $\Phi_{\mathrm{rec}}(t) = \max_y \psi(0, y, t) - \min_y \psi(0, y, t)$.
- **Full-window global transfer rate:** $r_{\mathrm{full}} = (\Phi_{\mathrm{rec}}(9) - \Phi_{\mathrm{rec}}(0)) / 9$.
- **Late-window OLS slopes:** $r_{49}$ and $r_{69}$ are ordinary least-squares slopes of $\Phi_{\mathrm{rec}}(t)$ over $t \in [4, 9]$ and $t \in [6, 9]$, respectively.
- **Peak finite-difference rate:** $r_{\max} = \max_k (\Phi_{\mathrm{rec}}(t_k) - \Phi_{\mathrm{rec}}(t_{k-1})) / (t_k - t_{k-1})$.
- **Normalized local electric field:** $M_R(t) = \max_y |E_z(0, y, t)| / (B_0 V_A)$, with peak $M_{R,\mathrm{peak}} = \max_t M_R(t)$ and late-time mean $M_{R,49}$ over $t \in [4, 9]$.
- **Extrema counts:** $N_X$ (local minima of $\psi(0, y)$) and $N_O$ (local maxima of $\psi(0, y)$) whose two-cell prominence exceeds `thresh = 0.002 * B0 * w0 = 5e-5`.
- **Unadjusted energy drift:** $\mathrm{drift}(t) = (E_{\mathrm{tot}}(t) - E_{\mathrm{tot}}(0)) / E_{\mathrm{tot}}(0)$, which **does not** subtract boundary Poynting or advective fluxes.

## 4. Seed-Averaged Results (16/16 Runs Converged to `t_end = 9.0`)

All 16 runs (8 shards × 2 seeds) completed with `converged_ok = true`, finite diagnostics, and `final_t = 9.0` (180,563 time steps per seed for `d_i = 0.004`; 541,688 time steps per seed for `d_i = 0.012`).

| Task | `S` | `d_i` | `r_full` | `r_49` | `r_69` | `r_max` | `M_R_peak` | `M_R_49` | `r_full/M_R_peak` | `r_49/M_R_49` | `Phi_end` | `J_max` | `N_X_max` | `N_O_max` | `drift_end` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 1000 | 0.004 | 0.000975 | 0.001271 | 0.001448 | 0.00234 | 0.04009 | 0.01769 | 0.0243 | 0.0718 | 0.00929 | 40.09 | 0.0 | 0.0 | 0.1233 |
| 1 | 2000 | 0.004 | 0.003471 | 0.005385 | 0.007439 | 0.01275 | 0.02087 | 0.01522 | 0.1663 | 0.3538 | 0.03176 | 40.66 | 0.0 | 0.0 | 0.3104 |
| 2 | 4000 | 0.004 | 0.004751 | 0.007849 | 0.010670 | 0.01464 | 0.02124 | 0.01399 | 0.2236 | 0.5609 | 0.04327 | 72.78 | 0.0 | 0.0 | 0.4008 |
| 3 | 8000 | 0.004 | 0.004678 | 0.007654 | 0.009950 | 0.01437 | 0.03125 | 0.01351 | 0.1497 | 0.5665 | 0.04262 | 116.41 | 0.0 | 0.0 | 0.4502 |
| 4 | 1000 | 0.012 | 0.001183 | 0.001601 | 0.001890 | 0.00324 | 0.04009 | 0.01778 | 0.0295 | 0.0900 | 0.01117 | 40.09 | 0.0 | 0.0 | 0.1292 |
| 5 | 2000 | 0.012 | 0.004349 | 0.006867 | 0.009541 | 0.01545 | 0.02318 | 0.01625 | 0.1876 | 0.4226 | 0.03966 | 43.56 | 0.0 | 0.0 | 0.3163 |
| 6 | 4000 | 0.012 | 0.006115 | 0.010183 | 0.013376 | 0.01821 | 0.02927 | 0.01661 | 0.2089 | 0.6129 | 0.05555 | 82.84 | 0.0 | 0.0 | 0.3944 |
| 7 | 8000 | 0.012 | 0.007977 | 0.013294 | 0.015975 | 0.02146 | 0.04756 | 0.02497 | 0.1677 | 0.5324 | 0.07231 | 129.60 | 0.5 | 2.0 | 0.4525 |

*(In task 7, seed `31710001` reaches `N_X = 1`, `N_O = 3` with 36/114 nonzero samples starting at `t = 6.08`; seed `31710098` reaches `N_X = 0`, `N_O = 1` with 17/114 nonzero samples starting at `t = 7.20`. Their mean maxima are `0.5` and `2.0`.)*

## 5. Hall Enhancement Ratios and Exploratory Scaling Fits

### Hall Enhancement at Fixed `S` (`d_i = 0.012` / `d_i = 0.004`)

| `S` | `r_full` ratio | `r_49` ratio | `r_69` ratio | `r_max` ratio | `Phi_end` ratio | `J_max` ratio | `d log(r_full) / d log(L_x/d_i)` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1000 | 1.2135 | 1.2601 | 1.3054 | 1.3834 | 1.2016 | 1.0000 | -0.1762 |
| 2000 | 1.2529 | 1.2751 | 1.2825 | 1.2119 | 1.2488 | 1.0714 | -0.2053 |
| 4000 | 1.2871 | 1.2974 | 1.2536 | 1.2441 | 1.2837 | 1.1382 | -0.2298 |
| 8000 | 1.7051 | 1.7369 | 1.6055 | 1.4935 | 1.6965 | 1.1133 | -0.4857 |

*(Two-point slopes vs. $L_x/d_i$ are descriptive only and should not be extrapolated as power laws.)*

### Log–Log OLS Fits vs. `S` (4 Points Each)

| `d_i` | Metric | Exponent $a$ ($\sim S^a$) | $R^2$ |
|---:|---|---:|---:|
| 0.004 | `r_full` | +0.7240 | 0.7443 |
| 0.004 | `r_49` | +0.8315 | 0.7472 |
| 0.004 | `r_69` | +0.8862 | 0.7119 |
| 0.004 | `J_max` | +0.5454 | 0.9049 |
| 0.004 | `M_R_49` | -0.1287 | 0.9228 |
| 0.012 | `r_full` | +0.8751 | 0.8568 |
| 0.012 | `r_49` | +0.9729 | 0.8513 |
| 0.012 | `r_69` | +0.9725 | 0.7960 |
| 0.012 | `J_max` | +0.6005 | 0.9335 |
| 0.012 | `M_R_49` | +0.1501 | 0.4520 |

Notice the modest $R^2$ for flux-transfer rates vs. $S$ ($0.71$–$0.86$): the curves are noticeably curved (strong rise from $S=1000$ to $4000$, followed by a plateau at $d_i=0.004$ and continued growth at $d_i=0.012$), reflecting the transition out of the purely resistive Harris-sheet phase over a finite driven window.

## 6. Open-Boundary Energy Budget Note

Every run reports negative `delta_E_B = E_B(0) - E_B(9)` (between `-0.085` and `-0.475`) and positive `drift_end = (E_tot(9) - E_tot(0)) / E_tot(0)` (between `+0.123` and `+0.453`). This is a direct consequence of continuous Poynting-flux injection `S_in` by the converging inflow boundary condition $v_{\mathrm{drive}} = 0.02$ at $x = \pm L_x/2$, which is not subtracted from the solver's `drift` diagnostic. For example, in task 0 seed `31710001`, `S_in` rises from `0` at `t = 0` to `0.0934` at `t = 9`, while `E_B` grows from `0.9501` to `1.0354`. Similarly, `P_B_peak` occurs at `t = 0.080` in all 16 runs during initial resistive diffusion of the Harris sheet before inflow ramps up (`M_R(0) = eta0 * J_max(0)`).

## 7. Limitations and Relation to the Open Problem

1. **Dimensionality and physics closure:** 2.5D Hall-MHD omits 3D oblique plasmoid modes, flux-rope kinking, electron pressure-tensor anisotropy, and kinetic runaway/super-Dreicer transition (Stanier et al. 2019; Huang & Bhattacharjee 2024).
2. **Resolution:** At `d_i = 0.004`, the grid spacing $\Delta x = 0.003125$ gives only `1.28` cells per $d_i$ (marginally resolved), whereas `d_i = 0.012` gives `3.84` cells per $d_i$. Grid-refinement studies are needed before interpreting the `S=8000` plateau at `d_i = 0.004` as purely physical.
3. **Parameter coverage:** Only 2 values of $d_i$, 4 moderate values of $S \le 8000$, fixed viscosity $\nu = 5 \times 10^{-4}$, zero guide field, and a finite horizon $t_{\mathrm{end}} = 9.0$ were surveyed.
4. **Active-site count:** With the fixed threshold `5e-5`, only task 7 (`S = 8000, d_i = 0.012`) yields nonzero `N_X`/`N_O`. Thus no active-site scaling law $N_{\mathrm{active}}(S, L/\ell_i)$ is claimed here.
5. **Solver stdout label:** The archived solver source retains a legacy stdout print prefix `PC-7889` from the template solver it adapts, while the JSON output records `"pc": "PC-10633"` via the `FLUID_PC` selector. Two compute-facility names in source comments were sanitized in `data/solve.cpp.gz` with zero code or numerical changes.

## 8. References

1. Ji, H., Daughton, W., Jara-Almonte, J., et al., *Magnetic reconnection in the era of exascale computing and multiscale experiments*, Nature Reviews Physics **4**, 263–282 (2022). https://doi.org/10.1038/s42254-021-00419-x
2. Stanier, A., Daughton, W., Le, A., Li, X., and Bird, R., *Influence of 3D plasmoid dynamics on the transition from collisional to kinetic reconnection*, Physics of Plasmas **26**, 072121 (2019). https://arxiv.org/abs/1906.04867
3. Huang, Y.-M., and Bhattacharjee, A., *Three-dimensional plasmoid-mediated reconnection and turbulence in Hall magnetohydrodynamics*, Physics of Plasmas (2024). https://arxiv.org/abs/2404.19285
4. Ji, H., Yamada, M., et al., *The FLARE Facility*, arXiv preprint (2026). https://arxiv.org/abs/2608.17332
