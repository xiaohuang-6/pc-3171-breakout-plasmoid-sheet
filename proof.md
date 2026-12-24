# PC-3171 — Analysis, Model Equations, and Verified Quantitative Results

## 1. Problem Context and Scope

PC-3171 asks how much plasmoid-mediated reconnection in the breakout and flare current sheets changes the timing of rapid rise, the feedback between the two sheets and the rising core flux rope, and the time-dependent transfer of magnetic energy to plasma and to the eruption in magnetic breakout solar eruptions (Antiochos, DeVore, & Klimchuk 1999, DOI `10.1086/306563`; Ji et al. 2022, `arXiv:2202.09004`; Wyper et al. 2024, `arXiv:2409.08126`; Kumar et al. 2025, `arXiv:2509.11326`; Kumar et al. 2026, `arXiv:2608.23362`).

**This submission is a partial result (`partially_resolved`).** It provides a fully reproducible, single-sheet 2.5D compressible resistive + Hall-MHD sensitivity sweep varying resistivity (`η₀`) and imposed converging inflow speed (`v_drive`) at fixed ion inertial length (`d_i = 0.006`). It does **not** simulate a multipolar breakout configuration, two-sheet coupling, core flux-rope eruption timing, or CME/SEP acceleration.

## 2. Governing Equations and Numerical Setup

The archived solver (`data/solve.cpp.gz`) evolves `(ρ, m_x, m_y, m_z, u, ψ, B_z)` in 2D (`L_x = 1.0`, `L_y = 2.0`, `n_x = 320`, `n_y = 640`, two ghost cells per side) with exact `∇·B = 0` via `B = (∂_y ψ, -∂_x ψ, B_z)` and `J = ∇ × B = (∂_y B_z, -∂_x B_z, -∇²ψ)`:

- Generalized Ohm's law (with `η_anom = 0`, `η_H = 0` for all PC-3171 runs):
  `E = -(v × B) + (d_i / ρ)(J × B) + η₀ J`
- Induction equations:
  `∂_t ψ = -E_z`, `∂_t B_z = -(∂_x E_y - ∂_y E_x)` (plus small grid-scale stabilizing diffusion on `B_z`)
- Initial equilibrium: Harris current sheet with half-width `w₀ = 0.025`, `B₀ = 1.0`, `B_{z,0} = 0.0`, `ρ₀ = 1.0`, `ρ_c = 0.5`, upstream `β₀ = 0.2`, `γ = 5/3`, kinematic viscosity `ν = 5 × 10⁻⁴`, mass diffusion `D_ρ = 2 × 10⁻⁴`, localized X-point perturbation `ε_pert = 0.015`, and 12-mode random tearing seed `ε_noise = 0.002`.
- Boundaries: converging inflow `v_drive · tanh(t) · exp(-(2y/L_y)⁶)` imposed at `x = ±L_x/2`; open outflow with reverse-flow clamp at `y = ±L_y/2`.
- Time integration: SSP-RK3 with `CFL = 0.35`, local Rusanov stabilization factor `0.15`, `t_end = 9.0`, `diag_dt = 0.08` (`114` samples including `t = 0` and `t = 9.0`, `270,900` steps per run).
- Fixed parameters across all 8 shards (`task_id = 0..7`): `d_i = 0.006`, `bg = 0.0`, `η_anom = 0.0`, `η_H = 0.0`, seeds `{31710001, 31710098}`.
- Swept parameters:
  - `v_drive = 0.012` for tasks `0–3`; `v_drive = 0.04` for tasks `4–7`.
  - `η₀ = 10⁻³ / 2^(task_id mod 4) ∈ {10⁻³, 5×10⁻⁴, 2.5×10⁻⁴, 1.25×10⁻⁴}`, corresponding to `S = 1/η₀ ∈ {1000, 2000, 4000, 8000}`.

Note on solver metadata: `solve.cpp` prints a hardcoded `"label": "paired_hall_control"` whenever `nx > 100`, even though `FLUID_PC=3171` fixes `d_i = 0.006` and varies `v_drive` and `η₀`. All parameter values in `results_*.json.gz` reflect the actual runtime settings.

## 3. Diagnostic Definitions

- Energies: `E_B = ∫ ½(B_x² + B_y² + B_z²) dA`, `E_K = ∫ ½ρ|v|² dA`, `E_th = ∫ u dA`, `E_tot = E_B + E_K + E_th`.
- Magnetic-energy loss rate: `P_B(t_k) = -(E_B(t_k) - E_B(t_{k-1})) / (t_k - t_{k-1})`.
- Ohmic heating rate: `P_η = ∫ η₀ J² dA`.
- Poynting flux into the domain across `x = ±L_x/2`: `S_in = ∫ [(E_y B_z - E_z B_y)_L - (E_y B_z - E_z B_y)_R] dy`.
- Reconnected flux along `x = 0`: `Φ_rec = max_y ψ(0,y) - min_y ψ(0,y)`.
- Normalized peak reconnection electric field along `x = 0`: `M_R = max_y |E_z(0,y)| / (B₀ v_A)`.
- O-point count `N_O`: number of local maxima of `ψ(0,y)` exceeding neighbor threshold `0.002 B₀ w₀ = 5 × 10⁻⁵`.
- Effective current-sheet thickness: `δ_eff = (∫ |J_z| dA)² / (2 L_y ∫ J_z² dA)`.
- Open-domain energy ratio: `drift = (E_tot(t) - E_tot(0)) / E_tot(0)`.

## 4. Verified Results Across All 8 Shards (16 Runs)

Every run completed `t_end = 9.0` with `270,900` steps, `114` finite samples, and `converged_ok = true`. Initial magnetic energy is `E_B(0) = 0.950135` and initial Ohmic dissipation satisfies `P_η(0)/η₀ = 106.8083` across all 16 runs.

| Task | `v_drive` | `S` | `η₀` | First `N_O > 0` `(s0, s1)` | `max N_O` `(s0, s1)` | End `N_O` | `ΔE_B` mean | `∫ S_in dt` mean | `∫ P_η dt` mean | `ΔE_K` mean | `Φ_rec(9)` mean | `max_{t≥1} M_R` mean | `J_max` mean | `δ_eff,min` mean |
|---:|---:|---:|---:|:---:|:---:|:---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0.012 | 1000 | `1.00e-3` | none | `(0, 0)` | `(0, 0)` | `+0.11289` | `0.36391` | `0.36213` | `0.00365` | `0.00571` | `0.01639` | `40.09` | `0.03745` |
| 1 | 0.012 | 2000 | `5.00e-4` | none | `(0, 0)` | `(0, 0)` | `-0.03333` | `0.38487` | `0.24528` | `0.00222` | `0.02047` | `0.01358` | `40.09` | `0.03745` |
| 2 | 0.012 | 4000 | `2.50e-4` | none | `(0, 0)` | `(0, 0)` | `-0.12001` | `0.39764` | `0.16377` | `0.00258` | `0.03132` | `0.01500` | `54.68` | `0.03745` |
| 3 | 0.012 | 8000 | `1.25e-4` | none | `(0, 0)` | `(0, 0)` | `-0.18054` | `0.40514` | `0.10680` | `0.00283` | `0.03468` | `0.01504` | `86.27` | `0.03745` |
| 4 | 0.040 | 1000 | `1.00e-3` | none | `(0, 0)` | `(0, 0)` | `-0.97990` | `1.96251` | `0.66272` | `0.01192` | `0.03108` | `0.03535` | `40.09` | `0.03745` |
| 5 | 0.040 | 2000 | `5.00e-4` | none | `(0, 0)` | `(0, 0)` | `-1.34388` | `2.15912` | `0.47066` | `0.01904` | `0.07566` | `0.04669` | `75.86` | `0.03745` |
| 6 | 0.040 | 4000 | `2.50e-4` | `(8.40, 8.24)` | `(1, 1)` | `(0, 0)` | `-1.54965` | `2.26209` | `0.33391` | `0.02337` | `0.08594` | `0.03880` | `126.57` | `0.03745` |
| 7 | 0.040 | 8000 | `1.25e-4` | `(6.00, 6.64)` | `(2, 2)` | `(2, 2)` | `-1.66406` | `2.30705` | `0.23107` | `0.02959` | `0.09092` | `0.08249` | `185.53` | `0.02752` |

## 5. Physical Findings and Caveats

1. **Inflow-driven plasmoid onset within `t ≤ 9.0`:** Under the fixed Harris sheet and `d_i = 0.006`, increasing `S` alone from `1000` to `8000` at weak inflow (`v_drive = 0.012`) does **not** produce any centerline O-points before `t = 9.0`. Stronger converging inflow (`v_drive = 0.04`) compresses the sheet and produces O-points at `S = 4000` (transient single island appearing at `t = 8.40, 8.24` and exiting by `t = 9.0`) and `S = 8000` (persistent pair appearing at `t = 6.00, 6.64`, `end_N_O = 2`, thinning `δ_eff` from `0.03745` to `0.02752` and driving `J_max` to `172.39` and `198.67`).
2. **Initial diffusion transient dominates `P_B_peak`:** Across all 16 runs, `t_peak = 0.08` (first sample) and `P_B(0.08)` scales with `η₀` (`0.0936 → 0.0185` at `v_drive = 0.012`; `0.0904 → 0.0153` at `v_drive = 0.04`). This reflects initial resistive relaxation of the Harris profile, not an impulsive flare burst. Late-time reconnection activity (`t ≥ 1.0`) is tracked separately via `max_{t≥1} M_R`.
3. **Open-boundary Poynting flux pileup:** For `v_drive = 0.04`, `∫ S_in dt ≈ 1.96–2.31` exceeds `E_B(0) = 0.950135` by more than a factor of 2, so magnetic energy accumulates inside the domain (`ΔE_B < 0`) and `drift` grows up to `1.53`. This is driven boundary work, not a violation of closed-system conservation.
4. **Energy-partition contrast at `S = 8000`:** Increasing `v_drive` from `0.012` to `0.04` raises `Φ_rec(9.0)` by **2.62×**, `∫ P_η dt` by **2.16×**, `ΔE_K` by **10.46×**, and `max_{t≥1} M_R` by **5.48×**.

## 6. Verified References

1. S. K. Antiochos, C. R. DeVore, and J. A. Klimchuk, *A Model for Solar Coronal Mass Ejections*, ApJ **510**, 485–493 (1999), DOI: `10.1086/306563`.
2. H. Ji, W. Daughton, J. Jara-Almonte, A. Le, A. Stanier, and J. Yoo, *Magnetic reconnection in the era of exascale computing and multiscale experiments*, Nature Reviews Physics **4**, 263–282 (2022), `arXiv:2202.09004`.
3. P. F. Wyper, B. J. Lynch, C. R. DeVore, P. Kumar, S. K. Antiochos, and L. K. S. Daldorff, *A Model for Flux Rope Formation and Disconnection in Pseudostreamer Coronal Mass Ejections* (2024), `arXiv:2409.08126`.
4. P. Kumar, J. T. Karpen, P. F. Wyper, D. Lario, S. K. Antiochos, and C. R. DeVore, *Solar Eruption Onset and Particle Acceleration in Nested-Null Topologies* (2025), `arXiv:2509.11326`.
5. P. Kumar, J. T. Karpen, D. Lario, B. J. Lynch, P. F. Wyper, S. K. Antiochos, and P. K. Manoharan, *Breakout/Interchange Reconnection as a driver of Jets, Fast CME, and Solar Energetic Particles* (2026), `arXiv:2608.23362`.
