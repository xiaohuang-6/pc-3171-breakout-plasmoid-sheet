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

## 6. Numerical Dissipation Audit, Rusanov Sensitivity, `S = 16000` Extension, and Reduced Two-Sheet Breakout Mapping

### 6.1 Exact Numerical Dissipation vs. Physical `η₀` and `ν` (`solve.cpp` Lines 447–494)

In the upstream inflow (`ρ₀ = 1.0`, `B₀ = 1.0`, `β₀ = 0.2`, `γ = 5/3`, `c_f = √(7/6) = 1.080123`, `|v| ≈ 0`), `solve.cpp` applies explicit Laplacian stabilization:
- Continuity and internal energy (`ρ, u`, L452–453, L485–486): `(D_ρ + d_rus) ∇²`, with `D_ρ = 2.0×10⁻⁴`.
- Momentum (`m_x, m_y, m_z`, L469–475): `(ν ρ + d_rus) ∇²`, with `ν = 5.0×10⁻⁴`.
- Out-of-plane field `B_z` (L492–494): `d_bz ∇² B_z`, with `d_bz = 0.25 d_rus`.
- In-plane flux `ψ` (L489): **no** Rusanov diffusion (`∂_t ψ = -E_z`, physical `η₀ J_z` only).

| Grid | `rusanov` | `S` | `η₀` | `d_rus` (upstream) | `d_rus / η₀` | `d_rus / ν` | `d_bz` (upstream) | `d_bz / η₀` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `320×640` (orig.) | `0.15` | 4000 | `2.500e-4` | `2.532e-4` | **1.01×** | **0.51×** | `6.329e-5` | 0.25× |
| `320×640` (orig.) | `0.15` | 8000 | `1.250e-4` | `2.532e-4` | **2.03×** | **0.51×** | `6.329e-5` | 0.51× |
| `320×640` (ext.) | `0.05` | 4000 | `2.500e-4` | `8.438e-5` | 0.34× | 0.17× | `2.110e-5` | 0.08× |
| `320×640` (ext.) | `0.05` | 8000 | `1.250e-4` | `8.438e-5` | 0.68× | 0.17× | `2.110e-5` | 0.17× |
| `320×640` (ext.) | `0.05` | 16000 | `6.250e-5` | `8.438e-5` | **1.35×** | 0.17× | `2.110e-5` | 0.34× |
| `640×1280` (queued) | `0.15` | 4000 | `2.500e-4` | `1.266e-4` | 0.51× | 0.25× | `3.164e-5` | 0.13× |
| `640×1280` (queued) | `0.15` | 8000 | `1.250e-4` | `1.266e-4` | 1.01× | 0.25× | `3.164e-5` | 0.25× |

*(Inside the Alfvénic outflow where `|v| ~ 1`, `w_s = |v| + c_f` is roughly `2×` larger than upstream, doubling `d_rus` and `d_bz` locally.)*

### 6.2 Extended Rusanov-Sensitivity and `S = 16000` Runs (`320×640`, `v_drive = 0.04`, `d_i = 0.006`, `ν = 5×10⁻⁴`, seed `31710001`)

Using the parameterized wrapper `data/solve_mhd_ext.cpp.gz` (identical physics and RHS to `solve.cpp.gz`), we tested cutting `rusanov` from `0.15` to `0.05` and `0.00`, and extended to `S = 16000` (`data/ext_*.json.gz`):

| Archive / Setting | `S` | `rusanov` | `t_on` | `max N_O` | `end N_O` | `J_max` | `δ_eff,min` | `Φ_rec(9)` | `max_{t≥1} M_R` | `ΔE_B` | `ΔE_K` |
|---|---:|---:|:---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `results_6.json.gz` (s0) | 4000 | `0.15` | `8.40` | **1** | 0 | 125.50 | 0.03745 | 0.08474 | 0.03406 | −1.55192 | 0.02307 |
| `ext_320_S4000_rus005.json.gz` | 4000 | `0.05` | none | **0** | 0 | 127.83 | 0.03745 | 0.08129 | 0.03418 | −1.64376 | 0.01822 |
| `results_7.json.gz` (s0) | 8000 | `0.15` | `6.00` | **2** | 2 | 172.39 | 0.02699 | 0.08655 | 0.05214 | −1.67363 | 0.02637 |
| `ext_320_S8000_rus005.json.gz` | 8000 | `0.05` | `7.76` | **1** | 1 | 203.01 | 0.02618 | 0.08503 | 0.04389 | −1.76475 | 0.02297 |
| `ext_320_S8000_rus000.json.gz` | 8000 | `0.00` | `8.40` | **1** | 1 | 217.95 | 0.02564 | 0.08301 | 0.05150 | −1.85330 | 0.08581 |
| `ext_320_S16000_rus005.json.gz` | 16000 | `0.05` | `4.48` | **5** | 4 | 262.07 | 0.02200 | 0.11481 | **0.21009** | −1.78335 | 0.03937 |

**Honest key finding:** Global reconnected flux `Φ_rec(9)` at `S = 8000` is robust to **4.1%** across `rus = 0.15 → 0.05 → 0.00` (`0.08655 → 0.08503 → 0.08301`), and sheet thinning sharpens monotonically (`J_max: 172.39 → 203.01 → 217.95`; `δ_eff,min: 0.02699 → 0.02618 → 0.02564`). However, **exact O-point onset times and counts at `320×640` are materially sensitive to Rusanov/`d_bz` stabilization**:
- At `S = 4000`, the marginal transient single island (`t = 8.40` at `rus = 0.15`) **disappears** (`max N_O = 0`) at `rus = 0.05`.
- At `S = 8000`, O-point formation **persists even at `rus = 0.00`** (`max N_O = 1, end N_O = 1`), but onset shifts from `t = 6.00` (`rus = 0.15`, `max N_O = 2`) to `t = 7.76` (`rus = 0.05`, `max N_O = 1`) and `t = 8.40` (`rus = 0.00`, `max N_O = 1`), while `rus = 0.00` introduces elevated grid-scale kinetic-energy noise (`ΔE_K = 0.08581` vs. `0.02297`).
- At `S = 16000` (`rus = 0.05`), the sheet enters a vigorous multi-plasmoid regime (`t_on = 4.48`, `max N_O = 5`, `end N_O = 4`, `N_X = 1`), boosting peak reconnection rate to **`M_R = 0.21009`** (`4.8×` above `S = 8000, rus = 0.05`).
- **Remaining blocker:** Refined `640×1280` runs at `S = 4000, 8000` (~2.64 h each on 128 CPU threads) remain queued and not yet complete.

### 6.3 Reduced Coupled Two-Sheet Breakout Timing Illustration (`data/breakout_two_sheet_ode.py.gz`)

Explicitly **not** a 2.5D multipolar MHD simulation: to map our measured single-sheet reconnection rates `M_R` and onset delays `t_on` onto the physical quantities PC-3171 asks about (rapid-rise onset `t_rise` vs. flare energy-release timing `t_half_E` and total reconnected flare flux `Φ_fl`), `breakout_two_sheet_ode.py.gz` integrates a minimal two-sheet ODE with base rate `M_br = M_fl = 0.01504` (`S = 8000, v_drive = 0.012`), switching the flare sheet to the measured plasmoid-regime rate after delay `t_on` once `v_core ≥ 0.025`:

| Case | `M_fl,plasmoid` | Delay `t_on` | `t_rise` (`v_core ≥ 0.15`) | `t_half_E` (`Φ_fl ≥ 0.5`) | `Φ_fl(80)` |
|---|---:|---:|---:|---:|---:|
| No plasmoids (`S=8000, v=0.012`) | none | none | 22.16 | 33.24 | 1.2032 |
| `S = 8000, rus = 0.05` (s0) | `0.04389` | `7.76` | 22.16 | 28.54 | 2.7585 |
| `S = 8000, rus = 0.15` (s0) | `0.05214` | `6.00` | 22.16 | 26.90 | 3.2684 |
| `S = 16000, rus = 0.05` (s0) | `0.21009` | `4.48` | 22.16 | 23.55 | 12.3580 |

In this reduced coupling, rapid-rise initiation `t_rise` is set by overlying breakout-sheet flux removal before flare plasmoids trigger, whereas flare-sheet plasmoid onset compresses `t_half_E` from `33.24` to `23.55` (`−29.2%`) and amplifies flare flux release by up to `10.3×`.

## 7. Verified References

1. S. K. Antiochos, C. R. DeVore, and J. A. Klimchuk, *A Model for Solar Coronal Mass Ejections*, ApJ **510**, 485–493 (1999), DOI: `10.1086/306563`.
2. H. Ji, W. Daughton, J. Jara-Almonte, A. Le, A. Stanier, and J. Yoo, *Magnetic reconnection in the era of exascale computing and multiscale experiments*, Nature Reviews Physics **4**, 263–282 (2022), `arXiv:2202.09004`.
3. P. F. Wyper, B. J. Lynch, C. R. DeVore, P. Kumar, S. K. Antiochos, and L. K. S. Daldorff, *A Model for Flux Rope Formation and Disconnection in Pseudostreamer Coronal Mass Ejections* (2024), `arXiv:2409.08126`.
4. P. Kumar, J. T. Karpen, P. F. Wyper, D. Lario, S. K. Antiochos, and C. R. DeVore, *Solar Eruption Onset and Particle Acceleration in Nested-Null Topologies* (2025), `arXiv:2509.11326`.
5. P. Kumar, J. T. Karpen, D. Lario, B. J. Lynch, P. F. Wyper, S. K. Antiochos, and P. K. Manoharan, *Breakout/Interchange Reconnection as a driver of Jets, Fast CME, and Solar Energetic Particles* (2026), `arXiv:2608.23362`.
