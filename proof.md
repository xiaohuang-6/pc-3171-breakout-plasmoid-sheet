# PC-3171 — Analysis, Model Equations, and Verified Quantitative Results

## 1. Problem Context, Scope, and Revision-2 Corrections

PC-3171 asks how much plasmoid-mediated reconnection in the breakout and flare current sheets changes the timing of rapid rise, the feedback between the two sheets and the rising core flux rope, and the time-dependent transfer of magnetic energy to plasma and to the eruption in magnetic breakout solar eruptions (Antiochos, DeVore, & Klimchuk 1999, DOI `10.1086/306563`; Ji et al. 2022, `arXiv:2202.09004`; Wyper et al. 2024, `arXiv:2409.08126`; Kumar et al. 2025, `arXiv:2509.11326`; Kumar et al. 2026, `arXiv:2608.23362`).

**This submission is a strictly scoped single-sheet partial result (`partially_resolved`).** Specifically, the single PC-3171 quantity it constrains is the **single-sheet normalized reconnection rate** (`E_z(x_c, y_X)` at the dominant X-point and reconnected-flux growth rate `dΦ_rec/dt`) and magnetic-to-plasma energy partition as functions of Lundquist number `S` and converging inflow `v_drive` at fixed ion inertial length `d_i = 0.006`. Those rates serve as local input parameters to an individual breakout or flare current sheet. It does **not** simulate a multipolar breakout configuration, two-sheet coupling, core flux-rope eruption timing, or CME/SEP acceleration.

**Explicit revisions / withdrawals from earlier revision:**
1. **Onset-threshold and onset-time claims withdrawn:** Refined `640×1280` runs at `S = 4000, 8000` (`v_drive = 0.04`) remain queued/pending and cannot complete yet. All `320×640` O-point onset results are therefore presented strictly as **resolution- and Rusanov-dependent observations**, not established physical onset thresholds or onset times. In addition, the earlier wording `"persistent pair"` for task 7 (`S = 8000, v_drive = 0.04`) is corrected: it is a **single** O-point (`N_O = 1`) from `t = 6.00` (seed `31710001`, 25 samples through `8.96`) and `t = 6.64` (seed `31710098`, 23 samples through `8.64`), with a second O-point (`N_O = 2`) appearing **only at `t = 9.00`** (seed `31710001`, 1 sample) and **`t = 8.72..9.00`** (seed `31710098`, 5 samples).
2. **Reconnection-rate diagnostic corrected:** `M_R = max_y |E_z(x_c, y)| / (B₀ v_A)` picks up the motional electric field `-(v × B)_z` of moving islands and outflows (for example, `69.7%` motional + `27.5%` Hall in `S = 16000, rus = 0.05` and `85.5%` motional at the outflow boundary in `S = 8000, v = 0.04, rus = 0.15` seed `31710001`). All six key runs were rerun bit-identically (`max_abs_diff = 0.0`) with `data/solve_mhd_diag.cpp.gz` to record `E_z(x_c, y_X)` at the dominant X-point, its Ohm's-law decomposition `(res, hall, mot)`, and `dΦ_rec/dt` with explicit reference points. The earlier `M_R`-based ratios (`5.48×` and `4.79×`) are withdrawn and replaced below.
3. **Breakout timing and energy-release conclusions withdrawn:** The earlier reduced two-sheet ODE compared a `v_drive = 0.012` baseline against `v_drive = 0.04` runs, used motional-contaminated `M_R`, and restricted plasmoids to the flare sheet. Those `t_rise`, `t_half_E` (`33.24 → 28.54 → 23.55`, `−29.2%`), and `Φ_fl(80)` (`10.3×`) conclusions are **withdrawn**. Section 6.4 records only a matched-inflow (`v_drive = 0.04, rus = 0.05`), both-sheets sensitivity check using corrected `E_z(x_c, y_X)` and `dΦ_rec/dt` inputs, explicitly not as a physical breakout timing prediction.

## 2. Governing Equations and Numerical Setup

The archived solver (`data/solve.cpp.gz`) evolves `(ρ, m_x, m_y, m_z, u, ψ, B_z)` in 2D (`L_x = 1.0`, `L_y = 2.0`, `n_x = 320`, `n_y = 640`, two ghost cells per side) with exact `∇·B = 0` via `B = (∂_y ψ, -∂_x ψ, B_z)` and `J = ∇ × B = (∂_y B_z, -∂_x B_z, -∇²ψ)`:

- Generalized Ohm's law (`η_anom = 0`, `η_H = 0` for all PC-3171 runs): `E = -(v × B) + (d_i / ρ)(J × B) + η₀ J`.
- Induction equations: `∂_t ψ = -E_z`, `∂_t B_z = -(∂_x E_y - ∂_y E_x)` (plus grid-scale stabilizing diffusion `d_bz = 0.25 d_rus` on `B_z`).
- Initial equilibrium: Harris current sheet with half-width `w₀ = 0.025`, `B₀ = 1.0`, `B_{z,0} = 0.0`, `ρ₀ = 1.0`, `ρ_c = 0.5`, upstream `β₀ = 0.2`, `γ = 5/3`, kinematic viscosity `ν = 5 × 10⁻⁴`, mass diffusion `D_ρ = 2 × 10⁻⁴`, localized central perturbation `ε_pert = 0.015 cos(2πy/L_y)`, and 12-mode random tearing seed `ε_noise = 0.002`.
- Boundaries: converging inflow `v_drive · tanh(t) · exp(-(2y/L_y)⁶)` at `x = ±L_x/2`; open outflow with reverse-flow clamp at `y = ±L_y/2`.
- Time integration: SSP-RK3 with `CFL = 0.35`, local Rusanov stabilization factor `0.15` (original sweep), `t_end = 9.0`, `diag_dt = 0.08` (`114` samples, `270,900` steps per run).
- Fixed parameters across all 8 shards (`task_id = 0..7`): `d_i = 0.006`, `bg = 0.0`, `η_anom = 0.0`, `η_H = 0.0`, seeds `{31710001, 31710098}`.
- Swept parameters: `v_drive = 0.012` (tasks `0–3`), `0.04` (tasks `4–7`); `η₀ = 10⁻³ / 2^(task_id mod 4)` (`S = 1/η₀ ∈ {1000, 2000, 4000, 8000}`).

Note on solver metadata: `solve.cpp` prints a hardcoded `"label": "paired_hall_control"` for `nx > 100`, even though `FLUID_PC=3171` fixes `d_i = 0.006` and varies `v_drive` and `η₀`. All parameter values in `results_*.json.gz` reflect the actual runtime settings.

## 3. Diagnostic Definitions (Including Corrected Reconnection Rate)

All centerline diagnostics are evaluated along the legacy column `i_c = NG + n_x/2`, i.e. **`x_c = +0.5 Δx = +0.0015625`** at `320×640`. Linear interpolation to exact `x = 0` (`Phi_rec_x0`) agrees with `Phi_rec` to `≤ 10⁻¹¹` across all six diagnostic reruns.

- **Reconnected flux & growth rates:** `Φ_rec(t) = ψ(x_c, y_max, t) - ψ(x_c, y_min, t)`, where `(y_min, y_max)` are the centerline locations of the global minimum and maximum of `ψ(x_c, y, t)` (recorded explicitly in `diag_*.json.gz`). We report `r_full = (Φ_rec(9) - Φ_rec(0)) / 9`, OLS slopes `r_49` (`t ∈ [4, 9]`) and `r_89` (`t ∈ [8, 9]`), and `max_{t≥1} dΦ_rec/dt` (finite-difference growth rate between consecutive diagnostic samples).
- **Dominant-X-point electric field `E_z(x_c, y_X)`:** Electric field evaluated at the deepest interior local minimum of `ψ(x_c, y)` surviving persistence cancellation at `τ = 5 × 10⁻⁵` (identical to `y_min` in all six diagnostic reruns, `max|ez_psimin - ez_domX| = 0.0`), decomposed exactly into `E_res = η_eff J_z`, `E_hall = (d_i/ρ)(J × B)_z`, and `E_mot = -(v × B)_z`.
- **Legacy `M_R = max_y |E_z(x_c, y)| / (B₀ v_A)`:** Retained in tables solely for backward audit because it is strongly contaminated by motional `-(v × B)_z` at moving islands and outflow boundaries.
- **Legacy 2-cell O-point count `N_O` vs. persistence count `(N_X, N_O)_{p5e5}`:** The legacy solver required `Δψ > 0.002 B₀ w₀ = 5 × 10⁻⁵` within two cells (`dy = 0.003125`), missing smooth extrema (and allowing `N_O > N_X + 1`). `solve_mhd_diag.cpp.gz` adds a grid-independent 1D adjacent-pair persistence cancellation count that guarantees `|N_O - N_X| ≤ 1` at every sample and threshold `τ ∈ {5×10⁻⁵, 10⁻⁴, 5×10⁻⁴}`.
- **Energies & sheet thickness:** `E_B`, `E_K`, `E_th`, `E_tot`, `P_B = -dE_B/dt`, `P_η = ∫ η₀ J² dA`, `S_in` (boundary Poynting flux), `δ_eff = (∫|J_z|dA)² / (2 L_y ∫ J_z² dA)`, `drift = (E_tot(t) - E_tot(0)) / E_tot(0)`.

## 4. Verified Results Across All 8 Original Shards (16 Runs, `320×640, rus = 0.15`)

Every run completed `t_end = 9.0` with `270,900` steps, `114` finite samples, and `converged_ok = true`. `E_B(0) = 0.950135` and `P_η(0)/η₀ = 106.8083` across all 16 runs.

| Task | `v_drive` | `S` | `η₀` | Legacy `first N_O` `(s0, s1)` | Legacy `max N_O` | Legacy `end N_O` | `ΔE_B` mean | `∫ S_in dt` | `∫ P_η dt` | `ΔE_K` | `Φ_rec(9)` | `max_{t≥1} dΦ/dt` | `r_49` | `r_89` | Legacy `M_R` (audit) | `J_max` | `δ_eff,min` |
|---:|---:|---:|---:|:---:|:---:|:---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0.012 | 1000 | `1.00e-3` | none | `(0, 0)` | `(0, 0)` | `+0.11289` | `0.36391` | `0.36213` | `0.00365` | `0.00571` | `0.00087` | `0.00069` | `0.00073` | `0.01639` | `40.09` | `0.03745` |
| 1 | 0.012 | 2000 | `5.00e-4` | none | `(0, 0)` | `(0, 0)` | `-0.03333` | `0.38487` | `0.24528` | `0.00222` | `0.02047` | `0.00703` | `0.00341` | `0.00603` | `0.01358` | `40.09` | `0.03745` |
| 2 | 0.012 | 4000 | `2.50e-4` | none | `(0, 0)` | `(0, 0)` | `-0.12001` | `0.39764` | `0.16377` | `0.00258` | `0.03132` | `0.01048` | `0.00555` | `0.00955` | `0.01500` | `54.68` | `0.03745` |
| 3 | 0.012 | 8000 | `1.25e-4` | none | `(0, 0)` | `(0, 0)` | `-0.18054` | `0.40514` | `0.10680` | `0.00283` | `0.03468` | `0.00961` | `0.00641` | `0.00905` | `0.01504` | `86.27` | `0.03745` |
| 4 | 0.040 | 1000 | `1.00e-3` | none | `(0, 0)` | `(0, 0)` | `-0.97990` | `1.96251` | `0.66272` | `0.01192` | `0.03108` | `0.01669` | `0.00472` | `0.01270` | `0.03535` | `40.09` | `0.03745` |
| 5 | 0.040 | 2000 | `5.00e-4` | none | `(0, 0)` | `(0, 0)` | `-1.34388` | `2.15912` | `0.47066` | `0.01904` | `0.07566` | `0.02942` | `0.01362` | `0.02707` | `0.04669` | `75.86` | `0.03745` |
| 6 | 0.040 | 4000 | `2.50e-4` | `(8.40, 8.24)` | `(1, 1)` | `(0, 0)` | `-1.54965` | `2.26209` | `0.33391` | `0.02337` | `0.08594` | `0.02864` | `0.01623` | `0.02626` | `0.03880` | `126.57` | `0.03745` |
| 7 | 0.040 | 8000 | `1.25e-4` | `(6.00, 6.64)` | `(2, 2)` | `(2, 2)` | `-1.66406` | `2.30705` | `0.23107` | `0.02959` | `0.09092` | `0.03041` | `0.01762` | `0.02542` | `0.08249` | `185.53` | `0.02752` |

*(All values verified directly against `check_output.txt` produced by `./verify.sh`.)*

## 5. Physical Findings and Caveats

1. **Resolution- and Rusanov-dependent `320×640` legacy O-point observations (onset claims withdrawn):** Under the legacy 2-cell check at `320×640, rus = 0.15`, tasks `0–5` yield `max N_O = 0`; task `6` (`S = 4000, v_drive = 0.04`) produces a transient single O-point (`t = 8.40, 8.24; end N_O = 0`) that **disappears** when `rus = 0.05`; and task `7` (`S = 8000, v_drive = 0.04`) produces a **single** O-point from `t = 6.00` (seed `31710001`, 25 samples through `8.96`) and `t = 6.64` (seed `31710098`, 23 samples through `8.64`), with a second O-point appearing **only at `t = 9.00`** (1 sample) and **`t = 8.72..9.00`** (5 samples). Because `640×1280` runs remain queued, no physical onset-threshold or onset-time claim is made.
2. **Initial diffusion transient dominates `P_B_peak`:** Across all 16 runs, `t_peak = 0.08` (first sample), scaling with `η₀` (`P_η(0)/η₀ = 106.8083`).
3. **Open-boundary Poynting flux pileup:** For `v_drive = 0.04`, `∫ S_in dt ≈ 1.96–2.31 > E_B(0) = 0.950135`, so `ΔE_B < 0` and `drift` grows up to `1.53`.
4. **Corrected strong- vs. weak-inflow contrast at `S = 8000` (`v_drive = 0.04` vs. `0.012`, `rus = 0.15`):**
   - Two-seed means: `Φ_rec(9)` **2.62×**, `r_full` **2.65×**, `r_49` **2.75×**, `r_89` **2.81×**, `max_{t≥1} dΦ_rec/dt` **3.16×**, `∫ P_η dt` **2.16×**, `ΔE_K` **10.46×**.
   - Single-seed (`31710001`) dominant-X-point `E_z(x_c, y_X)`: **`2.56×`** (`0.03056 / 0.01192`), `max_{t≥1} dΦ_rec/dt`: **`2.71×`** (`0.02669 / 0.00983`).
   - The earlier `5.48×` ratio came from motional-field-contaminated `M_R = max_y |E_z|` (up to `85.5%` motional at the outflow wall in task `7` seed `31710001`) and is withdrawn.

## 6. Numerical Dissipation Audit, Corrected Reconnection-Rate Diagnostics, and Matched-Inflow Check

### 6.1 Exact Numerical Dissipation vs. Physical `η₀` and `ν` (`solve.cpp` Lines 447–494)

In the upstream inflow (`ρ₀ = 1.0`, `B₀ = 1.0`, `β₀ = 0.2`, `γ = 5/3`, `c_f = √(7/6) = 1.080123`, `|v| ≈ 0`), `solve.cpp` applies explicit Laplacian stabilization: `(D_ρ + d_rus) ∇²` on `ρ, u` (`D_ρ = 2.0×10⁻⁴`), `(ν ρ + d_rus) ∇²` on `m_x, m_y, m_z` (`ν = 5.0×10⁻⁴`), `d_bz = 0.25 d_rus` on `B_z`, and **no** Rusanov term on `ψ`.

| Grid | `rusanov` | `S` | `η₀` | `d_rus` (upstream) | `d_rus / η₀` | `d_rus / ν` | `d_bz` (upstream) | `d_bz / η₀` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `320×640` (orig.) | `0.15` | 4000 | `2.500e-4` | `2.532e-4` | **1.01×** | **0.51×** | `6.329e-5` | 0.25× |
| `320×640` (orig.) | `0.15` | 8000 | `1.250e-4` | `2.532e-4` | **2.03×** | **0.51×** | `6.329e-5` | 0.51× |
| `320×640` (ext.) | `0.05` | 4000 | `2.500e-4` | `8.438e-5` | 0.34× | 0.17× | `2.110e-5` | 0.08× |
| `320×640` (ext.) | `0.05` | 8000 | `1.250e-4` | `8.438e-5` | 0.68× | 0.17× | `2.110e-5` | 0.17× |
| `320×640` (ext.) | `0.05` | 16000 | `6.250e-5` | `8.438e-5` | **1.35×** | 0.17× | `2.110e-5` | 0.34× |
| `640×1280` (queued) | `0.15` | 4000 | `2.500e-4` | `1.266e-4` | 0.51× | 0.25× | `3.164e-5` | 0.13× |
| `640×1280` (queued) | `0.15` | 8000 | `1.250e-4` | `1.266e-4` | 1.01× | 0.25× | `3.164e-5` | 0.25× |

### 6.2 Extended Rusanov-Sensitivity and `S = 16000` Runs (`320×640`, `v_drive = 0.04`, `d_i = 0.006`, seed `31710001`)

| Archive / Setting | `S` | `rusanov` | Legacy `t_on` | Legacy `max/end N_O` | `J_max` | `Φ_rec(9)` | `max dΦ/dt` | Legacy `M_R` (audit) | `ΔE_B` | `ΔE_K` |
|---|---:|---:|:---:|:---:|---:|---:|---:|---:|---:|---:|
| `results_6.json.gz` (s0) | 4000 | `0.15` | `8.40` | `1 / 0` | 125.50 | 0.08474 | 0.02835 | 0.03406 | −1.55192 | 0.02307 |
| `ext_320_S4000_rus005.json.gz` | 4000 | `0.05` | none | `0 / 0` | 127.83 | 0.08129 | 0.02871 | 0.03418 | −1.64376 | 0.01822 |
| `results_7.json.gz` (s0) | 8000 | `0.15` | `6.00` | `2 / 2` | 172.39 | 0.08655 | 0.02669 | 0.05214 | −1.67363 | 0.02637 |
| `ext_320_S8000_rus005.json.gz` | 8000 | `0.05` | `7.76` | `1 / 1` | 203.01 | 0.08503 | 0.03243 | 0.04389 | −1.76475 | 0.02297 |
| `ext_320_S8000_rus000.json.gz` | 8000 | `0.00` | `8.40` | `1 / 1` | 217.95 | 0.08301 | 0.03483 | 0.05150 | −1.85330 | 0.08581 |
| `ext_320_S16000_rus005.json.gz` | 16000 | `0.05` | `4.48` | `5 / 4` | 262.07 | 0.11481 | 0.04606 | 0.21009 | −1.78335 | 0.03937 |

Global `Φ_rec(9)` at `S = 8000` varies by **4.1%** across `rus = 0.15 → 0.05 → 0.00`, whereas exact legacy O-point onset/counts vary substantially (`S = 4000` drops `1 → 0`; `S = 8000` shifts `6.00 → 7.76 → 8.40` and `rus = 0.00` shows grid-scale `ΔE_K = 0.08581`). Refined `640×1280` runs at `S = 4000, 8000` remain queued/pending.

### 6.3 Direct Dominant-X-Point `E_z(x_c, y_X)` vs. Motional-Contaminated `M_R` (`solve_mhd_diag.cpp.gz`)

All six diagnostic reruns reproduce the archived legacy series bit-identically (`max_abs_diff = 0.0`, `x_c = +0.0015625`, `max|Φ_rec - Φ_rec_x0| ≤ 10⁻¹¹`, `|N_O - N_X| ≤ 1` in `114/114` samples):

| Diagnostic Archive (`seed = 31710001`) | `max E_z(x_c, y_X)` (`t, y_X`) | `(E_res, E_hall, E_mot)` at `y_X` | `max dΦ/dt` (`t`) | Legacy `max M_R` (`t, y_mr`) | `|E_mot| / |E_z|` at `y_mr` | `p5e5` max `(N_X, N_O)` |
|---|---:|:---:|---:|---:|---:|:---:|
| `diag_S8000_v012_r015.json.gz` | `0.01192` (`9.00, -0.8953`) | `(+0.0106, +0.0002, +0.0012)` | `0.00983` (`9.00`) | `0.01493` (`9.00, -0.4766`) | **67.2%** | `(3, 2)` |
| `diag_S4000_v04_r015.json.gz` | `0.03371` (`9.00, +0.5953`) | `(+0.0313, +0.0002, +0.0021)` | `0.02835` (`9.00`) | `0.03406` (`9.00, +0.4734`) | `18.0%` | `(2, 1)` |
| `diag_S4000_v04_r005.json.gz` | `0.03363` (`9.00, +0.5547`) | `(+0.0318, +0.0004, +0.0015)` | `0.02871` (`9.00`) | `0.03418` (`9.00, +0.4297`) | `38.1%` | `(2, 1)` |
| `diag_S8000_v04_r015.json.gz` | `0.03056` (`9.00, -0.3109`) | `(+0.0212, +0.0017, +0.0076)` | `0.02669` (`9.00`) | `0.05214` (`6.32, -0.9984`) | **85.5%** | `(4, 3)` |
| `diag_S8000_v04_r005.json.gz` | `0.03565` (`9.00, -0.3703`) | `(+0.0248, +0.0021, +0.0087)` | `0.03243` (`9.00`) | `0.04389` (`9.00, -0.2516`) | **52.2%** | `(3, 2)` |
| `diag_S16000_v04_r005.json.gz` | `0.04799` (`8.72, -0.5047`) | `(+0.0162, +0.0061, +0.0257)` | `0.04606` (`8.72`) | `0.21009` (`8.80, -0.7422`) | **69.7%** | `(5, 6)` |

In `S = 16000, rus = 0.05`, the `M_R = 0.21009` spike at `y = -0.7422` is `69.7%` motional (`-0.14634`) and `27.5%` Hall (`-0.05768`) at a moving island (`v_y = -0.3409, B_x = +0.4276`), overstating the true dominant-X-point rate (`0.04799`) and flux growth rate (`0.04606`) by **`4.4–4.6×`**. Replacing `M_R` yields:
- **`S = 16000 / S = 8000` (`v_drive = 0.04, rus = 0.05`, s0):** `E_z(y_X)` ratio **`1.35×`**, `max dΦ_rec/dt` ratio **`1.42×`** (replacing the withdrawn `4.79×` `M_R` ratio).
- **`S = 16000 / S = 4000` (`v_drive = 0.04, rus = 0.05`, s0):** `E_z(y_X)` ratio **`1.43×`**, `max dΦ_rec/dt` ratio **`1.60×`**.
- **`S = 8000`, `v_drive = 0.04 / 0.012` (`rus = 0.15`, s0):** `E_z(y_X)` ratio **`2.56×`**, `max dΦ_rec/dt` ratio **`2.71×`** (two-seed mean `max dΦ_rec/dt`: **`3.16×`**, replacing the withdrawn `5.48×` `M_R` ratio).

Note also that under the grid-independent persistence count (`τ = 5 × 10⁻⁵`), even the `v_drive = 0.012, S = 8000` run already contains smooth primary X/O-points seeded by `cos(2πy/L_y)` plus a late secondary island at `t = 9.00` (`(N_X, N_O) = (3, 2)`), confirming that the legacy 2-cell `N_O` count only detects sufficiently steep islands.

### 6.4 Matched-Inflow Two-Sheet ODE Sensitivity Check (Withdrawn as a Physical Claim)

The earlier breakout timing (`t_rise = 22.16`, `t_half_E: 33.24 → 28.54 → 23.55`, `−29.2%`, `Φ_fl(80)` `10.3×`) conclusions are **withdrawn** because they mixed `v_drive = 0.012` and `0.04`, used `M_R`, and restricted plasmoids to the flare sheet. Purely as an illustrative check, `data/breakout_two_sheet_ode.py.gz` evaluates **matched inflow (`v_drive = 0.04, rus = 0.05`)** with plasmoid-regime rates allowed on **both** sheets:

| Rate Metric | `S = 4000` (no legacy `N_O`, baseline) | `S = 8000` (both sheets, delay `7.76`) | `S = 16000` (both sheets, delay `4.48`) |
|---|---:|---:|---:|
| `E_z(x_c, y_X)` (`0.03363, 0.03565, 0.04799`) | `t_rise=10.39, t_half_E=14.86, Φ_fl=2.6907` | `t_rise=10.30, t_half_E=14.86, Φ_fl=2.8193` | `t_rise=8.90, t_half_E=13.97, Φ_fl=3.6683` |
| `max dΦ_rec/dt` (`0.02871, 0.03243, 0.04606`) | `t_rise=12.04, t_half_E=17.41, Φ_fl=2.2965` | `t_rise=11.67, t_half_E=17.41, Φ_fl=2.5295` | `t_rise=9.55, t_half_E=15.55, Φ_fl=3.4680` |

At matched inflow, `S = 8000` produces **no change in `t_half_E`** (`14.86` / `17.41`) and only `+4.8%`–`+10.1%` in `Φ_fl(80)`; even `S = 16000` yields only `−6.0%`–`−10.7%` in `t_half_E`. This confirms that the repository should be interpreted strictly as a **single-sheet reconnection-rate study**, not as a breakout eruption timing prediction.

## 7. Verified References

1. S. K. Antiochos, C. R. DeVore, and J. A. Klimchuk, *A Model for Solar Coronal Mass Ejections*, ApJ **510**, 485–493 (1999), DOI: `10.1086/306563`.
2. H. Ji, W. Daughton, J. Jara-Almonte, A. Le, A. Stanier, and J. Yoo, *Magnetic reconnection in the era of exascale computing and multiscale experiments*, Nature Reviews Physics **4**, 263–282 (2022), `arXiv:2202.09004`.
3. P. F. Wyper, B. J. Lynch, C. R. DeVore, P. Kumar, S. K. Antiochos, and L. K. S. Daldorff, *A Model for Flux Rope Formation and Disconnection in Pseudostreamer Coronal Mass Ejections* (2024), `arXiv:2409.08126`.
4. P. Kumar, J. T. Karpen, P. F. Wyper, D. Lario, S. K. Antiochos, and C. R. DeVore, *Solar Eruption Onset and Particle Acceleration in Nested-Null Topologies* (2025), `arXiv:2509.11326`.
5. P. Kumar, J. T. Karpen, D. Lario, B. J. Lynch, P. F. Wyper, S. K. Antiochos, and P. K. Manoharan, *Breakout/Interchange Reconnection as a driver of Jets, Fast CME, and Solar Energetic Particles* (2026), `arXiv:2608.23362`.
