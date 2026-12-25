# PC-3171 — Single-Sheet Reconnection Rate and Energy Partition Sensitivity in 2.5D Hall-Resistive MHD

**Status:** Partially resolved (`partially_resolved`; `640×1280` refinement runs remain queued/pending).  
**Scope:** Strictly a **single-sheet** inflow-vs-resistivity sensitivity study (`d_i = 0.006`, `bg = 0`, `S ∈ {1000, 2000, 4000, 8000}` + `S = 16000` extension, `v_drive ∈ {0.012, 0.04}`). The concrete PC-3171 quantity constrained here is the **single-sheet normalized reconnection rate** (dominant-X-point `E_z(x_c, y_X)` and reconnected-flux growth rate `dΦ_rec/dt`) and energy partition, which parameterize the reconnection-rate input to an individual breakout or flare current sheet.

## Revisions and Withdrawals (Revision 2)

1. **Onset-threshold and onset-time claims withdrawn:** Because `640×1280` runs (`S = 4000, 8000`, `v_drive = 0.04`) remain queued/pending, all `320×640` O-point onset findings are presented strictly as resolution- and Rusanov-dependent observations. Task 7 (`S = 8000, v_drive = 0.04`) is also corrected from the earlier `"persistent pair"` wording: it is a **single** O-point (`N_O = 1`) from `t = 6.00` (seed `31710001`, 25 samples through `8.96`) and `t = 6.64` (seed `31710098`, 23 samples through `8.64`), with a second O-point appearing **only at `t = 9.00`** (1 sample) and **`t = 8.72..9.00`** (5 samples).
2. **Reconnection-rate diagnostic fixed:** All six key runs were rerun bit-identically (`max_abs_diff = 0.0`) with `data/solve_mhd_diag.cpp.gz` to record dominant-X-point `E_z(x_c, y_X)` (`x_c = +0.5 Δx = 0.0015625`), its Ohm's-law decomposition `(E_res, E_hall, E_mot)`, and `dΦ_rec/dt` with explicit reference points `(y_min, y_max)`. Legacy `M_R = max_y |E_z|` is dominated by motional `-(v × B)_z` (`69.7%` motional + `27.5%` Hall at `S = 16000, rus = 0.05`, reaching `0.21009` vs. `E_z(x_c, y_X) = 0.04799` and `max dΦ_rec/dt = 0.04606`). The earlier `M_R`-based `5.48×` and `4.79×` ratios are withdrawn and replaced.
3. **Breakout timing and energy-release conclusions withdrawn:** The earlier reduced two-sheet ODE compared `v_drive = 0.012` against `0.04`, used `M_R`, and restricted plasmoids to the flare sheet. Its `t_rise`, `t_half_E` (`−29.2%`), and `Φ_fl` (`10.3×`) claims are **withdrawn**. `data/breakout_two_sheet_ode.py.gz` now runs only an illustrative **matched-inflow (`v_drive = 0.04, rus = 0.05`)**, both-sheets check with corrected `E_z(x_c, y_X)` / `dΦ_rec/dt` rates (where `S = 8000` leaves `t_half_E` unchanged).

## What this submission establishes

1. **Corrected strong- vs. weak-inflow reconnection-rate and energy contrast at `S = 8000` (`v_drive = 0.04` vs. `0.012`, `rus = 0.15`):**
   - Two-seed means: `Φ_rec(9.0)` **2.62×**, `r_full` **2.65×**, `r_49` **2.75×**, `r_89` **2.81×**, `max_{t≥1} dΦ_rec/dt` **3.16×**, `∫ P_η dt` **2.16×**, `ΔE_K` **10.46×**.
   - Single-seed (`31710001`) dominant-X-point `E_z(x_c, y_X)`: **`0.03056` vs. `0.01192` (`2.56×`)**; `max dΦ_rec/dt`: **`0.02669` vs. `0.00983` (`2.71×`)**.
2. **Corrected `S = 16000` vs. `S = 8000` / `S = 4000` (`320×640, v_drive = 0.04, rus = 0.05`, seed `31710001`):**
   - `S = 16000` vs. `S = 8000`: `E_z(x_c, y_X)` **`0.04799 / 0.03565 = 1.35×`**, `max dΦ_rec/dt` **`0.04606 / 0.03243 = 1.42×`** (NOT `4.79×`).
   - `S = 16000` vs. `S = 4000` (no legacy `N_O`): `E_z(x_c, y_X)` **`1.43×`**, `max dΦ_rec/dt` **`1.60×`**.
3. **Flux pileup vs. net magnetic-energy loss (open, driven boundary):** Only `v_drive = 0.012, S = 1000` has `ΔE_B > 0` (`+0.11289`); the other 7 cases accumulate magnetic energy (`ΔE_B < 0`, down to `-1.66406`).
4. **Numerical dissipation audit (`solve.cpp` L447–494, `c_f = 1.080123`):** At `320×640, rusanov = 0.15`, `d_rus = 2.532e-4` (`1.01×, 2.03× η₀` at `S = 4000, 8000`; `0.51× ν`) and `d_bz = 6.329e-5`; at `rus = 0.05`, `d_rus = 8.438e-5` (`0.34×, 0.68×, 1.35× η₀` at `S = 4k, 8k, 16k`). Global `Φ_rec(9)` at `S = 8000` stays within `4.1%` across `rus = 0.15 → 0.05 → 0.00`, while legacy 2-cell O-point onset/counts vary strongly (`S = 4000` drops `1 → 0`; `S = 8000` delays `6.00 → 7.76 → 8.40`).

## What this submission does NOT resolve

- Multipolar magnetic breakout geometry, overlying coronal null point, two-sheet coupling, core flux-rope eruption timing, or CME/SEP acceleration.
- Completed `640×1280` grid-refinement runs (still queued/pending), established plasmoid onset thresholds/times, nonzero guide field, anomalous/hyper-resistivity closures, or coronal `S ~ 10¹²`.

## Reproducible Verification

```bash
./verify.sh
```

Pure Python 3 stdlib (zero external dependencies). Checks SHA-256 digests for all **23** `.gz` artifacts in `data/`, verifies every shard metric, confirms bit-identicality of all 6 `diag_*.json.gz` reruns against the archived series, verifies `|N_O - N_X| ≤ 1` for persistence counts, prints corrected `E_z(x_c, y_X)` and `dΦ_rec/dt` ratios, and runs the matched-inflow ODE sensitivity check. Expected stdout is recorded in [check_output.txt](check_output.txt).

## Repository Layout

- `README.md`, `proof.md`, `log.md`, `candidate.json`
- `verify.py`, `verify.sh`, `check_output.txt`
- `data/` — `problem.json.gz`, `results_0..7.json.gz`, `ext_*.json.gz`, `diag_*.json.gz`, `solve.cpp.gz`, `solve_mhd_ext.cpp.gz`, `solve_mhd_diag.cpp.gz`, `breakout_two_sheet_ode.py.gz`, `manifest.json`
