# PC-3171 — Single-Sheet Plasmoid Onset and Energy Partition Sensitivity in 2.5D Hall-Resistive MHD

**Status:** Partially resolved (`partially_resolved`).  
**Scope:** Controlled single-sheet inflow-vs-resistivity sensitivity study (`d_i = 0.006`, `bg = 0`, `S ∈ {1000, 2000, 4000, 8000}`, `v_drive ∈ {0.012, 0.04}`).

## What this submission establishes

Using 16 completed 2.5D compressible resistive + Hall-MHD simulations (4 Lundquist numbers × 2 imposed converging inflow speeds × 2 random multi-mode tearing seeds, `320 × 640` grid, `Lx = 1.0`, `Ly = 2.0`, `t_end = 9.0`, `diag_dt = 0.08`, `270,900` SSP-RK3 steps per run, all `converged_ok = true`), this artifact quantifies when centerline O-points (plasmoids) emerge and how magnetic-energy conversion, Poynting flux pileup, and late-time reconnection rate scale with inflow speed and resistivity:

1. **O-point (plasmoid) onset threshold within `t ≤ 9.0`:**
   - Weak inflow (`v_drive = 0.012`): **no O-points** across all `S = 1000–8000` (8/8 runs have `max_N_O = 0`).
   - Strong inflow (`v_drive = 0.04`): **no O-points** at `S = 1000, 2000`; a **transient single O-point** at `S = 4000` (`t = 8.40`, `8.24`; `max_N_O = 1`, `end_N_O = 0`); and a **persistent pair of O-points** at `S = 8000` (`t = 6.00`, `6.64`; `max_N_O = 2`, `end_N_O = 2`).
2. **Flux pileup vs. net magnetic-energy loss (open, driven boundary):**
   - Only the weakest-drive, highest-resistivity case (`v_drive = 0.012, S = 1000`) shows net magnetic-energy loss (`ΔE_B = +0.11289`). In the other 7 parameter settings, time-integrated Poynting flux `∫ S_in dt` exceeds resistive losses, producing net magnetic-energy **gain** inside the box (`ΔE_B < 0`, down to `-1.66406` at `v_drive = 0.04, S = 8000`).
3. **Strong vs. weak inflow at `S = 8000` (`eta0 = 1.25 × 10⁻⁴`):**
   - Reconnected flux `Φ_rec(9.0)`: `0.09092` vs. `0.03468` (**2.62×**).
   - Time-integrated Ohmic heating `∫ P_η dt`: `0.23107` vs. `0.10680` (**2.16×**).
   - Kinetic-energy gain `ΔE_K`: `0.02959` vs. `0.00283` (**10.46×**).
   - Late-time peak reconnection rate `max_{t≥1} M_R`: `0.08249` vs. `0.01504` (**5.48×**).

## What this submission does NOT resolve

This is a **single-sheet** sensitivity experiment. It does **not** include:
- A multipolar magnetic breakout geometry or overlying coronal null point.
- Coupled breakout + flare two-sheet feedback or a rising core flux rope.
- Eruption onset timing relative to CME acceleration, shock formation, or SEP injection.
- Grid-refinement convergence, anomalous/hyper-resistive closures, nonzero guide field, or coronal Lundquist numbers (`S ~ 10¹²`).

## Important interpretive notes

- `P_B_peak` occurs at `t = 0.08` (the first diagnostic step) in all 16 runs and scales linearly with `η₀` (`P_η(0) / η₀ = 106.8083`). It is the **initial Harris-sheet Ohmic diffusion transient**, not a plasmoid-driven flare peak.
- `drift = (E_tot(t) - E_tot(0)) / E_tot(0)` is large in the driven cases because the domain is **open and externally driven** (`∫ S_in dt = 1.96–2.31` at `v_drive = 0.04`, compared to `E_B(0) = 0.950135`).
- In the raw solver output JSON files, `"label": "paired_hall_control"` is a hardcoded string emitted by `solve.cpp` for `nx > 100`; the actual `FLUID_PC=3171` sweep holds `d_i = 0.006` fixed and varies `v_drive` and `eta0`.
- `solve.cpp` uses only standard C++17 headers and OpenMP (no FFTW3 dependency).

## Reproducible Verification

Run the pure Python 3 stdlib verifier (zero external dependencies):

```bash
./verify.sh
```

Expected output is recorded in [check_output.txt](check_output.txt).

## Repository Layout

- `README.md` — overview, scope, and reproduction instructions
- `proof.md` — detailed mathematical model, diagnostics, verified results table, and limitations
- `log.md` — preparation and verification log
- `candidate.json` — machine-readable summary of verified claims and scope limits
- `verify.py`, `verify.sh` — self-contained stdlib integrity and metric verifier
- `check_output.txt` — deterministic stdout of `./verify.sh`
- `data/` — lossless gzipped `problem.json.gz`, `results_0.json.gz`–`results_7.json.gz`, comment-sanitized `solve.cpp.gz`, and `manifest.json`
