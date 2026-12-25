# PC-3171 Preparation and Verification Log

- Archived `problem.json.gz` (lossless gzip of problem metadata).
- Archived `results_0.json.gz` through `results_7.json.gz` (lossless gzip of all 8 completed shards, 2 seeds each, 16 runs total).
- Archived `solve.cpp.gz` (two comment-only lines anonymized to remove computing-facility names; executable code is unchanged).
- Excluded all batch scripts, compiled binaries, and stdout/stderr logs.
- Recorded byte sizes and SHA-256 checksums for both compressed and uncompressed payloads in `data/manifest.json`.
- Implemented `verify.py` (pure Python 3 stdlib, zero external dependencies) and executable `verify.sh`.
- Verified all 5 references (`arXiv:2202.09004`, `arXiv:2409.08126`, `arXiv:2509.11326`, `arXiv:2608.23362`, and `10.1086/306563`) via web search.
- Added exact upstream numerical dissipation audit (`d_rus`, `d_bz` relative to `eta0`, `nu`), `data/solve_mhd_ext.cpp.gz`, and 4 extended `320×640` runs (`S=4000 rus=0.05`, `S=8000 rus=0.05`, `S=8000 rus=0.00`, `S=16000 rus=0.05`).
- Revision-2 update (23 manifest artifacts):
  - Withdrew onset-threshold/onset-time claims pending `640×1280` runs and corrected task 7 `"persistent pair"` description (single O-point from `t=6.00/6.64`, second O-point only at `t=9.00/8.72`).
  - Added `data/solve_mhd_diag.cpp.gz` and 6 bit-identical (`max_abs_diff = 0.0`) diagnostic reruns (`diag_*.json.gz`) reporting dominant-X-point `E_z(x_c, y_X)`, Ohm's-law decomposition `(E_res, E_hall, E_mot)`, reference points `(y_min, y_max)`, `dΦ_rec/dt`, and persistence-based `(N_X, N_O)`. Replaced `M_R`-based ratios (`5.48×`, `4.79×`) with `E_z(x_c, y_X)` / `dΦ_rec/dt` ratios.
  - Withdrew breakout timing (`t_rise`, `t_half_E`) and energy-release (`−29.2%`, `10.3×`) conclusions; replaced `data/breakout_two_sheet_ode.py.gz` with a matched-inflow (`v_drive=0.04, rus=0.05`), both-sheets illustrative sensitivity script and scoped strictly as a single-sheet study constraining `E_z(x_c, y_X)` and `dΦ_rec/dt`.
- Verified `verify.sh` determinism across two consecutive runs and scanned all repo text and decompressed `.gz` payloads for leaks.
