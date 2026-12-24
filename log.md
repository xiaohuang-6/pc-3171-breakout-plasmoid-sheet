# PC-3171 Preparation and Verification Log

- Archived `problem.json.gz` (lossless gzip of problem metadata).
- Archived `results_0.json.gz` through `results_7.json.gz` (lossless gzip of all 8 completed shards, 2 seeds each, 16 runs total).
- Archived `solve.cpp.gz` (two comment-only lines anonymized to remove computing-facility names; executable code is unchanged).
- Excluded all batch scripts, compiled binaries, and stdout/stderr logs.
- Recorded byte sizes and SHA-256 checksums for both compressed and uncompressed payloads in `data/manifest.json`.
- Implemented `verify.py` (pure Python 3 stdlib, zero external dependencies) and executable `verify.sh`.
- Verified all 5 references (`arXiv:2202.09004`, `arXiv:2409.08126`, `arXiv:2509.11326`, `arXiv:2608.23362`, and `10.1086/306563`) via web search.
- Verified `verify.sh` determinism across two consecutive runs and fail-closed behavior under temporary tampering (reverted after check).
- Scanned the repository and issue draft for personal paths, usernames, account IDs, scheduler references, facility names, emails, job IDs, and UUIDs.
- Added exact upstream numerical dissipation audit (`d_rus`, `d_bz` relative to `eta0`, `nu`), parameterized `data/solve_mhd_ext.cpp.gz`, 4 new `320x640` runs (`S=4000 rus=0.05`, `S=8000 rus=0.05`, `S=8000 rus=0.00`, `S=16000 rus=0.05`), and illustrative reduced two-sheet breakout timing ODE (`data/breakout_two_sheet_ode.py.gz`); honestly documented Rusanov sensitivity of marginal `S=4000` (`N_O: 1->0`) and `S=8000` (`t_on: 6.00->7.76->8.40`, `max_N_O: 2->1->1`). Refined `640x1280` runs remain queued.
