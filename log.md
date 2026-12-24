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
