# Contributing to dravya

1. Fork, branch, change, run the gates, open a pull request.

   ```bash
   bash scripts/gates.sh
   ```

2. **The truth comes first.** A new function gets its exact value in `scripts/truth/`, from the formula and its published source,
   before its code. No expected value is ever taken from what a program printed, dravya included.
3. **One error limit**: the exact value rounded once, for every function ([ADR 002](docs/adr/002-one-error-limit.md)). It is
   never raised. Write a formula whole, with `_drx_*` operations, and round at the end.
4. A simplified model is computed as it was published. Its comment says what it leaves out, and the
   [roadmap](docs/development/roadmap.md) names a better one.
5. Material data cites its source, in [sources.md](docs/development/sources.md).
6. Library code never aborts: errors are `DRAVYA_ERR_*` codes.
7. `src/xconst.cyr`, `dist/` and `docs/development/conflicts.md` are generated. After a change in `src/`, run
   `cyrius distlib --all`; `lib/` belongs to `cyrius deps`.
8. A change of behavior gets a CHANGELOG entry.
