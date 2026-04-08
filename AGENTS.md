# AGENTS.md

This file provides context about the repository for new AI agent sessions (Claude Code, Cursor, etc.).

## Repository Overview

This repository is a **MAGMA implementation of the Harvey-Sutherland algorithm** for computing Hasse-Witt matrices of hyperelliptic curves in average polynomial time, based on:

> Harvey & Sutherland, "Computing Hasse-Witt matrices of hyperelliptic curves in average polynomial time, II" (arXiv:1410.5222)

Given a hyperelliptic curve `y^2 = f(x)` over `Q`, the algorithm computes the Hasse-Witt matrix `W_p` for all primes `p` up to some bound `N`, satisfying:

```
L_p(T) ≡ det(I - T * W_p)  (mod p)
```

where `L_p` is the numerator of the zeta function.

## Key files

- `src/HasseWitt.m` — Main implementation. Exports:
  - `ComputeHasseWittFirstRow(fbar, p, g)` — first row of `W_p` for a single prime
  - `ComputeHasseWittMatrices(f, N)` — all `W_p` for primes up to `N`, using the average-polynomial-time algorithm
- `src/RemainderForest.m` — Stub for the accumulating remainder forest subroutine (not yet implemented). Interface mirrors `pyrforest` and `RForest.jl`.
- `test/run_tests.m` — Test runner; loads test cases and verifies `det(I - T*W_p) ≡ L_p(T) (mod p)`
- `test/gen_test_cases.py` — Reads JSON test cases from the `hyperell_suite` submodule and generates `test/test_cases.m`
- `test/test_cases.m` — Auto-generated MAGMA source with hardcoded test data (do not edit)
- `test/hyperell_suite/` — Git submodule: standardized hyperelliptic curve test suite with JSON case files
- `papers/1410.5222/` — The Harvey-Sutherland paper (arXiv:1410.5222)

## Running tests

```bash
# First, generate the test cases from the submodule:
python3 test/gen_test_cases.py

# Then run the MAGMA test suite:
magma test/run_tests.m
```

## Implementation notes

- `HasseWitt.m` follows the paper closely. Internal helpers reference paper equation numbers (e.g., "eq (7)").
- The `RemainderForest` intrinsic in `src/RemainderForest.m` is a stub — the key algorithmic bottleneck that gives the algorithm its average-polynomial-time complexity is not yet implemented.
- The current `ComputeHasseWittMatrices` likely falls back to a naive approach (computing `W_p` independently per prime) until `RemainderForest` is implemented.
- Test cases come from `test/hyperell_suite/cases_v2/`, filtered to `specific_g1_*` through `specific_g4_*` files (genus 1–4 curves).

## Beads workflow

This project uses **beads** (`bd`) for issue tracking. Key commands:

```bash
bd ready                    # Show available work
bd show <id>                # View issue details
bd update <id> --claim      # Claim an issue
bd create --title="..." --description="..." --type=task|bug|feature --priority=2
bd close <id1> <id2> ...    # Close completed issues
bd remember "insight"       # Save persistent knowledge
bd memories <keyword>       # Search saved knowledge
```

### Rules
- Create a beads issue **before** writing code; mark `in_progress` when starting.
- Do **not** use `bd edit` (opens `$EDITOR`, blocks agents).
- Do **not** use `TodoWrite`, `TaskCreate`, or markdown files for task tracking.
- If you discover a tertiary problem, file a bead and stay focused on the current issue.
