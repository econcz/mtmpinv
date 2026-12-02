# Changelog

All notable changes to this project are documented in this file. The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the project uses [Semantic Versioning](https://semver.org/spec/v2.0.0.html).


## [Unreleased]

### Fixed

- Documentation: the relative stopping threshold of the reduced model fixes the premature stop in small units, but the number of sweeps can still change with the units. Found in a second external review.

## [1.0.1] – 2026-12-02

Version 1.0.1 fixes the defects found in an external review (as pyclsp and pytmpinv 5.0.1).

### Fixed

- Reduced model: `r` > 1 with more than one block raises an error. Every block fit built its residual slacks from its own model rows given the other blocks, so that the sweeps did not minimize a common objective: a 4 × 4 table with unit totals, a known unit diagonal and x ≥ 0, whose only solution is the identity, gave 0.625 on the diagonal with every block *'optimal'*. With one block, `r` > 1 is kept (the result equals the full model). Found in an external review.
- Reduced model: the sweeps stop when the largest change of a cell is below `tolerance`·max|x| (`tolerance` for a zero table) instead of `tolerance`·max(1, max|x|), which stopped a table in units of 10⁻⁹ after one sweep (a row error of 1.875 after the conversion back); the threshold scales with the magnitude of the table, which fixes the premature stop in small units (the number of sweeps can still change with the units, and for 0 < α < 1, the elastic-net estimate of Step 2 depends on the units, in the full model as well, since its L1 and L2 terms scale differently). Found in an external review.
- Requires mclsp ≥ 1.0.1 (the bound tolerance of the first step).
- Documentation: the reduced model converges toward a least-squares fit of the full problem with `r` = 1; `fixed` is the final working set of the first step.

## [1.0.0] – 2026-11-29

The first release: the MATLAB implementation of pytmpinv 5.0.0 and rtmpinv 3.0.0 for every α on mclsp 1.0.0 (Optimization Toolbox), after Stata's tmpinv 2.0.0; the toolbox-free version at α = 1 is mtmpinvl2 1.0.0 (Stata's tmpinvl2). The preparation of version 1.0.0 — code, tests and documentation — was assisted by Claude (Anthropic), an AI assistant.

### Added

- `tmpinv`: the full model (one AP (TM) fit of CLSP with the bounds on the cells enforced exactly) and the reduced model (block-coordinate sweeps), with known cells, inequality totals, grouped totals, a soft or exact zero diagonal, symmetry and `replace_value`; `alpha` and `solver` are passed to `clsp`.
- Test suite `tests/test_mtmpinv.m` (25 tests; references of pytmpinv 5.0.0).
