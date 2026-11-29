# Changelog

All notable changes to this project are documented in this file. The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the project uses [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [1.0.0] – 2026-11-29

The first release: the MATLAB implementation of pytmpinv 5.0.0 and rtmpinv 3.0.0 for every α on mclsp 1.0.0 (Optimization Toolbox), after Stata's tmpinv 2.0.0; the toolbox-free version at α = 1 is mtmpinvl2 1.0.0 (Stata's tmpinvl2). The preparation of version 1.0.0 — code, tests and documentation — was assisted by Claude (Anthropic), an AI assistant.

### Added

- `tmpinv`: the full model (one AP (TM) fit of CLSP with the bounds on the cells enforced exactly) and the reduced model (block-coordinate sweeps), with known cells, inequality totals, grouped totals, a soft or exact zero diagonal, symmetry and `replace_value`; `alpha` and `solver` are passed to `clsp`.
- Test suite `tests/test_mtmpinv.m` (25 tests; references of pytmpinv 5.0.0).
