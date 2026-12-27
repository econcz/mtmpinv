# Changelog

All notable changes to this project are documented in this file. The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the project uses [Semantic Versioning](https://semver.org/spec/v2.0.0.html).


## [1.1.4] – 2026-12-28

The code and the results are unchanged.

### Changed

- A new cover image with a symbol and the name of the package: `resources/mtmpinv.png` for the README, the `.mltbx` and File Exchange and `doc/mtmpinv.png` (small) for GNU Octave. It is now stored in the repository, and `resources/extensions.json` names it for the Add-On Manager of MATLAB.
- The version references in the README and test headers name 1.1.4.


## [1.1.2] – 2026-12-07

The code and the results are unchanged.

### Changed

- The `.mltbx` of the GitHub release carries the File Exchange metadata: tags, a cover image and the Optimization Toolbox as a required product, which is needed only for a fit at α < 1.
- The version references in the help text, README and test headers name 1.1.2.
- The documentation and the package metadata name mclsp 1.1.2 as the dependency.


## [1.1.1] – 2026-12-07

The code and the results are unchanged.

### Added

- The MATLAB package definition `resources/mpackage.json`: name, version, identifier (that of the `.mltbx`), release compatibility (R2016b or later) and the dependency on mclsp 1.1.1 or later, for MATLAB Central File Exchange and the MATLAB Package Manager (`mpminstall`).
- A File Exchange badge and the installation from File Exchange, the `.mltbx` of the GitHub release and conda in the README.

### Changed

- The version references in the help text, README and test headers name 1.1.1.
- The documentation and the package metadata name mclsp 1.1.1 as the dependency.


## [1.1.0] – 2026-12-07

Version 1.0.0 republished under a new number for MATLAB Central File Exchange, which does not accept a version twice. The code and the results are unchanged.

### Changed

- The version references in the help text, README and test headers name 1.1.0.
- The documentation and the package metadata (MATLAB toolbox, conda) name mclsp 1.1.0 as the dependency.


## [1.0.0] – 2026-12-06

MATLAB implementation of rtmpinv 3.1.0 and pytmpinv 5.1.0 using mclsp 1.0.0, written for R2016b or later and tested on R2026b, R2025b and GNU Octave 11.3. The preparation of version 1.0.0 — code, tests and documentation — was assisted by Claude (Anthropic), an AI assistant.

### Added

- Full table estimation from grouped or individual totals and linear model rows, with signed slacks, per-cell bounds, soft or exact diagonal zeros and optional symmetrization. `replaced` identifies cells changed by `replace_value`.
- Reduced estimation by block-coordinate sweeps with repeated known cells, cellwise stopping tolerances, guarded extrapolation and a final check of the totals and known values. `sweeps`, `converged` and `check` report the outcome.
- Ridge, Lasso and Elastic Net fits with mclsp's solver selection, retries and fallbacks. Each fit derives its own `b`, `m` and `p` regardless of caller-supplied values.
- Function help and seven executable README examples. The [test and parity results](README.md#tests-and-parity) cover MATLAB R2026b with Optimization Toolbox, R2025b without it and 217 frozen cases compared with R.

### Fixed

- The test suite no longer selects a field directly from a function result (e.g. `tmpinv(...).x`), which requires R2019b; the 27 such selections call a local helper `field_` instead, so that each call is still evaluated in place and `&&` and `||` still short-circuit. No production function uses a feature newer than R2016b, but R2016b itself has not been run (found in the third independent review).
