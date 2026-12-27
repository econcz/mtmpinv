# mtmpinv — Tabular Matrix Problems via Pseudoinverse Estimation for MATLAB

[![View mtmpinv on File Exchange](https://www.mathworks.com/matlabcentral/images/matlab-file-exchange.svg)](https://www.mathworks.com/matlabcentral/fileexchange/185405-mtmpinv)

![mtmpinv: a table from its row and column totals](resources/mtmpinv.png)

**Tabular Matrix Problems via Pseudoinverse Estimation (TMPinv)** is a two-step estimation method that reformulates structured table-based systems — such as allocation problems, transaction matrices and input–output tables — as structured least-squares problems.

Based on the [Convex Least Squares Programming (CLSP)](https://github.com/econcz/mclsp "Convex Least Squares Programming") framework, TMPinv solves systems with row and column constraints, block structure and optionally reduced dimensionality by (1) constructing a canonical constraint form and applying a pseudoinverse-based projection, followed by (2) a convex-programming correction stage that selects, among the equally well-fitting solutions, the one closest to the pseudoinverse estimate in a Lasso, Ridge or Elastic Net sense.

Bounds on the cells (e.g. non-negativity, upper limits or fixed cells) are enforced exactly by CLSP; the totals and known values are fitted in least squares (see [How TMPinv Works](#how-tmpinv-works) and [Limitations](#limitations)). All calculations use double precision.

Version 1.1.4 implements [rtmpinv](https://cran.r-project.org/package=rtmpinv) 3.1.0 for every α with [mclsp](https://github.com/econcz/mclsp) 1.1.2. The Python and Julia counterparts are [pytmpinv](https://github.com/econcz/pytmpinv) 5.1.0 and [TMPinv.jl](https://github.com/econcz/TMPinv.jl). See [Tests and Parity](#tests-and-parity) for the numerical comparison with R, [Bibliography](#bibliography) for the method and [CHANGELOG.md](CHANGELOG.md) for the release notes.

## Contents

- [Installation](#installation)
- [How TMPinv Works](#how-tmpinv-works): [The Estimator](#the-estimator), [Problem Types](#problem-types), [The Canonical Form](#the-canonical-form), [Bounds](#bounds), [Zero Diagonal and Symmetry](#zero-diagonal-and-symmetry), [Reduced (Block-Wise) Models](#reduced-block-wise-models), [`replace_value`](#replace_value)
- [Examples](#examples):
  [1. Input-Output-Type Table with x ≥ 0 and Known Cells](#1-quick-example-an-input-output-type-table-with-x--0-and-known-cells),
  [2. Lower, Upper and Cell-Specific Bounds](#2-lower-upper-and-cell-specific-bounds),
  [3. A Zero Diagonal: Soft Rows vs. Exact Zeros](#3-a-zero-diagonal-soft-rows-vs-exact-zeros),
  [4. Inconsistent Totals: ρ, Residual and Status](#4-inconsistent-totals-ρ-residual-and-status),
  [5. Reduced (Block-Wise) Models](#5-reduced-block-wise-models),
  [6. Reading the Results and Diagnostics](#6-reading-the-results-and-diagnostics),
  [7. `'replace_value'` and `replaced`](#7-replace_value-and-replaced)
- [User Reference](#user-reference): [TMPinv Options](#tmpinv-options), [CLSP Options](#clsp-options), [Value](#value), [Errors and Warnings](#errors-and-warnings)
- [Warnings and Troubleshooting](#warnings-and-troubleshooting)
- [Limitations](#limitations)
- [MATLAB-Specific Differences](#matlab-specific-differences)
- [Tests and Parity](#tests-and-parity)
- [What's New in 1.1.4](#whats-new-in-114)
- [Citing](#citing)
- [Acknowledgments](#acknowledgments) · [Bibliography](#bibliography) · [License](#license)

## Installation

In MATLAB, install mtmpinv from [File Exchange](https://www.mathworks.com/matlabcentral/fileexchange/185405-mtmpinv) (Add-Ons › Get Add-Ons) or by opening `mtmpinv.mltbx` from the [latest release](https://github.com/econcz/mtmpinv/releases/latest); either way, mclsp is installed as well. The conda channel ilyabolotov has the package `matlab-mtmpinv` (`conda install -c ilyabolotov matlab-mtmpinv`), with its dependencies.

To use a copy of the source instead, add the folders to the path:

```matlab
addpath('path/to/mclsp')
addpath('path/to/mtmpinv')
```

mtmpinv is written for MATLAB R2016b or later and requires [mclsp](https://github.com/econcz/mclsp) 1.1.2 (2026-12-07); the release was tested on MATLAB R2026b (with the Optimization Toolbox) and R2025b (without it) and on GNU Octave 11.3, not on R2016b itself. Optimization Toolbox supplies `linprog`, `quadprog` and the `lsqlin` fallback of Step 1. Without the toolbox, the default Ridge solve can retry with dual Newton. At α < 1 an infeasible anchor requires a toolbox solver; if none is available, mclsp warns and returns its feasible Step 1 estimate. [mtmpinvl2](https://github.com/econcz/mtmpinvl2) is the Ridge-only package.

## How TMPinv Works

### The Estimator

A tabular matrix problem asks for the cells of a table X ∈ ℝ^{m×p} when only some aggregate information is known: the row totals, the column totals and possibly some cells. The problem is usually underdetermined (there are more cells than totals) and, if the totals come from different sources, inconsistent (the row totals and the column totals do not add up to the same grand total).

`tmpinv` writes the problem as an allocation problem, AP (TM), of [Convex Least Squares Programming (CLSP)](https://github.com/econcz/mclsp "Convex Least Squares Programming"), `clsp('problem', 'ap', ...)`, and returns the estimated table together with the fitted CLSP model(s). CLSP solves it in two steps:

1. **Step 1** finds the best least-squares fit of the totals and the known cells: the minimum-norm pseudoinverse solution or, with `bounds` on the cells, a bounded least-squares solution (bounded-variable least squares, an active-set method that moves cells to and from their bounds).
2. **Step 2** (`'final', true`, the default) keeps this fit and selects, among all tables that attain it, the one closest to the unbounded pseudoinverse estimate (`model.zhat0`) in a Lasso (L1), Ridge (L2) or Elastic Net sense (α), subject to the bounds:

   ```text
   z* = argmin (1 − α)‖z − zhat0‖₁ + α‖z − zhat0‖₂²
        subject to   A_k z = w*,   lb ≤ x ≤ ub
   ```

   Here w* is the fitted vector of the bounded least-squares problem of Step 1 and `A`_k is `A` with the singular values below the cutoff set to zero.

The properties that matter most in practice:

- **Soft rows, exact bounds.** The totals and the known values are *least-squares rows*: if they are consistent and compatible with the bounds, they are reproduced exactly (up to rounding); otherwise, they are traded off against each other ([Limitations](#limitations)). Only the `bounds` (and the signs of the slacks of `S`) are enforced exactly, in both steps ([Bounds](#bounds)). A hard-constraint mode is not implemented in CLSP; an individual row can still be met exactly.
- **ρ and `residual`.** ρ (`model.rho`) is the smallest residual attainable under the bounds on the *retained* system `A`_k, i.e. after the singular-value cutoff; ρ = 0 means feasibility within this numerical rank, not that the rows hold exactly. `model.residual` is the residual of the returned table on the original rows; it equals ρ up to solver accuracy unless singular values were discarded.
- **Cutoff.** `rcond` applies to each fit separately. The default is `sqrt(max(number of nonzero rows, number of columns)*eps)`. The condition numbers use their own cutoff, `cond_tolerance`.
- **α.** All values of α attain the same ρ and only select among the equally well-fitting tables: α = 1 (Ridge, the default) gives the unique minimum-norm (bounded) least-squares table, α = 0 (Lasso) a table with the smallest L1 deviation from the anchor and 0 < α < 1 the Elastic Net. Without bounds (and without signed slacks), Step 2 returns the Step 1 estimate for every α. α must be a single value in [0, 1]; it can be chosen by cross-validation over the model rows with `clsp_cv_alpha(result.model)`.
- **Working set.** `model.fixed` reports the final working set of Step 1, i.e. the cells that the active-set method fixed at a bound; it is not the set of cells at a bound.
- **Reduced models.** With `'reduced'`, the table is estimated one block at a time with the other blocks fixed. The sweeps track the change of each cell on its own scale and check the returned totals and known values ([Reduced Models](#reduced-block-wise-models)).

The numerical-rank policy, the solvers and the verification of Step 2 are documented in [mclsp](https://github.com/econcz/mclsp "Convex Least Squares Programming").

### Problem Types

TMPinv covers the following variants of the problem, which can be combined:

- **Row and column totals** (`b_row`, `b_col`): the sums of the rows and of the columns of X, both required (at least 2 entries each).
- **Grouped totals** (`i`, `j`): each entry of `b_row` is the sum of `i` consecutive rows, each entry of `b_col` the sum of `j` consecutive columns, so that m = `numel(b_row)`·`i` and p = `numel(b_col)`·`j`.
- **Known values** (`M`, `b_val`): linear restrictions on the cells, typically the selection of known cells (rows of an identity matrix) with their values in `b_val`.
- **Inequality totals** (`S`): a total can be a "≤" or "≥" condition instead of an equality (a diagonal sign matrix, signed slacks).
- **Bounds** (`bounds`): lower and/or upper bounds on all cells or on each cell, e.g. non-negativity `[0 Inf]`; lo = hi fixes a cell.
- **Zero diagonal** (`zero_diagonal`): x_kk = 0, e.g. for trade or flow matrices, as soft model rows (`true`) or exactly via bounds (`"exact"`).
- **Symmetry** (`symmetric`): a symmetric table, obtained by averaging the estimate with its transpose.
- **Reduced (block-wise) models** (`reduced`): a large table is estimated block by block, by repeated sweeps over smaller problems on contiguous blocks.

### The Canonical Form

```text
A z = b,      A = [ C  S ]      z = [ x ]      b = [ b_row ]
                  [ M  0 ]          [ y ]          [ b_col ]
                                                   [ b_val ]
```

- x ∈ ℝ^{m·p} is X stored row by row (`x(k)` is the cell (floor((k − 1)/p) + 1, mod(k − 1, p) + 1)), returned as the m × p matrix `result.x`; the columns of `M` and the rows of `bounds` refer to this row-major order (`reshape(X', [], 1)`), not to MATLAB's column-major `X(:)`;
- `C` are the constraint rows built by CLSP from m, p, `i` and `j`: `numel(b_row)` row-sum rows followed by `numel(b_col)` column-sum rows;
- `S` (optional) holds the coefficients of the slacks y of the totals: S_kk = +1 makes total k a "≤" condition and S_kk = −1 a "≥" condition, since the slacks are restricted to y ≥ 0 (`'slack_sign', true`, the default when `S` is supplied);
- `M` are the model rows with right-hand side `b_val`, e.g. the known cells; with `'zero_diagonal', true`, the rows x_kk = 0 are added to `M` (and the zeros to `b`) by CLSP;
- the bounds lb ≤ x ≤ ub are not rows of `A`: they are constraints of both steps.

The fitted CLSP model is `result.model` (a cell array of models in the reduced model): `model.A` and `model.b` are the canonical system above, and `model.status`, `model.rho` and `model.residual` report the outcome of the fit (see Example 6). For the mathematical details of both steps, including the numerical-rank policy (`rcond`) and the verification of Step 2, see the [mclsp documentation](https://github.com/econcz/mclsp "Convex Least Squares Programming").

### Bounds

`bounds` are passed to CLSP and enforced exactly in both steps:

- in Step 1 by bounded-variable least squares (BVLS: the Lawson–Hanson active-set method in the bounded form of Stark and Parker, with pseudoinverse subproblems on the free cells), whose result is verified by the Karush–Kuhn–Tucker (KKT) conditions of the bounded least-squares problem; if the active set does not converge, the same problem is solved by a bounded least-squares fallback with `lsqlin`, with a warning;
- in Step 2 as constraints of the convex program, whose solution is verified and clipped to the bounds.

An out-of-bound cell can therefore not occur in the CLSP estimate. A single pair `[lo hi]` applies to all cells, an (m·p) × 2 matrix to each cell; `NaN` and ±`Inf` denote an unbounded side. If the totals and known values cannot be met within the bounds, the bounds are kept and the totals are fitted in least squares: `model.rho` > 0 is then the smallest residual attainable under the bounds (Example 2).

### Zero Diagonal and Symmetry

`'zero_diagonal', true` adds the soft model rows x_kk = 0, k = 1, …, min(m, p), which CLSP fits in least squares like the totals: if the totals cannot be met with a zero diagonal, the diagonal cells become nonzero. A known value of a diagonal cell in `M` is kept together with its row x_kk = 0, so both are traded off (e.g. 2 × 2 totals of 2 and x₁₁ = 3 give x₁₁ = 1.2). `'zero_diagonal', 'exact'` instead sets the bounds of the diagonal cells to `[0 0]`, which makes them exactly zero (the misfit, if any, is then carried by the totals; Example 3).

The bounds of the diagonal cells must admit 0.

`'symmetric', true` returns the symmetric table 0.5·(x + xᵀ) and requires m = p.

Symmetrization changes `result.x` after the fit. It preserves fitted totals if the fitted row and column totals are equal. Symmetric bounds survive averaging; asymmetric bounds may be violated. A known cell stays at its fitted value if the mirror cell has the same value. For symmetry in the model itself, add rows x_kl − x_lk = 0 to `M` with zeros in `b_val` in a full-model solve.

### Reduced (Block-Wise) Models

With `reduced = [r c]`, the table is split into contiguous blocks of at most (r − 1) × (c − 1) cells, and the full problem is solved by block-coordinate (Gauss–Seidel) sweeps: in each sweep, every block is fitted in turn by CLSP as an AP (TM) problem with the other blocks fixed at their current values:

- the row (column) totals of a block are the entries of `b_row` (`b_col`) minus the current sums of the other blocks' cells in these rows (columns), so that the blocks are linked through the totals of the full table;
- the known values, the `bounds` and an exact zero diagonal are mapped to the blocks. `M` must consist of rows of the identity matrix; repeated rows on the same cell (e.g. a known diagonal cell and x_kk = 0) are passed to the block of the cell as separate rows with their own values, as in the full model, and their mean is used only for the start. With `'zero_diagonal', true`, the zero diagonal is added as known zeros. The options of `clsp` are passed to every block fit;
- the sweeps start from the minimum-norm table of the totals with the known values inserted and the cells clipped to their bounds. They stop once every cell settles or after `sweep_limit` sweeps (default *100*) with a warning;
- `S` is ignored (with a warning), and grouped totals (`i`, `j` > 1) are not supported.

With `r` = 1, each block fit minimizes the full least-squares objective (totals and known values) over the cells of the block, so that the sweeps are block coordinate descent on a convex problem. They converge toward a least-squares fit of the full problem, which reproduces consistent totals within the bounds (Example 5), if every block fit keeps the nonzero singular directions that this fit needs; the returned table is the last sweep, i.e. this fit up to the stopping rule.

- **The cutoff applies per block.** Even with the same `rcond`, a direction kept in the full model can be discarded in a block or vice versa.
- **Stopping rule.** For each cell, take the smallest `|b_k| + sum|x|` of its row, column and known-value equations. Its scale `s` is the larger of that number and `|x_ij|`. Its change tolerance is `tolerance*s + 30*eps*max(norm(b), max|x|)` where `b` contains all totals and known values. The largest change in units of its cell tolerance must be ≤ 1. When three sweeps contract steadily by a factor `q` in [0.5, 1), the rule multiplies the change by `max(1,q/(1-q))` to allow for the remaining error. Extrapolation along the last change by `q/(1-q)` accelerates steady contractions. A trial is clipped to the bounds and undone if its next sweep changes the table more; that trial sweep cannot declare convergence.
- **Residual check.** Each total and known value is checked against `sqrt(tolerance)` times its terms plus four times the sum of its cells' change tolerances. A settled fit warns if a row is unmet although the two grand totals agree within the smallest total tolerance. Disagreeing grand totals are reported without this warning. `check.residual` is recalculated after symmetrization and becomes `NaN` if any cell is replaced.
- **Which solution.** If the full problem has several least-squares solutions (the usual case), the sweeps reach one of them, not necessarily the minimum-norm (Step 2) solution of the full model.

A sweep costs one CLSP fit per block, i.e. an SVD of a (r − 1 + c − 1 + k_block) × (r − 1)(c − 1) matrix instead of one of the full (m + p + k) × m·p matrix, and the number of sweeps (`result.sweeps`) depends on the problem (a few to several dozen in the examples).

`result.model` holds the block fits of the last sweep; `'symmetric', true` averages the table after the sweeps with its transpose: for a symmetric problem (`b_row` = `b_col`, symmetric known values and bounds), the average is again a least-squares fit, but, like the sweeps, not necessarily the one of the full model.

With one block, the reduced model equals the full model for every `r`. With several blocks, `r` > 1 raises an input error: every block fit would build its residual slacks `Q` from the residuals of its own model rows, given the current values of the other blocks, so that the objective would change between the block updates and the sweeps would not minimize a common objective (a 4 × 4 table with unit totals, a known unit diagonal and x ≥ 0, whose only solution is the identity, gave 0.625 on the diagonal with every block *'optimal'*).

### `replace_value`

Since the bounds are enforced by CLSP, `replace_value` no longer replaces out-of-bound values of the fit. It applies only to

- the cells of a (full or block) model whose bounded Step 1 did not converge (in the reduced model, a block fit of the last sweep), i.e. `model.status.step1` starts with *'not converged'* (both the active-set method and the `lsqlin` fallback failed, and CLSP kept the last feasible point, which is not a verified least-squares solution), and
- the cells that violate their bounds by more than `tolerance` after the symmetrization (`'symmetric', true` with asymmetric bounds, Example 7), together with their mirror cells (so that the table stays symmetric).

The default `NaN` marks these cells as missing; `[]` keeps the estimate. The replaced cells are reported in the logical matrix `result.replaced` (all `false` for a converged fit), and `result.model` keeps the unreplaced CLSP estimate.

## Examples

Each example is self-contained. All seven outputs below were generated with mtmpinv 1.1.2 and mclsp 1.1.2 on MATLAB R2026b with Optimization Toolbox 26.2 on macOS. Seeded examples use MATLAB's random number generator. Cross-language comparisons use the same frozen inputs instead.

### 1. Quick Example: an Input-Output-Type Table with x ≥ 0 and Known Cells

```matlab
% AP (TM), based on a symmetric input-output-type table with known cell pairs
% and x >= 0

rng(123456789);

% sample (dataset)
m = 8; p = 8;                                       % matrix dimensions (m x p)
X_true = abs(randn(m, p));                          % non-negative X_true
X_true(rand(m, p) < 0.4) = 0;                       % empty cells
X_true = (X_true + X_true') / 2;                    % symmetric X_true
% cells (0-based, row by row), 15% of total
k      = randperm(m * p, round(0.15 * m * p)) - 1;
% with their mirror cells
idx    = unique([k, mod(k, p) * p + floor(k / p)]) + 1;

% model
E      = eye(m * p);
M      = E(idx, :);                                 % rows of the unit matrix
b_row  = sum(X_true, 2);                            % row sums (length m)
b_col  = sum(X_true, 1)';                           % column sums (length p)
xt     = reshape(X_true', [], 1);                   % the cells, row by row
b_val  = xt(idx);
% unique, minimum-norm (alpha = 1)
result = tmpinv('M', M, 'b_row', b_row, 'b_col', b_col, 'b_val', b_val, ...
                'bounds', [0 Inf], ...              % x >= 0, enforced exactly
                'symmetric', true, ...
                'alpha', 1);
% the same model without bounds
free   = tmpinv('M', M, 'b_row', b_row, 'b_col', b_col, 'b_val', b_val, ...
                'symmetric', true);
x_free = free.x;

% results
disp('true X:'); fprintf([repmat(' %7.4f', 1, p) '\n'], X_true')
disp('X_hat:');  fprintf([repmat(' %7.4f', 1, p) '\n'], result.x')
xh     = reshape(result.x', [], 1);
fprintf('min(X_hat)             : %g\n', min(result.x(:)));
fprintf('min(X_hat), unbounded  : %.4f\n', min(x_free(:)));
fprintf('max |row sums - b_row| : %.2e\n', max(abs(sum(result.x, 2) - b_row)));
fprintf('max |col sums - b_col| : %.2e\n', max(abs(sum(result.x, 1)' - b_col)));
fprintf('max |known - b_val|    : %.2e\n', max(abs(xh(idx) - b_val)));
st     = result.model.status;
fprintf('status: %s / %s / %s\n', st.step1, st.final, st.solver);
fprintf('rho = %.2e, residual = %.2e, replaced = %d\n', ...
        result.model.rho, result.model.residual, nnz(result.replaced));
fprintf('R2_user_defined: %.4f\n', ...
        1 - sum((xt - xh) .^ 2) / sum((xt - mean(xt)) .^ 2));
```

Output:

```text
true X:
  0.2265  0.2549  0.0000  1.0429  0.7825  0.3359  0.9947  0.1105
  0.2549  0.0000  0.3696  0.2726  1.0613  0.7310  0.0000  1.1323
  0.0000  0.3696  0.0000  0.9216  0.0000  0.8393  0.2801  0.0000
  1.0429  0.2726  0.9216  0.7440  0.1143  0.2728  0.2686  0.5073
  0.7825  1.0613  0.0000  0.1143  0.1472  0.6253  0.7156  0.4758
  0.3359  0.7310  0.8393  0.2728  0.6253  0.0000  0.0566  0.6496
  0.9947  0.0000  0.2801  0.2686  0.7156  0.0566  0.3887  0.9172
  0.1105  1.1323  0.0000  0.5073  0.4758  0.6496  0.9172  0.0000
X_hat:
  0.4730  0.3255  0.2265  0.5261  0.7825  0.3921  0.5371  0.4851
  0.3255  0.1780  0.3696  0.3786  0.3172  0.7310  0.3896  1.1323
  0.2265  0.3696  0.0000  0.9216  0.2182  0.1455  0.2906  0.2386
  0.5261  0.3786  0.9216  0.5791  0.5178  0.4451  0.2686  0.5073
  0.7825  0.3172  0.2182  0.5178  0.4564  0.6253  0.5288  0.4758
  0.3921  0.7310  0.1455  0.4451  0.6253  0.3111  0.4562  0.4042
  0.5371  0.3896  0.2906  0.2686  0.5288  0.4562  0.6012  0.5493
  0.4851  1.1323  0.2386  0.5073  0.4758  0.4042  0.5493  0.0000
min(X_hat)             : 0
min(X_hat), unbounded  : -0.0138
max |row sums - b_row| : 3.55e-15
max |col sums - b_col| : 3.55e-15
max |known - b_val|    : 2.00e-15
status: converged / optimal / QUADPROG
rho = 9.05e-15, residual = 2.34e-14, replaced = 0
R2_user_defined: 0.3642
```

Without bounds, the minimum-norm estimate contains negative cells. With `'bounds'`, `[0 Inf]`, the estimate is non-negative exactly, and the totals and the known cells (chosen in mirror pairs, so that they are consistent with the symmetry) are met up to rounding.

### 2. Lower, Upper and Cell-Specific Bounds

```matlab
% AP (TM) 3 x 3 with known row and column sums: lower, upper and
% cell-specific bounds

b_row  = [1; 10; 10];                               % row sums
b_col  = [1; 10; 10];                               % column sums
lohi   = repmat([0 Inf], 9, 1);                     % x >= 0 for all cells,
lohi(5, :) = [0 4.5];                               % x_22 <= 4.5,
lohi(9, :) = [5 5];                                 % x_33 = 5 (a fixed cell)
cases  = {'unbounded       ', [];
          'bounds = [0 Inf]', [0 Inf];
          'cell-specific   ', lohi;
          'bounds = [0 4.6]', [0 4.6]};             % infeasible with the totals
for k = 1:size(cases, 1)
    result = tmpinv('b_row', b_row, 'b_col', b_col, 'bounds', cases{k, 2});
    model  = result.model;
    fprintf('%s: step1 = %s, rho = %.4f, residual = %.4f\n', cases{k, 1}, ...
            model.status.step1, model.rho, model.residual);
    disp(round(result.x * 1e4) / 1e4)
    fprintf('  row sums: %s column sums: %s\n', ...
            mat2str(round(sum(result.x, 2)' * 1e4) / 1e4), ...
            mat2str(round(sum(result.x, 1) * 1e4) / 1e4));
end
```

Output:

```text
unbounded       : step1 = converged, rho = 0.0000, residual = 0.0000
   -1.6667    1.3333    1.3333
    1.3333    4.3333    4.3333
    1.3333    4.3333    4.3333

  row sums: [1 10 10] column sums: [1 10 10]
bounds = [0 Inf]: step1 = converged, rho = 0.0000, residual = 0.0000
         0    0.5000    0.5000
    0.5000    4.7500    4.7500
    0.5000    4.7500    4.7500

  row sums: [1 10 10] column sums: [1 10 10]
cell-specific   : step1 = converged, rho = 0.0000, residual = 0.0000
         0    0.7500    0.2500
    0.7500    4.5000    4.7500
    0.2500    4.7500    5.0000

  row sums: [1 10 10] column sums: [1 10 10]
bounds = [0 4.6]: step1 = converged, rho = 0.4899, residual = 0.4899
         0    0.6000    0.6000
    0.6000    4.6000    4.6000
    0.6000    4.6000    4.6000

  row sums: [1.2 9.8 9.8] column sums: [1.2 9.8 9.8]
```

The unbounded minimum-norm estimate has a negative cell. With x ≥ 0, the cell x_11 is fixed at 0 and the other cells are re-estimated, so that the totals are met exactly; the cell-specific bounds (x_22 ≤ 4.5, x_33 = 5) hold exactly as well. The bounds [0 4.6] are infeasible with the totals, so the totals are fitted in least squares (ρ = 0.4899).

### 3. A Zero Diagonal: Soft Rows vs. Exact Zeros

```matlab
% AP (TM) 3 x 3 with x >= 0: a zero diagonal as soft model rows vs. exact
% zeros via bounds

b_row  = [10; 1; 1];                                % row sums
b_col  = [10; 1; 1];                                % column sums
for zd = {true, 'exact'}
    result = tmpinv('b_row', b_row, 'b_col', b_col, 'bounds', [0 Inf], ...
                    'zero_diagonal', zd{1});
    if ischar(zd{1}), lbl = ['''' zd{1} '''']; else, lbl = mat2str(zd{1}); end
    fprintf('zero_diagonal = %s: rho = %.4f\n', lbl, result.model.rho);
    disp(round(result.x * 1e4) / 1e4)
    fprintf('  row sums: %s column sums: %s\n', ...
            mat2str(round(sum(result.x, 2)' * 1e4) / 1e4), ...
            mat2str(round(sum(result.x, 1) * 1e4) / 1e4));
end

% AP (TM) 5 x 5 trade matrix with a zero diagonal and feasible totals
rng(42);
X_true = 2 * rand(5, 5) .* (1 - eye(5));            % zero diagonal
result = tmpinv('b_row', sum(X_true, 2), 'b_col', sum(X_true, 1)', ...
                'bounds', [0 Inf], 'zero_diagonal', 'exact');
fprintf('5 x 5, zero_diagonal = ''exact'': diagonal = %s residual = %.1e\n', ...
        mat2str(diag(result.x)'), result.model.residual);
```

Output:

```text
zero_diagonal = true: rho = 5.0596
    3.2000    2.6000    2.6000
    2.6000         0         0
    2.6000         0         0

  row sums: [8.4 2.6 2.6] column sums: [8.4 2.6 2.6]
zero_diagonal = 'exact': rho = 6.5320
         0    3.6667    3.6667
    3.6667         0         0
    3.6667         0         0

  row sums: [7.3333 3.6667 3.6667] column sums: [7.3333 3.6667 3.6667]
5 x 5, zero_diagonal = 'exact': diagonal = [0 0 0 0 0] residual = 5.0e-15
```

Non-negative cells cannot meet these totals with a zero diagonal. `'zero_diagonal'`, `true` adds the rows x_kk = 0 as least-squares rows (the diagonal is fitted, here x_11 = 3.2), while `'exact'` fixes x_kk = 0 by bounds and fits the totals alone (a larger ρ). For feasible totals (the 5 × 5 table), the exact zero diagonal comes with a residual at the rounding level.

### 4. Inconsistent Totals: ρ, Residual and Status

```matlab
% AP (TM) 3 x 3 with inconsistent totals (row sums: 21, column sums: 22)

b_row  = [1; 10; 10];                               % row sums
b_col  = [1; 10; 11];                               % column sums
cases  = {[], 1; [0 Inf], 0; [0 Inf], 0.5; [0 Inf], 1};    % bounds, alpha
for k = 1:size(cases, 1)
    result = tmpinv('b_row', b_row, 'b_col', b_col, 'bounds', cases{k, 1}, ...
                    'alpha', cases{k, 2});
    model  = result.model;
    fprintf(['bounds = %s, alpha = %.1f: step1 = %s, final = %s, ', ...
             'solver = %s\n'], ...
            mat2str(cases{k, 1}), cases{k, 2}, model.status.step1, ...
            model.status.final, model.status.solver);
    fprintf('  rho = %.4f, residual = %.4f, nrmse = %.4f\n', ...
            model.rho, model.residual, model.nrmse);
    disp(round(result.x * 1e4) / 1e4)
    fprintf('  row sums: %s column sums: %s\n', ...
            mat2str(round(sum(result.x, 2)' * 1e4) / 1e4), ...
            mat2str(round(sum(result.x, 1) * 1e4) / 1e4));
end
```

Output:

```text
bounds = [], alpha = 1.0: step1 = converged, final = optimal, solver = none (anchor feasible)
  rho = 0.4082, residual = 0.4082, nrmse = 0.0381
   -1.7222    1.2778    1.6111
    1.2778    4.2778    4.6111
    1.2778    4.2778    4.6111

  row sums: [1.1667 10.1667 10.1667] column sums: [0.8333 9.8333 10.8333]
bounds = [0 Inf], alpha = 0.0: step1 = converged, final = optimal, solver = LINPROG
  rho = 0.4082, residual = 0.4082, nrmse = 0.0381
         0         0    1.1667
         0    5.1111    5.0556
    0.8333    4.7222    4.6111

  row sums: [1.1667 10.1667 10.1667] column sums: [0.8333 9.8333 10.8333]
bounds = [0 Inf], alpha = 0.5: step1 = converged, final = optimal, solver = QUADPROG
  rho = 0.4082, residual = 0.4082, nrmse = 0.0381
         0    0.4167    0.7500
    0.4167    4.7083    5.0417
    0.4167    4.7083    5.0417

  row sums: [1.1667 10.1667 10.1667] column sums: [0.8333 9.8333 10.8333]
bounds = [0 Inf], alpha = 1.0: step1 = converged, final = optimal, solver = QUADPROG
  rho = 0.4082, residual = 0.4082, nrmse = 0.0381
         0    0.4167    0.7500
    0.4167    4.7083    5.0417
    0.4167    4.7083    5.0417

  row sums: [1.1667 10.1667 10.1667] column sums: [0.8333 9.8333 10.8333]
```

The row totals sum to 21 and the column totals sum to 22. Every α attains the smallest residual, √(1/6) ≈ 0.408248. At α = 0, MATLAB's `linprog` and R's CLARABEL return different tables. Both are nonnegative, attain the L1 objective 62/9 and agree on every fitted total within 4·10⁻¹⁵.

### 5. Reduced (Block-Wise) Models

```matlab
% AP (TM), based on a 40 x 40 trade matrix with a zero diagonal and 20% of
% known values, estimated as reduced models of [20 20], i.e. 3 x 3 blocks of
% at most 19 x 19 cells

rng(123456789);

% sample (dataset)
m = 40; p = 40;                                     % matrix dimensions (m x p)
% non-negative, zero diagonal
X_true = abs(randn(m, p)) .* (1 - eye(m, p));
% cells (row by row), 20% of total
idx    = randperm(m * p, round(0.2 * m * p));

% model
E      = eye(m * p);
M      = E(idx, :);                                 % rows of the unit matrix
b_row  = sum(X_true, 2);                            % row sums (length m)
b_col  = sum(X_true, 1)';                           % column sums (length p)
xt     = reshape(X_true', [], 1);                   % the cells, row by row
b_val  = xt(idx);
result = tmpinv('M', M, 'b_row', b_row, 'b_col', b_col, 'b_val', b_val, ...
                'bounds', [0 Inf], ...              % x >= 0
                'zero_diagonal', 'exact', ...       % x_kk = 0 via bounds
                'reduced', [20 20]);                % reduced models of [20 20]

% results
shapes = unique(cellfun(@(mo) mat2str(size(mo.x)), result.model, ...
                        'UniformOutput', false));
step1  = unique(cellfun(@(mo) mo.status.step1, result.model, ...
                        'UniformOutput', false));
final  = unique(cellfun(@(mo) mo.status.final, result.model, ...
                        'UniformOutput', false));
fprintf('blocks: %d shapes: %s\n', numel(result.model), strjoin(shapes, ' '));
fprintf('sweeps: %d, converged: %d, change: %.2g, residual: %.2g\n', ...
        result.sweeps, result.converged, result.check.change, result.check.residual);
fprintf('step1 : %s final: %s\n', strjoin(step1, ', '), strjoin(final, ', '));
fprintf('min(X_hat) = %g  max |diag(X_hat)| = %g\n', min(result.x(:)), ...
        max(abs(diag(result.x))));
xh     = reshape(result.x', [], 1);
fprintf('max |known - b_val|: %.1e\n', max(abs(xh(idx) - b_val)));
fprintf('max relative error of the totals: %.1e\n', ...
        max([abs(sum(result.x, 2) ./ b_row - 1); ...
             abs(sum(result.x, 1)' ./ b_col - 1)]));
ss_tot = sum((xt - mean(xt)) .^ 2);
fprintf('R2_user_defined: %.4f\n', 1 - sum((xt - xh) .^ 2) / ss_tot);
full   = tmpinv('M', M, 'b_row', b_row, 'b_col', b_col, 'b_val', b_val, ...
                'bounds', [0 Inf], 'zero_diagonal', 'exact');   % the full model
xf     = reshape(full.x', [], 1);
fprintf(['full model: R2_user_defined = %.4f, max |X_hat - X_full| = %.4f, ' ...
         '||X_hat|| / ||X_full|| = %.4f\n'], ...
        1 - sum((xt - xf) .^ 2) / ss_tot, ...
        max(abs(result.x(:) - full.x(:))), ...
        norm(result.x, 'fro') / norm(full.x, 'fro'));
```

Output:

```text
blocks: 9 shapes: [19 19] [19 2] [2 19] [2 2]
sweeps: 13, converged: 1, change: 0.034, residual: 4.1e-06
step1 : converged final: optimal
min(X_hat) = 0  max |diag(X_hat)| = 0
max |known - b_val|: 5.2e-11
max relative error of the totals: 1.6e-12
R2_user_defined: 0.2492
full model: R2_user_defined = 0.2613, max |X_hat - X_full| = 0.3098, ||X_hat|| / ||X_full|| = 1.0030
```

The 40 × 40 table is estimated as 9 blocks (19 + 19 + 2 rows and columns) by block-coordinate (Gauss–Seidel) sweeps. The bounds (x ≥ 0 and the exact zero diagonal) hold, and the totals and the known values are reproduced up to the sweep tolerance; the reduced solution is close to, but not equal to, that of the full model.

### 6. Reading the Results and Diagnostics

```matlab
% AP (TM) 5 x 5 with x >= 0 and 6 noisy known values (an inconsistent
% system), followed by the results

rng(10);

% sample (dataset)
m = 5; p = 5;                                       % matrix dimensions (m x p)
X_true = 3 * rand(m, p);
X_true(rand(m, p) < 0.3) = 0;                       % empty cells
idx    = randperm(m * p, 6);                        % known cells (row by row)
xt     = reshape(X_true', [], 1);

% model
E      = eye(m * p);
result = tmpinv('M', E(idx, :), 'b_val', xt(idx) + 0.3 * randn(6, 1), ...
                'b_row', sum(X_true, 2), 'b_col', sum(X_true, 1)', ...
                'bounds', [0 Inf]);
model  = result.model;                              % the CLSP model

% results
disp('X_hat:'); disp(round(result.x * 1e4) / 1e4)
fprintf('rho = %.4f, residual = %.4f, rank = %d of %d\n', ...
        model.rho, model.residual, model.rank, size(model.A, 2));
for key = {'step1', 'rho', 'final', 'solver', 'retry', 'polish', 'kkt_error', ...
           'bound_error', 'eq_error'}
    v = model.status.(key{1});
    if isempty(v), s = '[]'; elseif ischar(v), s = v;
    elseif islogical(v), s = mat2str(v);
    else, s = sprintf('%.1e', v); end
    fprintf('  %-12s %s\n', key{1}, s);
end
clsp_summary(model)
disp('  Bootstrap t-test (NRMSE_partial):');
res    = clsp_ttest(model, 'sample_size', 30, 'seed', 10, 'partial', true);
for key = fieldnames(res)'
    fprintf('    %s: %.6f\n', key{1}, res.(key{1}));
end
```

Output:

```text
X_hat:
    2.2449    1.3073    1.8817    1.6979    1.3908
    0.2115         0         0    2.2448    0.3785
    1.9545    1.0170         0    1.2555    1.1005
    2.1354    1.1979         0    2.9278    1.2814
    1.4599    0.5224    2.7410    0.7609    0.6059

rho = 0.2212, residual = 0.2212, rank = 15 of 25
  step1        converged
  rho          bvls
  final        optimal
  solver       QUADPROG
  retry        []
  polish       true
  kkt_error    1.1e-15
  bound_error  0.0e+00
  eq_error     2.4e-15
Estimator Configuration:
  Generalized inverse:    Moore-Penrose
  Iterations (r):                    1
  Tolerance:                 1.490e-08
  Final correction:               true
  Regularization (alpha):            1
  Bounds (x):                 [0, Inf]
  Slack sign (S >= 0):           false
  Column scaling:                false
  Fixed variables:                   4

Numerical Stability:
  kappaC:                       1.4142
  kappaB:                       1.0648
  kappaA:                       6.2841
  rank:                             15

Goodness of Fit:
  r2_partial:                   0.9923
  nrmse:                        0.0216
  nrmse_partial:                0.0876
  z_lower:        min=         0  max=    2.7325  mean=    1.1318  sd=    0.8145
  z_upper:        min=         0  max=    3.1232  mean=    1.2936  sd=    0.9310
  x_lower:        min=         0  max=    2.7325  mean=    1.1318  sd=    0.8145
  x_upper:        min=         0  max=    3.1232  mean=    1.2936  sd=    0.9310
  y_lower:        min=       NaN  max=       NaN  mean=       NaN  sd=       NaN
  y_upper:        min=       NaN  max=       NaN  mean=       NaN  sd=       NaN
  Bootstrap t-test (NRMSE_partial):
    p_one_left: 0.991989
    p_one_right: 0.008011
    p_two_sided: 0.016021
    nrmse: 0.087615
    mean_null: 0.070462
    std_null: 0.036731
    failures: 0.000000
```

The noisy known values are inconsistent with the totals under x ≥ 0, so ρ > 0. `result.model` is the CLSP model of the fit: its `status` reports a converged bounded Step 1 and a verified Step 2; `clsp_summary` and `clsp_ttest` are those of mclsp.

### 7. `'replace_value'` and `replaced`

```matlab
% AP (TM) 3 x 3 symmetric table with an asymmetric cell-specific bound:
% replace_value

X_true = [0 2 1;
          2 0 3;
          1 3 0];
lohi   = repmat([0 Inf], 9, 1);                     % x >= 0
lohi(2, :) = [0 0.1];                               % x_12 <= 0.1, but not x_21
for rv = {NaN, []}
    result = tmpinv('b_row', sum(X_true, 2), 'b_col', sum(X_true, 1)', ...
                    'bounds', lohi, 'symmetric', true, 'replace_value', rv{1});
    [c, r] = find(result.replaced');                % replaced cells, row by row
    if isempty(r), cells = '[]'; else, cells = mat2str([r c]); end
    fprintf('replace_value = %s: replaced cells = %s\n', mat2str(rv{1}), cells);
    disp(round(result.x * 1e4) / 1e4)
end
disp('CLSP estimate before the symmetrization (x_12 <= 0.1 holds):');
disp(round(result.model.x * 1e4) / 1e4)
```

Output:

```text
replace_value = NaN: replaced cells = [1 2;2 1]
    1.2833       NaN    1.1542
       NaN    2.6167    1.8208
    1.1542    1.8208    1.0250

replace_value = []: replaced cells = []
    1.2833    0.5625    1.1542
    0.5625    2.6167    1.8208
    1.1542    1.8208    1.0250

CLSP estimate before the symmetrization (x_12 <= 0.1 holds):
    1.2833    0.1000    1.6167
    1.0250    2.6167    1.3583
    0.6917    2.2833    1.0250
```

The bound x_12 ≤ 0.1 holds in the CLSP estimate, but not after the symmetrization x = (x + xᵀ)/2, so both cells are set to the `'replace_value'` (NaN) and marked in `replaced`; with `'replace_value'`, `[]`, they keep the symmetrized values.

## User Reference

See `help tmpinv` for the table estimator and `help clsp` for the underlying solver.

For reproducibility across platforms, all CLSP implementations compute condition numbers from the singular values above a relative cutoff, `cond_tolerance` times the largest singular value.

```matlab
result = tmpinv('S', [], 'M', [], 'b_row', B_ROW, 'b_col', B_COL, ...
                'b_val', [], 'i', 1, 'j', 1, 'zero_diagonal', false, ...
                'reduced', [], 'symmetric', false, 'bounds', [], ...
                'replace_value', NaN, 'tolerance', sqrt(eps), ...
                'iteration_limit', 50, 'r', 1, 'final', [], 'alpha', [], ...
                'cond_tolerance', [], 'slack_sign', [], ...
                'sweep_limit', 100, 'solver', [])
```

`tmpinv` normalizes `bounds`, builds the CLSP problem(s) (the full model or the block fits of the sweeps) and applies `replace_value`.

### TMPinv Options

`'S'` : *numeric matrix* with `numel(b_row)` + `numel(b_col)` rows, optional<br>
A diagonal sign slack (surplus) matrix with entries in *{0, ±1}* (a zero-padded subset of ±I; zero columns may be omitted):<br>
-   *0* enforces equality (== `b_row` or `b_col`),<br>
-  *1* enforces a less-than-or-equal (≤) condition,<br>
- *–1* enforces a greater-than-or-equal (≥) condition.

The first `numel(b_row)` rows correspond to the row totals, and the remaining `numel(b_col)` rows to the column totals. The conditions are imposed through slacks y ≥ 0 (`slack_sign`, `true` by default when `S` is supplied): a total with S_kk = ±1 is free on its feasible side and remains a least-squares row on its infeasible side. In the reduced model, `S` is ignored (with a warning).

`'M'` : *numeric matrix* of size *k × (m·p)*, optional<br>
A real model matrix, typically with entries in *{0, 1}*. Each row defines a linear restriction on the table stored row by row: cell (r, c) is column (r − 1)·p + c. Supply its right-hand side in `b_val`. In the reduced model, `M` must select individual cells (a cell may repeat).

`'b_row'` : *numeric vector*<br>
Right-hand side vector of row totals (of row groups if `i` > 1). Both `b_row` and `b_col` must be provided, with at least 2 finite entries each.

`'b_col'` : *numeric vector*<br>
Right-hand side vector of column totals (of column groups if `j` > 1). A vector (also a matrix of one row or column) is accepted.

`'b_val'` : *numeric vector* of length *k*<br>
Right-hand side vector of known cell values (finite).

`'i'` : *integer*, default = *1*<br>
Number of rows in a row group: each entry of `b_row` is the sum of `i` consecutive rows, and the table has m = `numel(b_row)` · `i` rows. Not supported in the reduced model.

`'j'` : *integer*, default = *1*<br>
Number of columns in a column group: each entry of `b_col` is the sum of `j` consecutive columns, and the table has p = `numel(b_col)` · `j` columns. Not supported in the reduced model.

`'zero_diagonal'` : *logical* or `'exact'`, default = `false`<br>
If `true`, adds the soft model rows x_kk = 0 for the diagonal cells (least-squares rows, traded off against the totals in an inconsistent system). If `'exact'`, sets the bounds of the diagonal cells to (0, 0), which makes them exactly zero; their bounds in `bounds` must admit 0.

`'reduced'` : a pair of *integer*s, optional<br>
Dimensions of the reduced problem. If specified, the problem is estimated by block-coordinate sweeps over contiguous submatrices of the original table. For example, `'reduced', [6 6]` implies *5×5* data blocks (edge blocks may be smaller). Each dimension must be at least 3. See [Reduced Models](#reduced-block-wise-models).

`'sweep_limit'` : *integer*, default = *100*<br>
Maximum number of sweeps, capped at 2³¹ − 1 and ignored in the full model. See the [cellwise stopping rule and residual check](#reduced-block-wise-models). If the limit is reached before the table settles, the last table is returned with a warning and `converged = false`.

`'symmetric'` : *logical*, default = `false`<br>
If `true`, enforces symmetry of the estimated solution matrix as x = 0.5 · (x + x'), which requires m = p. Applies to `result.x` only (after the sweeps in the reduced model). For symmetry of `result.model`, add explicit symmetry constraints to `M` in a full-model solve instead.

`'bounds'` : `[]`, a pair `[low high]` or an *(m·p) × 2* matrix, default = `[]`<br>
Bounds on cell values. If a single pair `[low high]` is given, it is applied to all m·p cells. Example: `[0 Inf]`. A matrix with m·p rows (row-major) and 2 columns gives one pair per cell. `NaN` and ±`Inf` denote an unbounded side and low = high fixes a cell; low ≤ high is required. The bounds are enforced exactly by CLSP (see [Bounds](#bounds)); in the reduced model, they are mapped to the blocks.

`'replace_value'` : *numeric*, `NaN` or `[]`, default = `NaN`<br>
Replacement value for the cells of a full or block model whose bounded first step did not converge (`model.status.step1` starting with *"not converged"*), and for the cells that violate their bounds by more than `tolerance` after the symmetrization, together with their mirror cells (so that the table stays symmetric). If `[]`, no cell is replaced. The replaced cells are marked in `result.replaced`. See [`replace_value`](#replace_value).

`'tolerance'` : *numeric*, default = `sqrt(eps)`<br>
Finite positive tolerance of the CLSP fit, the post-fit bound check and the reduced stopping rule and residual check. `[]` uses the default. The fit and post-fit checks use double precision for numeric tolerance inputs.

`'iteration_limit'` : *integer*, default = *50*<br>
Maximum number of passes of the bounded first step (after which the `lsqlin` fallback is used) and of iterations of the refinement loop (`r` > 1) in CLSP.

`'slack_sign'` : *logical* or `[]`, default = `[]`<br>
If `true`, the slacks of `S` must be ≥ 0. If `[]`, `true` if `S` is supplied, `false` otherwise. Ignored in the reduced model.

`'cond_tolerance'` : *numeric* or `[]`, default = `[]`<br>
Singular-value cutoff for the custom condition number function. If `[]`, the implementation uses an internal relative cutoff of `1e-14`.

### CLSP Options

The following options are passed to `clsp` of mclsp (of every block fit in the reduced model); see the mclsp documentation for the details.

`'r'` : *integer*, default = *1*<br>
Number of refinement iterations for the pseudoinverse-based estimator (used only with model rows `M`). For `r` > 1, the misfit of the model rows is moved into residual slacks, which changes the estimator. In the reduced model with more than one block, only `r` = 1 is supported (an input error otherwise).

`'final'` : *logical* or `[]`, default = `[]` (`true`)<br>
If `true`, Step 2 (the convex correction) is solved; if `false`, `x` is the Step 1 estimate.

`'alpha'` : *numeric* or `[]`, default = `[]`<br>
Regularization parameter (weight) of Step 2, a single value in [0, 1]:<br>
- `α = 0`: Lasso (L1 norm), solved with `linprog`<br>
- `α = 1`: Tikhonov Regularization/Ridge (L2 norm), solved with `quadprog` (retried with the exact dual Newton method if needed)<br>
- `0 < α < 1`: Elastic Net, solved with `quadprog`; its effect depends on the units of the table (e.g. thousands instead of units; see the limitations of mclsp)<br>
If `[]`, α = 1. A vector, `NaN`, `Inf` and values outside [0, 1] raise an `mclsp:input` error (the selection of α by NRMSE was removed in pyclsp 5.0.0; use `clsp_cv_alpha(result.model)`).

`'solver'` : *char* or `[]`, default = `[]`<br>
Choose `quadprog` at any α, `linprog` at α = 0 or `dual newton` at α = 1. By default mclsp retries `linprog` with `quadprog`, `quadprog` with dual Newton for Ridge or `quadprog` with tighter tolerances for Elastic Net. Naming a solver disables retries with another solver. The fit records `status.solver`, `status.retry`, `status.final` and `status.polish`.

`Z`, `rcond` and `scale` pass through to `clsp` in every fit. `Z` is a symmetric idempotent projector; bounds, signed slacks and column scaling require a diagonal projector. `rcond` is the relative rank cutoff (`[]` or `false`: the default; `true`: use `tolerance`; otherwise a number in [0, 1)). `scale = true` equilibrates columns and measures the Step 2 objective in the scaled coordinates. Options must conform to every block including edge blocks. Extra constraint rows in `C` cause a dimension error because there are no corresponding entries in `b`; use `M` and `b_val` for additional full-model equations.

`b`, `m` and `p` are accepted and ignored. `tmpinv` derives them from the totals, group sizes and known values. Uppercase `M` remains the model matrix. Passing `problem` is an error: every table fit uses `'ap'`.

### Value

A struct with the fields:

`full` : *logical*<br>
`true` if this result comes from the full (non-reduced) model.

`model` : *struct* or *cell array* of structs<br>
A single CLSP model or a cell array of models, one per reduced block in row-block order from the last sweep. Inspect `status`, `rho`, `residual`, the estimates, the rank and the goodness-of-fit statistics on the individual model. Pass it to `clsp_summary`, `clsp_corr`, `clsp_ttest` or `clsp_cv_alpha` (e.g. `clsp_summary(result.model{1})` for the first block).

`x` : *numeric matrix*<br>
Final estimated solution matrix of size *m × p*.

`replaced` : *logical matrix*<br>
Matrix of size *m × p* of the cells set to `'replace_value'` (all `false` if none).

`sweeps` : *integer* or `[]`<br>
Number of block sweeps in the reduced model (`[]` in the full model).

`converged` : *logical* or `[]`<br>
True if the sweeps settled, no last-sweep block had a failed bounded Step 1 and no cell was replaced. An inconsistent table can converge. `[]` in the full model.

`check` : *struct* or `[]`<br>
`change` is the stopping criterion of the last sweep (≤ 1: settled). `residual` is the largest residual of a returned total or known value in units of its tolerance (≤ 1: met). It is `NaN` if any cell was replaced. `check` is `[]` in the full model.

### Errors and Warnings

Invalid inputs raise an error with the identifier `mtmpinv:input` (the counterpart of *TMPinvInputError* in pytmpinv and `tmpinvError` in rtmpinv). Invalid options passed to CLSP raise an error with the identifier `mclsp:input`. A numerical step that does not reach its target issues a warning (`mtmpinv:warn` for the reduced model, `mclsp:warn` for a CLSP fit), and the result is still returned; the outcome is recorded in `model.status` (Example 6).

## Warnings and Troubleshooting

| Message | Cause and remedy |
|---|---|
| *mtmpinv:input*: i must be a positive whole number. / j must be a positive whole number. | `'i'` or `'j'` is fractional (e.g. 1.9), ≤ 0, `NaN`, infinite or non-numeric. |
| *mtmpinv:input*: Both b_row and b_col must be provided. / Minimum length for b_row and b_col is 2. / b_row and b_col must not contain inf or NaN. | Missing, too short or non-finite totals. |
| *mtmpinv:input*: b_row must be a numeric vector. (likewise `b_col`, `b_val`) | Non-numeric (e.g. `char`, `cell`) or complex data, or a matrix that is not a vector. |
| *mtmpinv:input*: Bounds length … does not match number of variables …. / bounds must be empty, a [low high] pair or an (m*p) x 2 matrix of [low high] pairs. / bounds must satisfy low <= high. | Malformed `'bounds'`: one pair or one row per cell (m·p rows). |
| *mtmpinv:input*: zero_diagonal must be true, false or 'exact'. / zero_diagonal = 'exact' requires bounds that admit 0 on the diagonal. | Invalid `'zero_diagonal'`, or bounds of a diagonal cell that exclude 0. |
| *mtmpinv:input*: S must have … rows. / S must be a zero-padded subset of +-I. | `'S'` must have one row per total (`numel(b_row)` + `numel(b_col)`) and entries in {0, ±1}, at most one nonzero per row and column. |
| *mtmpinv:input*: Both M and b_val must be defined. / M must have exactly … columns. / b_val must not contain inf or NaN. / M and b_val must have the same number of rows: … vs …. | Inconsistent known values. |
| *mtmpinv:input*: reduced must be a pair of whole numbers (rows, columns), each >= 3. / Each reduced block must be at least (3, 3), i.e. 2x2 data blocks. / Grouped totals (i, j > 1) are not supported in the reduced model. / r > 1 (the residual-sign refinement) is not supported in the reduced model with more than one block; …. / M must consist of rows of the identity matrix in the reduced model. / sweep_limit must be a positive whole number. | Unsupported reduced-model inputs; `'sweep_limit'` is checked in the reduced model only. |
| *mtmpinv:input*: symmetric = true requires a square matrix (m == p). / symmetric must be true or false. | `'symmetric'` for a non-square table, or a non-logical flag. |
| *mtmpinv:input*: replace_value must be empty, NaN or a number. | An invalid `'replace_value'`. |
| *mtmpinv:input*: tmpinv: options must be name-value pairs. / tmpinv: unknown option '…'. | Malformed name-value arguments (the prefix is *tmpinv* in both packages). |
| *mclsp:input*: alpha must be a single value in [0, 1] …. / tolerance must be a finite positive number. | An invalid `'alpha'` or `'tolerance'`, also in the reduced model. |
| Warning (`mtmpinv:warn`): User-provided S is ignored in the reduced model. | `'S'` together with `'reduced'`. |
| Warning (`mtmpinv:warn`): Reduced model: the block sweeps did not converge in … sweeps (…); increase sweep_limit. | The last table is returned; it may not reproduce the totals. Increase `'sweep_limit'` or use larger blocks. |
| Warning (`mtmpinv:warn`): a total or known value of the table is unmet … although the row and column totals agree. | The sweeps settled but a fitted row exceeds its tolerance. Check for conflicting known cells or bounds and compare with the full fit. |
| Warning (`mclsp:warn`): Bounded least-squares active set did not converge (…); using lsqlin BVLS | The result is a verified bounded least-squares solution (`status.step1` = *'bvls fallback'*); usually nothing to do. |
| Warning (`mclsp:warn`): Bounded least-squares active set did not converge (…); the last feasible estimate is kept | Not a verified least-squares solution: the cells of this (block) model are set to `'replace_value'`. Try a larger `'iteration_limit'`. |
| Warning (`mclsp:warn`): Step 2 failed (…); falling back to zhat | The Step 1 estimate (a bounded least-squares solution) is returned; try another solver (`'solver'`, *'dual newton'* at α = 1, or *'quadprog'*). |

## Limitations

- **Soft totals and known values.** The totals, known values and soft zero-diagonal rows are fitted in least squares. An individual row can still be met exactly in an inconsistent system (Examples 3, 4 and 6). For an exact restriction on a cell use `bounds`, including equal endpoints for fixed cells. `S` with signed slacks makes a total an inequality only on its feasible side.
- **Reduced model.** The sweeps of a reduced model converge toward a least-squares fit of the full problem, but not necessarily the minimum-norm (Step 2) solution of the full model, so that the estimate differs from the full-model estimate when the least-squares solution is not unique (Example 5). This holds if every block fit keeps the nonzero singular directions that the fit needs: the cutoff applies per block, so the result depends on the partition, and the number of sweeps can change with the units of the data although the stopping threshold is relative.
  - The convergence is linear and can be slow (several dozen sweeps of one CLSP fit per block); a sweep limit reached issues a warning. `M` must select cells, `r` > 1 (with more than one block), `S` and grouped totals are not supported, and `result.model` holds the block fits of the last sweep only.
- **Symmetrization after the fit.** `'symmetric', true` averages the estimate with its transpose after the fit: asymmetric bounds can then be violated (the cells are set to `replace_value`, Example 7), and known cells are preserved only if their mirror cells are known with the same values.
- **Step 2 needs active bounds.** Without bounds (and signed slacks), Step 2 returns the Step 1 estimate for every α.
- **Heuristic diagnostics.** The t-tests, the sensitivity bands and the correlogram of mclsp are heuristic diagnostics without statistical coverage (see the mclsp documentation).
- **Dense matrices.** All matrices are dense, and the number of unknowns is m·p: the canonical matrix of a full model has (m + p + k) × m·p entries, and mclsp computes its SVD and stores a (m·p) × (m·p) projector `Z`. A 40 × 40 table has 1600 unknowns in the full model (Example 5); much larger tables require the reduced model or another method (in rtmpinv's stress test, the full model exceeded 1 GB of memory from a 64 × 64 table on, while the reduced model completed 128 × 128 in about 200 MB).

## MATLAB-Specific Differences

- **Inputs.** Use name-value pairs, `[]` for an omitted input and numeric matrices for per-cell bounds. Use `NaN` for either open endpoint, `-Inf` for an open lower endpoint or `Inf` for an open upper endpoint. The cell order is row-major even though MATLAB stores matrices column by column.
- **Results.** MATLAB returns a struct without R's matched `call`. For the equivalent of `summary(result)` or `summary(result, i=k)` in R, use `clsp_summary(result.model)` or `clsp_summary(result.model{k})`.
- **Solvers.** The method uses [mclsp](https://github.com/econcz/mclsp#matlab-specific-differences). Solver names, retries and some active sets differ from R. For a nonunique Lasso fit, compare fitted rows, bounds and objective values.
- **Errors.** Malformed table inputs raise `mtmpinv:input`; malformed CLSP options raise `mclsp:input`.

## Tests and Parity

The regression suite uses analytical solutions, a bounded least-squares reference and frozen inputs from the verified Julia port. Run it with mclsp on the path or in a sibling folder:

```matlab
addpath('path/to/mtmpinv/tests'); test_mtmpinv
```

`runtests('tests/test_mtmpinv.m')` from the package directory runs the same suite. All 153 checks passed on R2026b with Optimization Toolbox and all 152 passed on R2025b without it and in GNU Octave 11.3. Both runs include full and reduced fits with `uint8(1)` tolerance and unbounded cells above 255.

**Comparison with rtmpinv 3.1.0 and rclsp 3.1.0.** R and MATLAB ran the same 217 frozen inputs, including the R examples and mixed-scale, inconsistent and sweep-limited tables. Below, *relative cell difference* means the maximum absolute cell difference divided by the largest magnitude among the input totals, known values and R cells.

| R2026b with Optimization Toolbox | Cases | Result |
|---|---:|---|
| Ridge (α = 1) | 117 full, 82 reduced | Maximum relative cell difference: 4.9·10⁻¹⁵ full and 4.8·10⁻¹¹ reduced. Three reduced fits took different numbers of sweeps (R → MATLAB: 49 → 51, 87 → 91 and 19 → 18). |
| Elastic Net (α = 0.5) | 5 full, 4 reduced | Maximum relative cell difference: 2.0·10⁻¹⁴. All four sweep counts matched. Full-model objectives agreed within 5.2·10⁻¹⁵. |
| Lasso (α = 0) | 9 full | Five tables agreed within 2.1·10⁻¹⁵ in absolute terms. In the other four, `linprog` and CLARABEL selected different minimizers, with maximum cell differences of 0.4544, 0.0149, 0.0958 and 0.0114. Their L1 objectives (6.888889, 0.068978, 1.183223 and 0.050756) agreed within 3.7·10⁻¹³. Maximum fitted-row difference was 1.3·10⁻¹³; both solvers reported zero bound violation. |

Replacement masks, convergence flags, reduced check decisions and last-fit Step 1 and final statuses matched R on all 217 inputs. Both implementations issued eight sweep-limit warnings and twelve unmet-row warnings on the same tables. Five Ridge tables differed in whether a last-sweep block used the feasible anchor or a polished solver result. The counts and scale factors of CLSP's warnings about badly scaled rows can also differ.

**R2025b without Optimization Toolbox.** Default Ridge used the dual Newton retry when a solver was needed. Maximum relative differences from R were again 4.9·10⁻¹⁵ full and 4.8·10⁻¹¹ reduced. At lower α, 12 of the 18 cases needed an unavailable solver in at least one fit. mclsp reported the fallback and kept its feasible Step 1 estimate. For example, on a 6 × 3 Elastic Net case the residual was 0.292145 on both platforms but the objective was 0.971591 without the toolbox versus R's optimum of 0.950272.

**Step 1 iteration limit.** A separate bounded 10 × 10 regression reached the default limit of 50 passes. On R2026b the `lsqlin` solution missed mclsp's componentwise KKT tolerance; R2025b had no `lsqlin`. Both marked the full table for replacement. At 200 passes both obtained R's residual of 0.2644864424. The reduced fit attained the same residual at the default limit.

## What's New in 1.1.4

Version 1.1.4 has a new cover image, which is now stored in the repository (`resources/mtmpinv.png`, with a small copy for GNU Octave in `doc/mtmpinv.png`); the code and the results are unchanged. The notes of versions 1.1.2, 1.1.1, 1.1.0 and 1.0.0 follow.

Version 1.1.2 republishes version 1.1.1 with the File Exchange metadata in the `.mltbx`: tags, a cover image and the Optimization Toolbox as a required product, which is needed only for a fit at α < 1; the code and the results are unchanged. The notes of versions 1.1.1, 1.1.0 and 1.0.0 follow.

Version 1.1.1 adds the MATLAB package definition `resources/mpackage.json` (version, identifier, release compatibility and dependencies) for MATLAB Central File Exchange and the MATLAB Package Manager (`mpminstall`), a File Exchange badge and the installation from File Exchange, the GitHub release and conda; the code and the results are unchanged. The notes of versions 1.1.0 and 1.0.0 follow.

Version 1.1.0 republishes version 1.0.0 (2026-12-06) under a new number for MATLAB Central File Exchange, which does not accept a version twice; the code and the results are unchanged, and the version references in the documentation are updated. Its dependencies are mclsp 1.1.0. The notes of version 1.0.0 follow.

Version 1.0.0 is the first release: the MATLAB implementation of rtmpinv 3.1.0 and pytmpinv 5.1.0 for every α on mclsp 1.0.0 (Optimization Toolbox); the toolbox-free version at α = 1 is mtmpinvl2. See [CHANGELOG.md](CHANGELOG.md) for the release notes.

- `tmpinv`: full table estimation from grouped or individual totals and linear model rows, with signed slacks, per-cell bounds, soft or exact diagonal zeros, optional symmetrization and `replaced` for the cells changed by `'replace_value'`.
- Reduced (block-wise) models: block-coordinate sweeps with repeated known cells, cellwise stopping tolerances, guarded extrapolation and a final check of the totals and known values, reported by `sweeps`, `converged` and `check`.
- Ridge, Lasso and Elastic Net fits with mclsp's solver selection, retries and fallbacks; each fit builds its own `b`, `m` and `p`, whatever the caller supplies.

## Citing

If you use TMPinv in your work, please cite the method:

Bolotov, I. (2025). CLSP: Linear Algebra Foundations of a Modular Two-Step Convex Optimization-Based Estimator for Ill-Posed Problems. *Mathematics*, *13*(21), 3476. [https://doi.org/10.3390/math13213476](https://doi.org/10.3390/math13213476)

and the version of the package you used:

mtmpinv, version 1.1.4: Tabular Matrix Problems via Pseudoinverse Estimation [MATLAB package]. [https://github.com/econcz/mtmpinv](https://github.com/econcz/mtmpinv)

```bibtex
@article{bolotov2025clsp,
  author  = {Bolotov, I.},
  title   = {{CLSP}: Linear Algebra Foundations of a Modular Two-Step Convex
             Optimization-Based Estimator for Ill-Posed Problems},
  journal = {Mathematics},
  year    = {2025},
  volume  = {13},
  number  = {21},
  pages   = {3476},
  doi     = {10.3390/math13213476}
}

@manual{mtmpinv,
  title   = {{mtmpinv}: Tabular Matrix Problems via Pseudoinverse Estimation},
  note    = {MATLAB package version 1.1.4},
  url     = {https://github.com/econcz/mtmpinv}
}
```

## Acknowledgments

The preparation of version 1.0.0 — code, tests and documentation — was assisted by Claude (Anthropic), an AI assistant.

## Bibliography
Bolotov, I. (2025). CLSP: Linear Algebra Foundations of a Modular Two-Step Convex Optimization-Based Estimator for Ill-Posed Problems. *Mathematics*, *13*(21), 3476. [https://doi.org/10.3390/math13213476](https://doi.org/10.3390/math13213476)

## License
MIT License — see the [LICENSE](LICENSE) file.
