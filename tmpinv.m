function result = tmpinv(varargin)
%TMPINV Tabular Matrix Problems via Pseudoinverse Estimation (TMPinv).
%   RESULT = TMPINV('Name', Value, ...) estimates an m x p table with known
%   row and column totals (and optional known cells and bounds) by the
%   two-step CLSP estimator of mclsp. It normalizes the bounds, builds the
%   CLSP problem(s) (the full model or the block fits of the sweeps of a
%   reduced model) and applies symmetric and replace_value.
%   Requires mclsp 1.1.1 (2026-12-07). Written for MATLAB R2016b or later;
%   tested on R2026b, R2025b and GNU Octave 11.3, not on R2016b itself.
%
%   Syntax:
%
%     result = tmpinv('S', [], 'M', [], 'b_row', B_ROW, 'b_col', B_COL, ...
%                     'b_val', [], 'i', 1, 'j', 1, ...
%                     'zero_diagonal', false, 'reduced', [], ...
%                     'symmetric', false, 'bounds', [], ...
%                     'replace_value', NaN, 'tolerance', sqrt(eps), ...
%                     'iteration_limit', 50, 'r', 1, 'final', [], ...
%                     'alpha', [], 'cond_tolerance', [], ...
%                     'slack_sign', [], 'sweep_limit', 100, 'solver', [])
%
%   Methods:
%
%   The table is an allocation problem, AP (TM), of CLSP: the cells,
%   stored row by row, are the unknowns x; the totals are constraint rows
%   and the known cells model rows. Step 1 computes a pseudoinverse (with
%   bounds, a bounded least-squares) estimate; Step 2 selects, among the
%   equally well-fitting tables, the one closest to the unbounded Step 1
%   estimate in a Lasso, Ridge or Elastic Net sense (alpha).
%
%   With the default identity projector and no scaling, write A = [C S;
%   M 0] and b = [b_row; b_col; b_val]. C sums groups of rows and columns.
%   For r = 1, Step 1 minimizes ||A_k*z - b||_2 under the bounds and
%   slack signs, where A_k retains the singular directions selected by
%   rcond. Its fitted rows w* = A_k*zhat are fixed in Step 2. With
%   d = z - zhat0 (the unbounded pseudoinverse anchor), Step 2 minimizes
%   (1-alpha)*||d||_1 + alpha*||d||_2^2 subject to A_k*z = w* and the
%   same bounds. Ridge gives the unique minimum-norm fit. Lasso can
%   return different tables with the same objective and fitted rows.
%
%   Remarks:
%
%   - The totals and the known cells are least-squares rows, met exactly
%     only if they are consistent with each other and with the bounds; the
%     bounds are enforced exactly.
%   - model.rho is the residual of the retained system A_k under the
%     bounds; model.residual is that of the returned estimate on the
%     original rows. They agree (up to solver accuracy) unless singular
%     values were discarded.
%   - With a feasible anchor, no solver is needed for any alpha. With
%     active bounds, inspect model.status.final, solver, retry and polish.
%     A Step 2 fallback keeps the Step 1 fit and loses the selection by
%     alpha; by itself this does not trigger replace_value.
%
%   TMPinv Options:
%
%     'S' : numeric matrix with numel(b_row) + numel(b_col) rows, optional
%       A diagonal sign slack (surplus) matrix with entries in {0, +-1} (a
%       zero-padded subset of +-I; zero columns may be omitted):
%       - 0 enforces equality (== b_row or b_col);
%       - 1 enforces a less-than-or-equal (<=) condition;
%       - -1 enforces a greater-than-or-equal (>=) condition.
%       The first numel(b_row) rows correspond to the row totals and the
%       remaining numel(b_col) rows to the column totals. The conditions
%       are imposed through slacks y >= 0 (slack_sign, true by default when
%       S is supplied): a total with S_kk = +-1 is free on its feasible side
%       and remains a least-squares row on its infeasible side. In the
%       reduced model, S is ignored (with a warning). An S with the
%       required number of rows and zero columns is equivalent to [].
%
%     'M' : numeric matrix of size k x (m*p), optional
%       A real model matrix, typically with entries in {0, 1}. Each row
%       defines a linear restriction on the table (row-major; cell (r, c)
%       is column (r - 1)*p + c). The corresponding right-hand side values
%       must be provided in b_val. This block encodes known cell values
%       (least-squares rows, like the totals). In the reduced model, M must
%       consist of rows of an identity matrix (known cells; a cell may
%       repeat).
%
%     'b_row' : numeric vector
%       Right-hand side of the row totals (of the row groups if i > 1).
%       Both b_row and b_col must be provided, with at least 2 finite
%       entries each.
%
%     'b_col' : numeric vector
%       Right-hand side of the column totals (of the column groups if
%       j > 1). A vector (also a matrix of one row or column) is accepted.
%
%     'b_val' : numeric vector of length k
%       Right-hand side of the known cell values (finite).
%
%     'i' : integer, default = 1
%       Number of rows in a row group: each entry of b_row is the sum of i
%       consecutive rows, and the table has m = numel(b_row)*i rows. Not
%       supported in the reduced model.
%
%     'j' : integer, default = 1
%       Number of columns in a column group: each entry of b_col is the sum
%       of j consecutive columns, and the table has p = numel(b_col)*j
%       columns. Not supported in the reduced model.
%
%     'zero_diagonal' : logical or 'exact', default = false
%       If true, adds the soft model rows x_kk = 0 for the diagonal cells
%       (least-squares rows, traded off against the totals in an
%       inconsistent system). If 'exact', sets the bounds of the diagonal
%       cells to (0, 0), which makes them exactly zero; their bounds in
%       bounds must admit 0. A known diagonal cell and its soft zero row
%       are both fitted.
%
%     'reduced' : a pair of integers, optional
%       Dimensions of the reduced problem. If specified, the table is
%       estimated by block-coordinate sweeps over contiguous submatrices of
%       the original table, one block at a time with the others fixed. For
%       example, 'reduced', [6 6] implies 5 x 5 data blocks (edge blocks
%       may be smaller). Each dimension must be at least 3. See Reduced
%       model below.
%
%     'sweep_limit' : integer, default = 100
%       Maximum number of block sweeps in the reduced model (ignored in the
%       full model). Values above 2^31 - 1 are capped. If the cellwise
%       stopping rule is not met, a warning reports the last change and
%       the last table is returned with converged = false.
%
%     'symmetric' : logical, default = false
%       If true, symmetrizes the estimated table as x = 0.5*(x + x'), which
%       requires m = p. Applies to result.x only (after the sweeps in the
%       reduced model). For symmetry of result.model, add explicit symmetry
%       constraints to M in a full-model solve instead.
%
%     'bounds' : [], a pair [low high] or an (m*p) x 2 matrix, default = []
%       Bounds on the cell values. A single pair [low high] applies to all
%       m*p cells, e.g. [0 Inf]. A matrix with m*p rows (row-major) and 2
%       columns gives one pair per cell. NaN on either side, -Inf on the
%       left or Inf on the right means unbounded. Equal finite endpoints
%       fix a cell; low <= high is required. CLSP enforces the bounds in
%       both steps. In the reduced model they are mapped to the blocks.
%
%     'replace_value' : numeric, NaN or [], default = NaN
%       Replacement value for the cells of a full or block model whose
%       bounded Step 1 did not converge (model.status.step1 starting with
%       'not converged') and for the cells that violate their bounds by
%       more than tolerance after the symmetrization, together with their
%       mirror cells (so that the table stays symmetric). If [], no cell is
%       replaced. The replaced cells are marked in result.replaced.
%
%     'tolerance' : numeric, default = sqrt(eps)
%       Positive finite tolerance of the CLSP fit, the post-fit check of
%       bounds and the stopping rule and residual check of the reduced
%       model. [] uses the default.
%
%     'iteration_limit' : integer, default = 50
%       Maximum number of passes of the bounded Step 1 (after which the
%       lsqlin fallback is used) and of iterations of the refinement loop
%       (r > 1) in CLSP.
%
%     'slack_sign' : logical or [], default = []
%       If true, the slacks of S must be >= 0. If [], true if S is
%       supplied, false otherwise. Ignored in the reduced model.
%
%     'cond_tolerance' : numeric or [], default = []
%       Relative singular-value cutoff of the condition numbers. If [], the
%       internal cutoff of 1e-14 is used.
%
%   CLSP Options:
%
%   The following options are passed to clsp of mclsp (of every block fit
%   in the reduced model); see the mclsp documentation for the details.
%
%     'r' : integer, default = 1
%       Number of refinement iterations of Step 1 (used only with model rows
%       M). For r > 1, the misfit of the model rows is moved into residual
%       slacks, which changes the estimator. In the reduced model with more
%       than one block, only r = 1 is supported (an error otherwise).
%
%     'final' : logical or [], default = [] (true)
%       If true, Step 2 (the convex correction) is solved; if false, x is
%       the Step 1 estimate.
%
%     'alpha' : numeric or [], default = []
%       Weight of the Step 2 objective, a single value in [0, 1]:
%       - alpha = 0: Lasso (L1 norm), solved by linprog;
%       - alpha = 1: Tikhonov regularization or Ridge (L2 norm), solved by
%         quadprog (retried with the exact dual Newton method if needed);
%       - 0 < alpha < 1: Elastic Net, solved by quadprog; its effect
%         depends on the units of the table (e.g. thousands instead of
%         units; see the limitations of mclsp).
%       If [], alpha = 1. A vector, NaN, Inf and values outside [0, 1]
%       raise an mclsp:input error. For cross-validation over model rows,
%       pass an individual CLSP fit to clsp_cv_alpha.
%
%     'solver' : char or [], default = []
%       By default, linprog at alpha = 0 retries with quadprog. At alpha
%       > 0, quadprog retries with dual Newton at 1 or tighter tolerances
%       at intermediate weights. Choose 'quadprog' at any alpha, 'linprog'
%       at 0 or 'dual newton' at 1. A named solver disables retries with
%       other solvers. linprog, quadprog and lsqlin require Optimization
%       Toolbox; dual Newton needs only MATLAB.
%
%     'Z', 'rcond', 'scale', 'C' : optional CLSP arguments
%       Z is a symmetric idempotent projector on the unknowns (default:
%       identity). Bounds, signed slacks and scaling require diagonal Z.
%       rcond sets the relative singular-value cutoff of each fit: [] or
%       false uses sqrt(max(nonzero row count, column count)*eps), true
%       uses tolerance and a number in [0, 1) sets it directly. With
%       scale=true, CLSP equilibrates the columns and minimizes the norms
%       in scaled coordinates. Z must conform to every fit, including
%       the edge blocks. C is passed through but extra rows cause a
%       dimension error because the table already supplies all entries
%       of b. Use M and b_val for additional equations in the full model.
%       b, m and p are ignored: totals, known values and group sizes
%       determine them. Uppercase M is the model matrix. problem is
%       always 'ap' and cannot be supplied.
%
%   Reduced model:
%     Start from the minimum-norm fit of the totals, insert each known
%     value (the mean for repeated cells) and clip to the bounds. During
%     each Gauss-Seidel sweep, fit every block to the remaining totals
%     with the other blocks fixed. Keep repeated observations as separate
%     rows. With one block and no S the fit equals the full fit for all r.
%     With multiple blocks and r = 1 the sweeps approach a least-squares
%     fit when the needed directions survive each block's cutoff. This fit
%     need not give the full model's Step 2 solution.
%
%     For each cell, let s be the larger of its magnitude and the smallest
%     |b_k| + sum|x| among its row, column and known-value equations.
%     Its change tolerance is t = tolerance*s + 30*eps*max(norm(b),max|x|).
%     Measure the largest absolute change in units of t. For a steady
%     contraction with ratio 0.5 <= q < 1 over three sweeps, multiply the
%     change by max(1,q/(1-q)) to account for the remaining error. A
%     change <= 1 settles the sweeps. An extrapolation along the last
%     step by q/(1-q) is clipped to the bounds and undone if the next
%     sweep changes more. That trial sweep cannot declare convergence.
%
%     Check each total and known value against sqrt(tolerance) times its
%     terms plus four times the sum of its cells' change tolerances. Warn
%     if a settled table misses an equation although the sums of row and
%     column totals agree within the smallest total tolerance. Disagreeing
%     totals cannot all be met; report their residual without this warning.
%
%   Value:
%
%   A struct with the fields:
%
%     full : logical
%       true if this result comes from the full (non-reduced) model.
%
%     model : struct or cell array of structs
%       A single CLSP model in the full model, or a cell array of models of
%       the blocks in the reduced model (row-block by row-block; the fits of
%       the last sweep). Each model holds the CLSP results, e.g. status,
%       rho, residual, zhat, zhat0, rank, fixed, the condition numbers and
%       the goodness-of-fit statistics, and can be passed to clsp_summary,
%       clsp_corr, clsp_ttest and clsp_cv_alpha (e.g.
%       clsp_summary(result.model{1}) for the first block).
%
%     x : numeric matrix
%       Final estimated table of size m x p.
%
%     replaced : logical matrix
%       Matrix of size m x p of the cells set to 'replace_value' (all false
%       if none).
%
%     sweeps : integer or []
%       Number of block sweeps in the reduced model ([] in the full model).
%
%     converged : logical or []
%       True if the sweeps settled, no last-sweep block had a failed
%       bounded Step 1 and no cell was replaced. An inconsistent table
%       can converge. [] in the full model.
%
%     check : struct or []
%       change: stopping criterion of the last sweep (<= 1: settled).
%       residual: largest residual of a returned total or known value in
%       units of its tolerance (<= 1: met). It is recomputed after
%       symmetrization and is NaN if any cell was replaced. The warning
%       concerns the table before symmetrization. [] in the full model.
%
%   Errors and Warnings:
%
%   Invalid inputs raise an error with the identifier mtmpinv:input (the
%   counterpart of TMPinvInputError in pytmpinv and tmpinvError in
%   rtmpinv). Invalid options passed to CLSP raise an error with the
%   identifier mclsp:input. A numerical step that does not reach its
%   target issues a warning (mtmpinv:warn for the reduced model,
%   mclsp:warn for a CLSP fit), and the result is still returned; the
%   outcome of a fit is recorded in model.status. Increase sweep_limit
%   for unsettled sweeps. For an unmet total or known value, check for
%   conflicting observations or bounds and compare with the full fit.
%
%   Limitations:
%     A soft zero or a known cell may be missed even with correct totals.
%     Use equal bounds for fixed cells. Averaging a table with its
%     transpose may break asymmetric bounds or change an unpaired known
%     value. For a large table, the dense full SVD and (m*p)^2 projector
%     can dominate memory. Block fits reduce memory at the cost of extra
%     sweeps. CLSP's diagnostic bands and t-tests are heuristic.
%
%   Examples:
%     r = tmpinv('b_row', [6 5 6], 'b_col', [3 6 8], 'bounds', [0 Inf]);
%     r.x
%     r = tmpinv('b_row', [1 10 10], 'b_col', [1 10 11], ...
%                'bounds', [0 Inf], 'alpha', 0);
%     [r.model.rho, norm(r.model.z - r.model.zhat0, 1)]
%     r = tmpinv('b_row', 1:4, 'b_col', 1:4, 'bounds', [0 Inf], ...
%                'M', [1 zeros(1,15)], 'b_val', 1, 'reduced', [3 3]);
%     r.check
%     clsp_summary(r.model{1})
%
%   Reference:
%     I. Bolotov (2025), "CLSP: Linear Algebra Foundations of a Modular
%     Two-Step Convex Optimization-Based Estimator for Ill-Posed
%     Problems", Mathematics 13(21), 3476. doi:10.3390/math13213476.
%
%   See also CLSP, CLSP_SUMMARY, CLSP_CV_ALPHA, TMPINVL2, TMPINVI.
d = struct('S', [], 'M', [], 'b_row', [], 'b_col', [], 'b_val', [], ...
           'i', 1, 'j', 1, 'zero_diagonal', false, 'reduced', [], ...
           'symmetric', false, 'bounds', [], 'replace_value', NaN, ...
           'tolerance', sqrt(eps), 'iteration_limit', 50, 'r', 1, ...
           'final', [], 'alpha', [], 'cond_tolerance', [], ...
           'slack_sign', [], 'sweep_limit', 100);
[o, kw] = parse_(d, varargin);
if isempty(o.tolerance), o.tolerance = sqrt(eps); end % [] is the default
if ~(isscalar(o.symmetric) && (islogical(o.symmetric) || ...
        (isnumeric(o.symmetric) && isreal(o.symmetric) && ...
         (o.symmetric == 0 || o.symmetric == 1))))     % 'no' is not false
    error('mtmpinv:input', 'symmetric must be true or false.');
end
symmetric = logical(o.symmetric);
if ~isempty(o.replace_value) && ~(isnumeric(o.replace_value) && ...
        isreal(o.replace_value) && isscalar(o.replace_value))
    error('mtmpinv:input', 'replace_value must be empty, NaN or a number.');
end
% real numeric data (a complex value was rejected as "not a numeric vector")
for nm = {'S', 'M', 'b_row', 'b_col', 'b_val'}
    v = o.(nm{1});
    if isnumeric(v) && ~isreal(v)
        error('mtmpinv:input', '%s must be real, not complex.', nm{1});
    end
end
% (m), (p) Dimensions of the table from the totals
if isempty(o.b_row) || isempty(o.b_col)
    error('mtmpinv:input', 'Both b_row and b_col must be provided.');
end
b_row = vec_(o.b_row, 'b_row'); b_col = vec_(o.b_col, 'b_col');
if numel(b_row) < 2 || numel(b_col) < 2
    error('mtmpinv:input', 'Minimum length for b_row and b_col is 2.');
end
if ~(all(isfinite(b_row)) && all(isfinite(b_col)))
    error('mtmpinv:input', 'b_row and b_col must not contain inf or NaN.');
end
i = whole_(o.i, 'i'); j = whole_(o.j, 'j');
m = numel(b_row) * i; p = numel(b_col) * j;
if m * p > 2147483647                                  % as in rtmpinv
    error('mtmpinv:input', ['i and j are too large: the table would ' ...
          'have more than %d cells.'], 2147483647);
end
lohi = bounds_(o.bounds, m * p);                       % (m*p) x 2
% (zero_diagonal) Set the bounds of the diagonal cells to [0 0]
if isa(o.zero_diagonal, 'string') && isscalar(o.zero_diagonal)
    o.zero_diagonal = char(o.zero_diagonal);
end
exact = ischar(o.zero_diagonal);
if exact
    if ~strcmp(o.zero_diagonal, 'exact')
        error('mtmpinv:input', ...
              'zero_diagonal must be true, false or ''exact''.');
    end
    for k = 1:min(m, p)
        idx = (k - 1) * p + k;
        if lohi(idx, 1) > 0 || lohi(idx, 2) < 0
            error('mtmpinv:input', ['zero_diagonal = ''exact'' requires ' ...
                  'bounds that admit 0 on the diagonal.']);
        end
        lohi(idx, :) = [0 0];
    end
    zd = false;
elseif isscalar(o.zero_diagonal) && (islogical(o.zero_diagonal) || ...
        (isnumeric(o.zero_diagonal) && isreal(o.zero_diagonal) && ...
         (o.zero_diagonal == 0 || o.zero_diagonal == 1)))
    zd = logical(o.zero_diagonal);
else
    error('mtmpinv:input', 'zero_diagonal must be true, false or ''exact''.');
end
if any(isfinite(lohi(:))), bnd = lohi; else, bnd = []; end
% (S), (M), (b_val) Process the parameters and assert conformity
S = o.S;
if ~isequal(S, [])
    if ~((isnumeric(S) || islogical(S)) && ndims(S) == 2)
        error('mtmpinv:input', 'S must be a numeric matrix.');
    end
    S = full(double(S));
    n_rows = numel(b_row) + numel(b_col);
    if size(S, 1) ~= n_rows
        error('mtmpinv:input', 'S must have %d rows.', n_rows);
    end
    if ~all(S(:) == -1 | S(:) == 0 | S(:) == 1) || ...
            max([sum(abs(S), 1), 0]) > 1 || max([sum(abs(S), 2); 0]) > 1
        error('mtmpinv:input', 'S must be a zero-padded subset of +-I.');
    end
    if size(S, 2) == 0, S = []; end                    % no slack columns
end
M = o.M; b_val = o.b_val;
if ~isequal(M, [])
    if isequal(b_val, [])
        error('mtmpinv:input', 'Both M and b_val must be defined.');
    end
    if ~((isnumeric(M) || islogical(M)) && ndims(M) == 2)
        error('mtmpinv:input', 'M must be a numeric matrix.');
    end
    M = full(double(M));
    if size(M, 2) ~= m * p
        error('mtmpinv:input', 'M must have exactly %d columns.', m * p);
    end
end
if ~isequal(b_val, [])
    if isequal(M, [])
        error('mtmpinv:input', 'Both M and b_val must be defined.');
    end
    if ~(isnumeric(b_val) || islogical(b_val))
        error('mtmpinv:input', 'b_val must be a numeric vector.');
    end
    b_val = full(double(b_val(:)));
    if ~all(isfinite(b_val))
        error('mtmpinv:input', 'b_val must not contain inf or NaN.');
    end
    if size(M, 1) ~= numel(b_val)
        error('mtmpinv:input', ['M and b_val must have the same number ' ...
              'of rows: %d vs %d.'], size(M, 1), numel(b_val));
    end
else
    M = []; b_val = zeros(0, 1);
end
clsp_args = [{'tolerance', o.tolerance, 'iteration_limit', ...
              o.iteration_limit, 'r', o.r, 'final', o.final, 'alpha', ...
              o.alpha, 'cond_tolerance', o.cond_tolerance}, kw];
% a fit whose bounded Step 1 kept the last feasible point
fail_ = @(mod) strncmp(mod.status.step1, 'not converged', 13);

if isempty(o.reduced)
    % (result) Full model: one CLSP fit
    if isempty(o.slack_sign), ss = ~isempty(S); else, ss = o.slack_sign; end
    model = clsp('problem', 'ap', 'b', [b_row; b_col; b_val], 'S', S, ...
                   'M', M, 'm', m, 'p', p, 'i', i, 'j', j, ...
                   'zero_diagonal', zd, 'bounds', bnd, 'slack_sign', ss, ...
                   clsp_args{:});
    x = model.x;
    tol = model.tolerance;                            % validated double
    rep = repmat(fail_(model), m, p);
    is_full = true; sweeps = []; converged = []; check = [];
else
    % (result) Reduced model: block-coordinate sweeps
    red = o.reduced;
    if ~(isnumeric(red) && isreal(red) && numel(red) == 2 && ...
            all(isfinite(red(:))) && all(red(:) >= 1) && ...
            all(red(:) == round(red(:))))
        error('mtmpinv:input', ['reduced must be a pair of whole numbers ' ...
              '(rows, columns), each >= 3.']);
    end
    if any(red < 3)
        error('mtmpinv:input', ['Each reduced block must be at least ' ...
              '(3, 3), i.e. 2x2 data blocks.']);
    end
    red = min(double(red(:)).', 2147483647);
    if i ~= 1 || j ~= 1
        error('mtmpinv:input', ['Grouped totals (i, j > 1) are not ' ...
              'supported in the reduced model.']);
    end
    % r > 1 only with one block (the full model): the residual-sign
    % refinement builds the slacks of a block from the residuals of that
    % block, which change between the block updates, so that the sweeps do
    % not minimize a common objective (a 4x4 table with unit totals, a known
    % unit diagonal and x >= 0, whose only solution is the identity, gave
    % 0.625 on the diagonal with reduced = [3 3], r = 2 and every block
    % 'optimal'); an invalid r is left to CLSP (mclsp:input)
    if isnumeric(o.r) && isscalar(o.r) && isreal(o.r) && isfinite(o.r) && ...
            o.r > 1 && (m > red(1) - 1 || p > red(2) - 1)
        error('mtmpinv:input', ...
              ['r > 1 (the residual-sign refinement) is not ' ...
               'supported in the reduced model with more than one block; ' ...
               'use r = 1 or the full model.']);
    end
    sweep_limit = min(whole_(o.sweep_limit, 'sweep_limit'), 2147483647);
    m_sub = red(1) - 1; p_sub = red(2) - 1;
    % the soft zero diagonal as known zeros (the block fits do not add it)
    if zd
        M_diag = zeros(min(m, p), m * p);
        for k = 1:min(m, p), M_diag(k, (k - 1) * p + k) = 1; end
        M = [M; M_diag]; b_val = [b_val; zeros(min(m, p), 1)];
    end
    % (cells), (vals) Cell and value of every model row, repeated cells
    % kept as separate rows; (X_true) their mean, used only as a start
    cells = zeros(0, 1); vals = zeros(0, 1);
    if ~isempty(M)
        near0 = abs(M) <= 1e-8; near1 = abs(M - 1) <= 1e-8 + 1e-5;
        if ~(all(near0(:) | near1(:)) && all(sum(near1, 2) == 1))
            error('mtmpinv:input', ['M must consist of rows of the ' ...
                  'identity matrix in the reduced model.']);
        end
        [~, cells] = max(near1, [], 2);
        cells = cells(:); vals = b_val;
    end
    n_obs = accumarray(cells, 1, [m * p, 1]);
    s_obs = accumarray(cells, vals, [m * p, 1]);
    X_true = NaN(m * p, 1);
    X_true(n_obs > 0) = s_obs(n_obs > 0) ./ n_obs(n_obs > 0);
    X_true = reshape(X_true, p, m).';
    r_obs = floor((cells - 1) / p) + 1; c_obs = mod(cells - 1, p) + 1;
    % (f_b) Size of the totals and known values, for the rounding floor of
    % the stopping rule and of the check
    f_b = norm_([b_row; b_col; vals]);
    if ~isempty(S)
        warning('mtmpinv:warn', ...
                'User-provided S is ignored in the reduced model.');
    end
    % (x_lb), (x_ub) Bounds on the cells
    x_lb = reshape(lohi(:, 1), p, m).'; x_ub = reshape(lohi(:, 2), p, m).';
    % (x) Start: the minimum-norm table of the totals, with the known values
    % inserted and clipped to the bounds
    shift = (sum(b_col) - sum(b_row)) / (m + p);      % LS shift of totals
    x = (b_row + shift) / p + ((b_col - shift) / m).' - ...
        (sum(b_row) + m * shift) / (m * p);
    x(~isnan(X_true)) = X_true(~isnan(X_true));
    x = min(max(x, x_lb), x_ub);
    blocks = zeros(0, 4);
    for rs = 1:m_sub:m
        for cs = 1:p_sub:p
            blocks(end + 1, :) = [rs, min(rs + m_sub - 1, m), ...
                                  cs, min(cs + p_sub - 1, p)];   %#ok<AGROW>
        end
    end
    rep = false(m, p);
    % (x) Block-coordinate (Gauss-Seidel) sweeps on the full problem
    steps = {};                                        % changes since a jump
    keep = [];                                         % (x, change) before
    q_s = [NaN, 0];                                    % last steady q, sweep
    wait = 0;                                          % no jump before it
    done = false;                                      % the rule was met
    f_q = 1;                                           % q/(1 - q), at least 1
    for n_sweep = 1:sweep_limit
        x_prev = x;
        model = cell(1, size(blocks, 1));
        for q = 1:size(blocks, 1)
            rs = blocks(q, 1):blocks(q, 2); cs = blocks(q, 3):blocks(q, 4);
            x_rest = x; x_rest(rs, cs) = 0;            % other blocks
            b_sub = [b_row(rs) - sum(x_rest(rs, :), 2); ...
                     b_col(cs) - sum(x_rest(:, cs), 1).'];
            M_sub = [];
            if isempty(bnd)
                B_sub = [];
            else
                idx = reshape(((rs(:) - 1) * p + cs(:).').', [], 1);
                B_sub = lohi(idx, :);
            end
            if ~isempty(cells)
                inb = ismember(r_obs, rs) & ismember(c_obs, cs);
                if any(inb)                            % the original rows
                    loc = (r_obs(inb) - rs(1)) * numel(cs) + ...
                          (c_obs(inb) - cs(1)) + 1;
                    b_sub = [b_sub; vals(inb)];        %#ok<AGROW>
                    Ib = eye(numel(rs) * numel(cs));
                    M_sub = Ib(loc, :);
                end
            end
            tmp = clsp('problem', 'ap', 'b', b_sub, 'M', M_sub, ...
                         'm', numel(rs), 'p', numel(cs), 'bounds', B_sub, ...
                         clsp_args{:});
            model{q} = tmp;
            x(rs, cs) = tmp.x;
            rep(rs, cs) = fail_(tmp);
        end
        % every cell within tol of its own scale (normwise, tol*max|x|
        % stopped a 4x4 table with a cell of 1e8 and a known unit diagonal
        % after 22 sweeps at 0 to 0.22 on the diagonal, while the unit cells
        % still moved by 0.5 per sweep), in units of its tolerance (<= 1:
        % settled); an all-zero table stops at once
        tol = model{1}.tolerance;                     % common to all blocks
        t_x = tol * scale_(x, b_row, b_col, cells, vals);
        fl_x = floor_(x, f_b);
        change = ratio_(abs(x - x_prev), t_x, fl_x);
        % a pending extrapolation (below) is kept if the sweep from it
        % changed the table less than the sweep before it; otherwise the
        % table before it is restored (early sweeps are not yet in their
        % asymptotic contraction) and no extrapolation follows for 10
        % sweeps; a kept one does not end the sweeps (a sweep from it can
        % barely move a cell that the next sweep moves 60 times as much)
        jumped = ~isempty(keep);
        if jumped
            if change > keep.change
                x = keep.x; change = keep.change;
                steps = {}; keep = []; wait = n_sweep + 10;
                continue;
            end
            keep = []; steps = {};
        end
        % (q) A steady contraction of the last three sweeps: with q close
        % to 1, a change within tolerance can leave an error of
        % change*q/(1 - q), so that the rule asks for that estimate; the
        % last steady q counts for 10 sweeps (the ratios of a slow
        % contraction fluctuate, and an extrapolation restarts the steps)
        steps{end + 1} = x - x_prev;                   %#ok<AGROW>
        steps = steps(max(1, numel(steps) - 2):end);
        qn = contraction_(steps, t_x + fl_x);
        if ~isnan(qn), q_s = [qn, n_sweep]; end
        if n_sweep - q_s(2) < 10, q_e = q_s(1); else, q_e = NaN; end
        if ~isnan(q_e), f_q = max(1, q_e / (1 - q_e)); else, f_q = 1; end
        if change * f_q <= 1 && ~jumped
            done = true;
            break;
        end
        % (x) Extrapolation of the steady contraction: the error decays as
        % q^k along the last step, and x + q/(1 - q)*(x - x_prev), clipped
        % to the bounds, skips its tail; the next sweep starts from it, and
        % the one after it decides convergence
        if ~isnan(qn) && n_sweep >= wait && n_sweep + 1 < sweep_limit
            keep = struct('x', x, 'change', change);
            x = min(max(x + qn / (1 - qn) * steps{end}, x_lb), x_ub);
        end
    end
    if ~done
        % with the factor of a slow contraction
        if f_q > 1
            slow = sprintf('; times q/(1 - q) = %.3g of a slow contraction, %.3e', ...
                           f_q, change * f_q);
        else
            slow = '';
        end
        warning('mtmpinv:warn', '%s', sprintf(['Reduced model: the block ' ...
                'sweeps did not converge in %d sweeps (largest change of ' ...
                'a cell %.3e times its tolerance%s); increase ' ...
                'sweep_limit.'], n_sweep, change, slow));
    end
    % (check) Every total and known value of the full table; a settled
    % sweep can still be far from the fit if the sweeps contract slowly or
    % if known values or bounds conflict with the totals. Totals that
    % disagree cannot be met by any table (their least-squares fit misses
    % them, as in the full model), so that they are only reported in
    % result.check
    [chk_res, agree] = check_(x, b_row, b_col, cells, vals, tol, f_b);
    if done && agree && chk_res > 1
        warning('mtmpinv:warn', '%s', sprintf(['Reduced model: after %d ' ...
                'sweeps, a total or known value of the table is unmet by ' ...
                '%.3e times its tolerance, although the row and column ' ...
                'totals agree (known values or bounds that conflict with ' ...
                'the totals, or sweeps that stopped far from the fit); ' ...
                'compare with the full model.'], n_sweep, chk_res));
    end
    is_full = false; sweeps = n_sweep;
    % the sweeps settled and every block fit of the last sweep converged
    % (set to false below if a cell is replaced)
    converged = done && ~any(rep(:));
    check = struct('change', change * f_q, 'residual', chk_res);
end
% (x) Symmetrize the table after the fit
if symmetric
    if m ~= p
        error('mtmpinv:input', ...
              'symmetric = true requires a square matrix (m == p).');
    end
    x = 0.5 * (x + x.');
    % the residual of the returned table (the warning above concerns the
    % sweeps: the symmetrization can miss a known value whose mirror cell
    % differs, as in the full model)
    if ~is_full
        check.residual = check_(x, b_row, b_col, cells, vals, tol, f_b);
    end
end
% (result) Replace non-converged and out-of-bound values
xv = reshape(x.', [], 1);
rv = reshape(rep.', [], 1) | (xv < lohi(:, 1) - tol) | ...
     (xv > lohi(:, 2) + tol);
rep = reshape(rv, p, m).';
if symmetric, rep = rep | rep.'; end                   % mirrored cells
if isempty(o.replace_value)
    rep(:) = false;
else
    x(rep) = o.replace_value;
end
% a replaced cell is not a settled one
if ~is_full && any(rep(:))
    converged = false;
    check.residual = NaN;
end
result = struct('full', is_full, 'model', {model}, 'x', x, 'replaced', rep, ...
                'sweeps', sweeps, 'converged', converged, 'check', check);
end

function [o, kw] = parse_(d, args)
% name-value pairs (exact names, else case-insensitive if unique: 'm' and
% 'M' differ); C, Z, rcond, scale and solver are passed to clsp (kw),
% m, p and b are ignored (set by tmpinv), problem is an error
o = d;
if mod(numel(args), 2) ~= 0
    error('mtmpinv:input', 'tmpinv: options must be name-value pairs.');
end
own = fieldnames(d);
pass = {'C'; 'Z'; 'rcond'; 'scale'; 'solver'};
skip = {'m'; 'p'; 'b'};
names = [own; pass; skip; {'problem'}];
kw = {};
for k = 1:2:numel(args)
    name = args{k};
    if isa(name, 'string') && isscalar(name), name = char(name); end
    if ~(ischar(name) && isrow(name))
        error('mtmpinv:input', 'tmpinv: option names must be strings.');
    end
    hit = find(strcmp(names, name), 1);
    if isempty(hit)
        hit = find(strcmpi(names, name));
        if numel(hit) ~= 1, hit = []; end
    end
    if isempty(hit)
        error('mtmpinv:input', 'tmpinv: unknown option ''%s''.', name);
    end
    nm = names{hit};
    if hit <= numel(own)
        o.(nm) = args{k + 1};
    elseif any(strcmp(pass, nm))
        kw = [kw, {nm, args{k + 1}}];                  %#ok<AGROW>
    elseif strcmp(nm, 'problem')
        error('mtmpinv:input', ['option problem is set by tmpinv ' ...
              '(problem = ''ap'') and cannot be passed.']);
    end                                                % m, p, b: ignored
end
end

function v = vec_(v, name)
% a real vector, or a matrix of one row or column
if ~((isnumeric(v) || islogical(v)) && isreal(v))
    error('mtmpinv:input', '%s must be a numeric vector.', name);
end
if ndims(v) > 2 || min(size(v)) > 1
    error('mtmpinv:input', ['%s must be a vector (or a matrix of one ' ...
          'row or column), got shape (%s).'], name, ...
          strjoin(arrayfun(@num2str, size(v), 'UniformOutput', false), ', '));
end
v = full(double(v(:)));
end

function v = whole_(v, name)
% a scalar, finite, positive whole number
if ~(isnumeric(v) && isscalar(v) && isreal(v) && isfinite(v) && v >= 1 && ...
        v == round(v))
    error('mtmpinv:input', '%s must be a positive whole number.', name);
end
v = full(double(v));
end

function lohi = bounds_(bounds, n)
% an n x 2 matrix of [low high] (NaN, -Inf/Inf: an unbounded side)
if isequal(bounds, [])
    lohi = [-Inf(n, 1), Inf(n, 1)];
    return;
end
if (isnumeric(bounds) || islogical(bounds)) && ~isreal(bounds)
    error('mtmpinv:input', 'bounds must be real, not complex.');
end
if isnumeric(bounds) && isempty(bounds)               % e.g. zeros(0, 2)
    error('mtmpinv:input', ['Bounds length 0 does not match number of ' ...
          'variables %d.'], n);
end
if ~((isnumeric(bounds) || islogical(bounds)) && ndims(bounds) == 2 && ...
        size(bounds, 2) == 2)
    error('mtmpinv:input', ['bounds must be empty, a [low high] pair or ' ...
          'an (m*p) x 2 matrix of [low high] pairs.']);
end
if size(bounds, 1) ~= 1 && size(bounds, 1) ~= n
    error('mtmpinv:input', ['Bounds length %d does not match number of ' ...
          'variables %d.'], size(bounds, 1), n);
end
lohi = repmat(full(double(bounds)), n / size(bounds, 1), 1);
lo = lohi(:, 1); hi = lohi(:, 2);
lo(isnan(lo)) = -Inf; hi(isnan(hi)) = Inf;
if any(lo > hi) || any(lo == Inf) || any(hi == -Inf)
    error('mtmpinv:input', 'bounds must satisfy low <= high.');
end
lohi = [lo, hi];
end

function s = norm_(v)
% ||v||_2, scaled by max|v| (no overflow above 1.3e154 or underflow below
% 1e-154); 0 for an empty or all-zero v
s = max([abs(v(:)); 0]);
if s > 0, s = s * sqrt(sum((v(:) / s) .^ 2)); end
end

function [row, col, val] = terms_(x, b_row, b_col, cells, vals)
% the terms |b_k| + sum |x_ij| of the row totals, the column totals and the
% known values (row-major cells, values vals) of x
a = abs(x); ar = reshape(a.', [], 1);
row = abs(b_row) + sum(a, 2); col = abs(b_col) + sum(a, 1).';
val = abs(vals) + ar(cells);
end

function e = residuals_(x, b_row, b_col, cells, vals)
% the residuals of the row totals, the column totals and the known values
xr = reshape(x.', [], 1);
e = [sum(x, 2) - b_row; sum(x, 1).' - b_col; xr(cells) - vals];
end

function s = scale_(x, b_row, b_col, cells, vals)
% the scale of each cell for the stopping rule of the sweeps:
% max(|x_ij|, the smallest terms of its row, column and known values). A
% cell enters its row, its column and its known values; a change within
% tolerance of the smallest of them meets each of them to its own scale.
% Cells that tend to 0 keep the scale of their row or column.
[row, col, val] = terms_(x, b_row, b_col, cells, vals);
s = min(row + zeros(1, numel(col)), col.' + zeros(numel(row), 1));
if ~isempty(cells)                                     % repeated: smallest
    s_val = accumarray(cells, val, [numel(x), 1], @min, Inf);
    s = min(s, reshape(s_val, size(x, 2), size(x, 1)).');
end
s = max(abs(x), s);
end

function f = floor_(x, f_b)
% the rounding floor 30*eps*max(||b||_2, max|x|) of the sweeps (the floor
% of the row check of CLSP); it scales with the units and is 0 for an
% all-zero table
f = 30 * eps * max([f_b; abs(x(:)); 0]);
end

function r = ratio_(d, t, fl)
% max d_k/(t_k + fl), the largest change or residual d in units of its
% tolerance t + fl (0 for none, Inf for a nonzero d with a zero tolerance)
tl = t + fl;
ok = ~isnan(tl) & tl > 0;
q = zeros(size(d));
q(ok) = d(ok) ./ tl(ok);
q(~ok & ~isnan(d) & d > 0) = Inf;
r = max([q(:); 0]);
end

function q = contraction_(steps, t)
% the factor q by which the last three steps of the sweeps contract, or NaN
% if they do not contract steadily. Each step is measured by the root mean
% square of its cells in units of their tolerances t (of the last sweep);
% q is steady if 0.5 <= q < 1 and the two ratios differ by at most
% 0.25*(1 - q), which bounds the error of q/(1 - q) by about a quarter.
q = NaN;
if numel(steps) < 3, return; end
ok = ~isnan(t) & t > 0;
c = zeros(1, 3);
for k = 1:3
    v = zeros(size(t));
    v(ok) = steps{k}(ok) ./ t(ok);
    c(k) = sqrt(mean(v(:) .^ 2));
end
if any(isnan(c)) || c(1) <= 0 || c(2) <= 0, return; end
q3 = c(3) / c(2); q1 = c(2) / c(1);
if 0.5 <= q3 && q3 < 1 && abs(q3 - q1) <= 0.25 * (1 - q3), q = q3; end
end

function [res, agree] = check_(x, b_row, b_col, cells, vals, tol, f_b)
% the largest residual of a total or known value of x in units of its
% tolerance (<= 1: met; NaN for a cell of NaN) and whether the row and
% column totals agree. The tolerance of an equation is sqrt(tol)*(its
% terms), as the row check of CLSP, plus 4 times the tolerances of the
% stopping rule of its cells, 4*sum(tol*s_ij + floor): a settled cell lies
% within about one of them of the fit, or within q/(1 - q) <= 4 of them if
% its own contraction q <= 0.8 is slower than the one measured. The totals
% agree if their sums differ by at most the smallest tolerance of a total.
[row, col, val] = terms_(x, b_row, b_col, cells, vals);
t_x = 4 * (tol * scale_(x, b_row, b_col, cells, vals) + floor_(x, f_b));
tr = reshape(t_x.', [], 1);
tol_k = [sqrt(tol) * row + sum(t_x, 2); sqrt(tol) * col + sum(t_x, 1).'; ...
         sqrt(tol) * val + tr(cells)];
e = abs(residuals_(x, b_row, b_col, cells, vals));
agree = abs(sum(b_row) - sum(b_col)) <= ...
        min(tol_k(1:numel(b_row) + numel(b_col)));
if any(isnan(e)), res = NaN; else, res = ratio_(e, tol_k, 0); end
end
