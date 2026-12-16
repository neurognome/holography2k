function [coc, keep, info] = poly3d_iterative(ask, get, terms, err_scalar, mode, max_iter)
%POLY3D_ITERATIVE poly3d with outlier rejection (function_3DCoCIterative, no plot).
%   [coc, keep, info] = slmalign.fit.poly3d_iterative(ask, get, terms, k)
%   [...] = slmalign.fit.poly3d_iterative(ask, get, terms, k, mode, max_iter)
%
%   Fit, find points whose 3D error exceeds mean + k*std, drop, refit -- until
%   none exceed, max_iter passes, or too few points are left to support the model.
%
%   mode 'batch' (default): drop every point over the threshold each pass. This is
%       what actually ran: the repo-root function_3DCoCIterative (slowway = 0)
%       shadowed the alignment folder's copy because makePaths cd's to the root.
%   mode 'one_at_a_time': drop only the worst point per pass (that other copy).
%
%   keep  logical over the INPUT rows: true for the points the final fit used.
%         Rows with a NaN are never kept.
%   info  .n_in .n_kept .passes .converged (false = stopped by the point floor,
%         the old "Error Did Not Converge!") .rms (mean 3D error of the final fit
%         on its own points)
    if nargin < 5 || isempty(mode), mode = 'batch'; end
    if nargin < 6 || isempty(max_iter), max_iter = 500; end
    terms = slmalign.fit.model_terms(terms);
    n_terms = size(terms, 1);

    idx = find(all(isfinite(ask), 2) & all(isfinite(get), 2));
    n_in = size(ask, 1);
    assert(numel(idx) > n_terms, 'slmalign:tooFewPoints', ...
        'Only %d usable point(s) for a %d-term fit.', numel(idx), n_terms);

    passes = 0;
    converged = true;
    drop = false(numel(idx), 1);
    while true
        idx(drop) = [];
        passes = passes + 1;
        coc = slmalign.fit.poly3d(ask(idx, :), get(idx, :), terms);
        err = sqrt(sum((slmalign.fit.eval3d(coc, ask(idx, :)) - get(idx, :)).^2, 2));
        drop = err > mean(err) + std(err) * err_scalar;
        if strcmp(mode, 'one_at_a_time') && any(drop)
            [~, worst] = max(err);
            drop = false(size(drop));
            drop(worst) = true;
        end
        if ~any(drop) || passes > max_iter
            break
        end
        if numel(idx) - sum(drop) <= n_terms
            converged = false;
            break
        end
    end
    keep = false(n_in, 1);
    keep(idx) = true;
    info = struct('n_in', n_in, 'n_kept', numel(idx), 'passes', passes, ...
        'converged', converged, 'rms', mean(err));
end
