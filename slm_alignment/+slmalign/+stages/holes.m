function res = holes(s)
%HOLES Find each burned hole in the ScanImage stacks (old process_holeburns_claude).
%   Each hole's stack is compared with the stack grabbed just before it at the
%   same Sutter position (the previous hole's, or the plane's reference), so the
%   only thing that changed is the new hole. With plane_mode 'max_plane' every
%   optotune plane is differenced separately and the strongest wins -- the hole
%   is sharp on one plane and the old average over all of them diluted it.
%   With search 'predicted', once predict_after holes are found a running
%   camera -> ScanImage fit says where the next should be, and the search is a
%   window there (falling back to the whole frame); the last n_previous holes are
%   always excluded so the same one is never found twice.
    c = s.cfg.holes;
    B = s.results.burn;
    plan = s.burned_plan();          % the plan these stacks were burned from
    T = plan.holes;
    nP = numel(plan.planes);
    rd = @(f) mean(slmalign.io.read_stack(f, nP, B.channels_saved, 'last'), 4);

    prev = rd(B.base_file);
    sz = [size(prev, 1) size(prev, 2)];
    [CC, RR] = meshgrid(1:sz(2), 1:sz(1));
    n = height(T);
    si_rc = nan(n, 2); z = nan(n, 1); plane_found = nan(n, 1);
    method = repmat({''}, n, 1);
    hist = zeros(0, 2);
    pairs = zeros(0, 4);        % [cam_row cam_col si_row si_col] of strong holes
    last_diff = [];
    todo = find(~T.skip);
    done = 0;
    for p = 1:nP
        rows = find(T.plane == p & ~T.skip)';
        if isempty(rows), continue; end
        have_ref = ~isempty(B.ref_files{p});
        if have_ref, prev = rd(B.ref_files{p}); end
        for i = rows
            cur = rd(B.files{i});
            if ~have_ref && i == rows(1)
                % No before-image at this Sutter position: the previous grab was
                % taken at the last plane's depth, so the whole slide refocused
                % between the two and the difference is not a hole. The old code
                % never detected these either (reference_per_plane = false).
                z(i) = 0;
                method{i} = 'no reference';
                prev = cur;
                done = done + 1;
                continue
            end
            excl = false(sz);
            for h = max(1, size(hist, 1) - c.n_previous):size(hist, 1)
                excl = excl | hypot(RR - hist(h, 1), CC - hist(h, 2)) <= c.excl_radius_si_px;
            end
            masks = {~excl};
            names = {'global'};
            if strcmp(c.search, 'predicted') && size(pairs, 1) >= c.predict_after
                A = [ones(size(pairs, 1), 1) pairs(:, 1:2)] \ pairs(:, 3:4);
                pr = [1 T.cam_row(i) T.cam_col(i)] * A;
                win = hypot(RR - pr(1), CC - pr(2)) <= c.search_radius_si_px;
                masks = [{win & ~excl}, masks]; %#ok<AGROW>
                names = [{'predicted'}, names]; %#ok<AGROW>
            end
            % Settle for the window only on a STRONG find: noise in a 40-px window
            % already scores above min_z, so stopping at min_z meant the whole-frame
            % fallback never ran and a hole outside the window was lost.
            best = struct('z', -Inf, 'r', NaN, 'c', NaN, 'q', NaN, 'how', '');
            for m = 1:numel(masks)
                cand = local_find(prev, cur, masks{m}, c, s.cfg);
                if cand.z > best.z
                    best = cand;
                    best.how = names{m};
                end
                if best.z >= c.fit_min_z, break; end
            end
            si_rc(i, :) = [best.r best.c];
            z(i) = best.z;
            plane_found(i) = best.q;
            method{i} = best.how;
            if best.z >= c.min_z
                hist(end+1, :) = [best.r best.c]; %#ok<AGROW>
            end
            if best.z >= c.fit_min_z
                pairs(end+1, :) = [T.cam_row(i) T.cam_col(i) best.r best.c]; %#ok<AGROW>
            end
            if ~isnan(best.q)
                last_diff = prev(:, :, best.q) - cur(:, :, best.q);
            end
            prev = cur;
            done = done + 1;
            s.progress(done / numel(todo), 'hole %d/%d', done, numel(todo));
            s.check_abort();
        end
    end
    detected = z >= c.min_z & ~T.skip;
    strong = z >= c.fit_min_z & ~T.skip;
    same_plane = plane_found(strong) == T.plane(strong);
    res = struct('si', [si_rc T.opt_z], 'z', z, 'plane_found', plane_found, ...
        'method', {method}, 'detected', detected, 'si_size', sz, 'last_diff', last_diff);
    res.summary = sprintf(['%d of %d burned holes found (z >= %g), %d strong enough to fit ' ...
        '(z >= %g); %d%% of those were sharpest on the plane they were burned for.'], ...
        nnz(detected), numel(todo), c.min_z, nnz(strong), c.fit_min_z, ...
        round(100 * mean(same_plane)));
    if s.plots, slmalign.plot.holes(s.axes_for('holes', 2), res, T); end
end

function best = local_find(prev, cur, mask, c, cfg)
    best = struct('z', -Inf, 'r', NaN, 'c', NaN, 'q', NaN, 'how', '');
    if strcmp(c.plane_mode, 'mean_all')
        [r, cc, zz] = slmalign.detect.hole_peak(mean(prev, 3), mean(cur, 3), mask, cfg);
        best = struct('z', zz, 'r', r, 'c', cc, 'q', NaN, 'how', '');
        return
    end
    for q = 1:size(cur, 3)
        [r, cc, zz] = slmalign.detect.hole_peak(prev(:, :, q), cur(:, :, q), mask, cfg);
        if zz > best.z
            best = struct('z', zz, 'r', r, 'c', cc, 'q', q, 'how', '');
        end
    end
end
