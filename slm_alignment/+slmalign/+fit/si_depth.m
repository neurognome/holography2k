function out = si_depth(raw, bg, cfg)
%SI_DEPTH Optotune plane <-> camera depth, from the ScanImage depth sweep.
%   out = slmalign.fit.si_depth(raw, bg, cfg)    (old process_optotune)
%
%   raw  from the si_depth stage: .vals (n_sutter x n_grid x n_planes, mean of
%        each grid box at each Sutter step), .grid_xy (2 x n_grid, [row; col]),
%        .planes, .sutter_um, .n_frames
%   bg   from the background stage: .std, .n_frames
%
%   For every grid box and optotune plane, the Sutter position where the box was
%   brightest is the camera depth of that plane there. Boxes too dim, saturated,
%   or peaking outside depth_limits_um are excluded (NaN). Two fits:
%     camToOpto  (cam row, cam col, cam depth um) -> optotune plane
%     OptZToCam  (cam row, cam col, optotune plane) -> cam depth um
%   and in_fov, the fraction of planes each grid box was seen on, which is what
%   defines the ScanImage field of view for the burn plan.
    c = cfg.si_depth;
    vals = raw.vals;
    [~, n_grid, n_planes] = size(vals);
    planes = raw.planes(:)';
    z = raw.sutter_um(:);

    switch lower(c.peak_method)
        case 'max'
            [pv, b] = max(vals, [], 1);
            peak_val = reshape(pv, n_grid, n_planes);
            peak_depth = reshape(z(b), n_grid, n_planes);
        case 'gauss'
            peak_val = nan(n_grid, n_planes);
            peak_depth = nan(n_grid, n_planes);
            for i = 1:n_grid
                for k = 1:n_planes
                    [peak_val(i, k), peak_depth(i, k)] = slmalign.fit.gauss_peak(z, vals(:, i, k));
                end
            end
        otherwise
            error('slmalign:peakMethod', 'si_depth.peak_method must be max or gauss.');
    end

    n0 = numel(peak_val);
    thresh = c.thresh_k * bg.std / sqrt(bg.n_frames + raw.n_frames);
    dim = peak_val < thresh;
    % Saturation is a property of the MEASURED values, not of a fitted amplitude
    % (a Gaussian through a bright, unsaturated box can overshoot the camera max).
    sat = reshape(max(vals, [], 1), n_grid, n_planes) >= c.saturation;
    deep = peak_depth < c.depth_limits_um(1) | peak_depth > c.depth_limits_um(2);
    bad = dim | sat | deep | ~isfinite(peak_depth);
    peak_val(bad) = NaN;
    peak_depth(bad) = NaN;

    grid_xy = raw.grid_xy;
    cam_xyz = [repmat(grid_xy, 1, n_planes); peak_depth(:)'];   % 3 x (n_grid*n_planes)
    opt_z = repmat(planes, n_grid, 1);
    opt_z = opt_z(:);
    valid = isfinite(cam_xyz(3, :))';
    assert(sum(valid) > 30, 'slmalign:siDepthEmpty', ...
        ['Only %d grid box(es) x plane(s) passed the ScanImage depth thresholds. Is ' ...
         'ScanImage imaging the slide (gain, power), and is the Sutter reference near ' ...
         'the imaging plane?'], sum(valid));

    test = slmalign.fit.holdout_split(numel(valid), cfg.fit.holdout_frac, cfg.fit.seed);
    train = valid & ~test;
    check = valid & test;
    terms = slmalign.fit.model_terms(cfg.fit.optotune_terms);

    camToOpto = polyfitn(cam_xyz(:, train)', opt_z(train), terms);
    in2 = [repmat(grid_xy, 1, n_planes); opt_z'];
    OptZToCam = polyfitn(in2(:, train)', peak_depth(train), terms);

    e1 = polyvaln(camToOpto, cam_xyz(:, check)') - opt_z(check);
    e2 = polyvaln(OptZToCam, in2(:, check)') - peak_depth(check);

    out = struct();
    out.peak_val = peak_val;
    out.peak_depth = peak_depth;
    out.grid_xy = grid_xy;
    out.planes = planes;
    out.cam_xyz = cam_xyz;
    out.opt_z = opt_z;
    out.valid = valid;
    out.in_fov = mean(isfinite(peak_val), 2);
    out.camToOpto = camToOpto;
    out.OptZToCam = OptZToCam;
    out.threshold = thresh;
    out.excluded = struct('total', n0, 'dim', nnz(dim), 'saturated', nnz(sat & ~dim), ...
        'out_of_range', nnz(deep & ~dim & ~sat), 'kept', nnz(valid));
    out.err = struct('cam_to_opto_mean', mean(abs(e1)), 'cam_to_opto_max', max(abs(e1)), ...
        'opto_to_cam_mean_um', mean(abs(e2)), 'opto_to_cam_max_um', max(abs(e2)), ...
        'n_test', nnz(check));
    out.summary = sprintf(['%d of %d box x plane points kept (%d dim, %d saturated, %d out of ' ...
        'range). Held-out error: optotune->camera %.2f um mean (%.2f max); camera->optotune ' ...
        '%.2f planes-units mean.'], out.excluded.kept, n0, out.excluded.dim, ...
        out.excluded.saturated, out.excluded.out_of_range, out.err.opto_to_cam_mean_um, ...
        out.err.opto_to_cam_max_um, out.err.cam_to_opto_mean);
end
