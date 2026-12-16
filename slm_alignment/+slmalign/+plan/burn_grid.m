function plan = burn_grid(si_fit, slm_fit, cam_size, cfg)
%BURN_GRID Where to burn holes: a grid inside the ScanImage field, per plane.
%   plan = slmalign.plan.burn_grid(si_depth_fit, slm_camera_fit, cam_size, cfg)
%   (old "Determine ScanImage FOV boundaries" + "Plot Hole Burn Stuff")
%
%   The ScanImage field of view, in camera pixels, is the boundary of the grid
%   boxes the depth calibration saw on at least one plane (si_match_threshold).
%   A grid_n x grid_n grid over its bounding box (plus margin_frac), inside the
%   boundary, minus a random omit_frac so the pattern is unique, is burned on
%   every optotune plane -- shifted by a fraction of the pitch per plane so holes
%   on different planes do not overlap.
%
%   For each hole: camera depth from OptZToCam, SLM coordinates from camToSLM,
%   expected efficiency (de) from SLMtoPower. Holes outside the SLM box or with de
%   below the floor are SKIPPED (kept in the table, never burned or grabbed): the
%   old flow burned them at zero power and still grabbed a stack for each.
    b = cfg.burn;
    planes = b.planes;
    if isempty(planes), planes = si_fit.planes; end
    s = RandStream('mt19937ar', 'Seed', b.seed);

    inf_ = si_fit.in_fov > b.si_match_threshold;
    fx = si_fit.grid_xy(1, inf_); fy = si_fit.grid_xy(2, inf_);
    assert(numel(fx) >= 3, 'slmalign:noFov', ...
        'The ScanImage field of view could not be found from the depth calibration.');
    k = boundary(fx', fy');
    bx = fx(k); by = fy(k);
    rx = [max(min(bx) - cam_size(1) * b.margin_frac, 1), min(max(bx) + cam_size(1) * b.margin_frac, cam_size(1))];
    ry = [max(min(by) - cam_size(2) * b.margin_frac, 1), min(max(by) + cam_size(2) * b.margin_frac, cam_size(2))];
    xs = linspace(rx(1), rx(2), b.grid_n);
    ys = linspace(ry(1), ry(2), b.grid_n);
    [Y, X] = meshgrid(ys, xs);          % X varies fastest down a column, as the old loop
    X = X'; Y = Y';
    pts = [X(:)'; Y(:)'];
    pts = pts(:, inpolygon(pts(1, :), pts(2, :), bx, by));
    n = size(pts, 2);
    pts(:, randperm(s, n, round(n * b.omit_frac))) = [];

    side = ceil(sqrt(numel(planes)));
    off = [round((xs(2) - xs(1)) / side); round((ys(2) - ys(1)) / side)];

    rows = {};
    for p = 1:numel(planes)
        a = mod(p - 1, side); bb = floor((p - 1) / side);
        xy = pts + off .* [a; bb];
        oz = repmat(planes(p), 1, size(xy, 2));
        camz = polyvaln(si_fit.OptZToCam, [xy; oz]');
        slm = slmalign.fit.eval3d(slm_fit.camToSLM, [xy' camz]);
        de = polyvaln(slm_fit.SLMtoPower, slm);
        off_slm = slm(:, 1) < cfg.slm.x_range(1) | slm(:, 1) > cfg.slm.x_range(2) | ...
                  slm(:, 2) < cfg.slm.y_range(1) | slm(:, 2) > cfg.slm.y_range(2);
        low = de < b.de_floor;
        skip = off_slm | low | ~isfinite(de);
        why = repmat({''}, numel(de), 1);
        why(low) = {'low DE'};
        why(off_slm) = {'off SLM'};
        rows{end+1} = table(repmat(p, numel(de), 1), (1:numel(de))', xy(1, :)', xy(2, :)', ...
            oz', camz, slm, de, skip, why, ...
            'VariableNames', {'plane', 'k', 'cam_row', 'cam_col', 'opt_z', 'cam_z', 'slm', ...
                              'de', 'skip', 'skip_reason'}); %#ok<AGROW>
    end
    T = vertcat(rows{:});

    de = max(T.de, eps);
    T.power_mW = min(cfg.power.probe_mW * b.power_factor ./ de.^b.de_power_exponent, b.max_mW);
    t = min(b.base_time_s ./ de.^b.de_time_exponent, b.max_time_s);
    t(t > b.long_s) = t(t > b.long_s) * b.long_factor;
    T.burn_s = t;
    T.power_mW(T.skip) = 0;
    T.burn_s(T.skip) = 0;

    plan = struct();
    plan.holes = T;
    plan.planes = planes;
    plan.plane_cam_z = arrayfun(@(p) mean(T.cam_z(T.plane == p & ~T.skip), 'omitnan'), 1:numel(planes));
    plan.fov = struct('row', bx, 'col', by, 'grid_row', xs, 'grid_col', ys);
    plan.summary = sprintf(['%d holes per plane x %d planes = %d planned; %d skipped (%d low DE, ' ...
        '%d off the SLM). Burn %.0f-%.0f mW, %.2f-%.2f s.'], size(pts, 2), numel(planes), ...
        height(T), nnz(T.skip), nnz(strcmp(T.skip_reason, 'low DE')), ...
        nnz(strcmp(T.skip_reason, 'off SLM')), min(T.power_mW(~T.skip)), ...
        max(T.power_mW(~T.skip)), min(T.burn_s(~T.skip)), max(T.burn_s(~T.skip)));
end
