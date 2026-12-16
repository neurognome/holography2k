function test_slmalign_core()
%TEST_SLMALIGN_CORE  Offline tests for the alignment's pure functions.
%
%   >> cd slm_alignment/tests; test_slmalign_core
%
%   The fits, the spot/hole finders and the planners, on synthetic data with a
%   known answer. Each check names the old bug it guards against where there is one.
    slmalign_test_paths();
    t_poly3d();
    t_gauss_peak();
    t_box_profile();
    t_hole_peak();
    t_group_targets();
    t_superfine_targets();
    t_si_depth();
    t_burn_grid();
    t_stack_io();
    t_plane_vs_mean();
    fprintf('PASS test_slmalign_core\n');
end

function t_poly3d()
    s = RandStream('mt19937ar', 'Seed', 7);
    n = 600;
    ask = [rand(s, n, 1), rand(s, n, 1), 0.1 * (rand(s, n, 1) - 0.5)];
    truth = local_map(ask);
    get = truth + 0.2 * randn(s, n, 3);
    bad = randperm(s, n, 30);
    get(bad, :) = get(bad, :) + 60;                       % gross outliers
    get(5, 2) = NaN;                                      % a NaN row
    T = slmalign.fit.model_terms('quadratic_full');
    assert(size(T, 1) == 23 && size(slmalign.fit.model_terms('quadratic'), 1) == 11);

    % identical to the codebase's own function_3DCoC / function_Eval3DCoC
    ok = all(isfinite(get), 2);
    a = slmalign.fit.poly3d(ask(ok, :), get(ok, :), T);
    b = function_3DCoC(ask(ok, :), get(ok, :), T);
    assert(max(abs(slmalign.fit.eval3d(a, ask) - function_Eval3DCoC(b, ask)), [], 'all') < 1e-9, ...
        'poly3d/eval3d must match function_3DCoC/function_Eval3DCoC exactly');

    for mode = {'batch', 'one_at_a_time'}
        [coc, keep, info] = slmalign.fit.poly3d_iterative(ask, get, T, 2.5, mode{1}, 500);
        good = setdiff(1:n, [bad 5]);
        e = max(abs(slmalign.fit.eval3d(coc, ask(good, :)) - truth(good, :)), [], 'all');
        assert(e < 1.0, '%s: inliers must be fitted to < 1 px, got %.2f', mode{1}, e);
        assert(~any(keep(bad)), '%s: every gross outlier must be rejected', mode{1});
        assert(~keep(5), '%s: a NaN row is never kept', mode{1});
        assert(info.n_kept == nnz(keep) && info.converged, '%s: info', mode{1});
    end
    tst = slmalign.fit.holdout_split(100, 0.15, 1);
    assert(nnz(tst) == 15 && isequal(tst, slmalign.fit.holdout_split(100, 0.15, 1)), ...
        'the holdout split must be the requested size and reproducible');
end

function y = local_map(x)
    y = [40 + 700 * x(:, 1) + 30 * x(:, 1) .* x(:, 2) + 300 * x(:, 3), ...
         60 + 900 * x(:, 2) - 20 * x(:, 2).^2 + 50 * x(:, 1) .* x(:, 3), ...
         20 - 1400 * x(:, 3) + 10 * x(:, 1)];
end

function t_gauss_peak()
    z = linspace(-40, 40, 13);
    v = 80 * exp(-((z - 7.3) / 12).^2) + 2;
    [val, d, fw] = slmalign.fit.gauss_peak(z, v);
    assert(abs(d - 7.3) < 0.3 && abs(val - 80) < 5, 'peak depth/value');
    assert(abs(fw - 2 * sqrt(2 * log(2)) * 12 / sqrt(2)) < 1.5, 'FWHM formula');
    [val, d] = slmalign.fit.gauss_peak(z, zeros(size(z)));
    assert(isnan(val) && isnan(d), 'a flat profile has no peak');
end

function t_box_profile()
    img = zeros(100, 120, 5);
    for k = 1:5
        img(:, :, k) = k * exp(-(((1:100)' - 37).^2 + ((1:120) - 81).^2) / 8);
    end
    [prof, r, c] = slmalign.detect.box_profile(img, [40 78], 20);
    assert(r == 37 && c == 81, ...
        'box_profile must return whole-image coordinates exactly (the old superfine was +1)');
    assert(numel(prof) == 5 && prof(5) > prof(1), 'profile per plane');
    [rows, cols] = slmalign.detect.clipped_box([2 119], 5, [100 120]);
    assert(rows(1) == 1 && rows(end) == 7 && cols(1) == 114 && cols(end) == 120, 'clipping at both edges');
end

function t_hole_peak()
    cfg = slmalign.defaults(1100);
    s = RandStream('mt19937ar', 'Seed', 3);
    before = 100 + 3 * randn(s, 256);
    after = before + 1.5 * randn(s, 256);
    [R, C] = ndgrid(1:256, 1:256);
    after = after - 40 * exp(-((R - 140).^2 + (C - 60).^2) / (2 * 2.5^2));
    [r, c, z] = slmalign.detect.hole_peak(before, after, true(256), cfg);
    assert(abs(r - 140) <= 1 && abs(c - 60) <= 1 && z > 7, 'a burned hole must be found (z=%.1f)', z);
    mask = true(256); mask(120:160, 40:80) = false;
    [~, ~, z2] = slmalign.detect.hole_peak(before, after, mask, cfg);
    assert(z2 < z / 2, 'masking the hole out must drop the score');
end

function t_group_targets()
    s = RandStream('mt19937ar', 'Seed', 4);
    n = 250;
    xyz = [700 * rand(s, 1, n); 900 * rand(s, 1, n); 25 * randi(s, 5, 1, n)];
    c = slmalign.defaults(1100).fine;
    [groups, pz] = slmalign.plan.group_targets(xyz, c, 1);
    assert(numel(pz) == 5, 'one plane per coarse depth');
    used = [];
    for p = 1:numel(groups)
        for h = 1:numel(groups{p})
            g = groups{p}{h};
            assert(all(xyz(3, g) == pz(p)), 'a hologram only holds one plane''s targets');
            assert(numel(g) <= c.group_size, 'group too big');
            d = sqrt((xyz(1, g)' - xyz(1, g)).^2 + (xyz(2, g)' - xyz(2, g)).^2);
            d(1:numel(g) + 1:end) = Inf;
            assert(all(d(:) >= c.min_sep_px), 'targets of one hologram must be >= min_sep apart');
            used = [used g]; %#ok<AGROW>
        end
    end
    assert(numel(unique(used)) == numel(used), 'a target is in at most one hologram');
    assert(numel(used) > 0.8 * n, 'most targets should be grouped, got %d of %d', numel(used), n);
end

function t_superfine_targets()
    s = RandStream('mt19937ar', 'Seed', 5);
    cfg = slmalign.defaults(1100);
    n = 800;
    slm = [0.1 + 0.85 * rand(s, n, 1), 0.1 + 0.85 * rand(s, n, 1), -0.07 + 0.09 * rand(s, n, 1)];
    cam = local_map(slm);
    T = slmalign.fit.model_terms('quadratic_full');
    fit = struct('SLMtoCam', slmalign.fit.poly3d(slm, cam, T), ...
        'camToSLM', slmalign.fit.poly3d(cam, slm, T), 'cam', cam, 'used', true(n, 1));
    c = cfg.superfine;
    plan = slmalign.plan.superfine_targets(fit, c, cfg.slm, 1);
    allidx = [];
    for p = 1:numel(plan.groups)
        for h = 1:numel(plan.groups{p})
            g = plan.groups{p}{h};
            e = plan.expect(g, 1:2);
            d = sqrt(sum((permute(e, [1 3 2]) - permute(e, [3 1 2])).^2, 3));
            d(1:numel(g) + 1:end) = Inf;
            assert(all(d(:) >= c.min_sep_px), ...
                'superfine spacing must be enforced on the real targets (the old check was not)');
            allidx = [allidx g]; %#ok<AGROW>
        end
    end
    assert(numel(unique(allidx)) == numel(allidx), 'no candidate is used twice');
    want = c.planes * c.holos_per_plane * c.targets_per_holo;
    assert(numel(allidx) >= 0.5 * want, ...
        'superfine should plan most of its %d targets, planned %d', want, numel(allidx));
    assert(all(plan.slm(allidx, 1) >= 0 & plan.slm(allidx, 1) <= 1), 'targets on the SLM');
end

function t_si_depth()
    cfg = slmalign.defaults(1100);
    c = cfg.si_depth;
    [raw, truth] = local_si_raw(c);
    bg = struct('std', 1.5, 'n_frames', 10);
    out = slmalign.fit.si_depth(raw, bg, cfg);
    pred = polyvaln(out.OptZToCam, [repmat(raw.grid_xy, 1, numel(c.planes)); ...
        reshape(repmat(c.planes, size(raw.grid_xy, 2), 1), 1, [])]');
    ok = out.valid;
    err = abs(pred(ok) - truth(ok));
    assert(mean(err) < 2.5, 'OptZToCam must recover the plane depths (mean err %.2f um)', mean(err));
    assert(out.in_fov(1) == 0 && max(out.in_fov) == 1, 'grid boxes outside the SI field are never seen');
end

function [raw, truth] = local_si_raw(c)
    H = 480; W = 640;
    n = c.grid_n;
    xs = round(linspace(1, H, n + 2)); xs([1 end]) = [];
    ys = round(linspace(1, W, n + 2)); ys([1 end]) = [];
    [YY, XX] = meshgrid(ys, xs);
    XX = XX'; YY = YY';
    grid_xy = [XX(:)'; YY(:)'];
    np = numel(c.planes); ns = numel(c.sutter_um);
    vals = zeros(ns, n * n, np);
    truth = zeros(n * n, np);
    infov = grid_xy(1, :) > 90 & grid_xy(1, :) < 390 & grid_xy(2, :) > 120 & grid_xy(2, :) < 520;
    for k = 1:np
        D = -10 + 1.2 * c.planes(k) + 2e-5 * (grid_xy(1, :) - 240).^2 + 0.004 * (grid_xy(2, :) - 320);
        truth(:, k) = D';
        vals(:, :, k) = 50 * exp(-(c.sutter_um(:) - D).^2 / (2 * 5^2)) .* infov;
    end
    raw = struct('vals', vals, 'grid_xy', grid_xy, 'planes', c.planes, ...
        'sutter_um', c.sutter_um, 'n_frames', c.n_frames);
    truth = truth(:);
end

function t_burn_grid()
    cfg = slmalign.defaults(1100);
    [raw, ~] = local_si_raw(cfg.si_depth);
    si = slmalign.fit.si_depth(raw, struct('std', 1.5, 'n_frames', 10), cfg);
    s = RandStream('mt19937ar', 'Seed', 6);
    n = 800;
    slm = [0.1 + 0.85 * rand(s, n, 1), 0.1 + 0.85 * rand(s, n, 1), -0.07 + 0.09 * rand(s, n, 1)];
    cam = local_map(slm) .* [480 / 800, 640 / 1000, 1];
    T = slmalign.fit.model_terms('quadratic_full');
    pw = polyfitn(slm, 1 - 0.8 * ((slm(:, 1) - 0.5).^2 + (slm(:, 2) - 0.5).^2) * 4, ...
        slmalign.fit.model_terms('quadratic'));
    fit = struct('camToSLM', slmalign.fit.poly3d(cam, slm, T), 'SLMtoPower', pw);
    plan = slmalign.plan.burn_grid(si, fit, [480 640], cfg);
    H = plan.holes;
    assert(all(ismember(H.plane, 1:numel(si.planes))), 'every hole on a plane');
    p1 = H(H.plane == 1, :); p2 = H(H.plane == 2, :);
    assert(height(p1) == height(p2), 'the same grid on every plane');
    assert(any(p2.cam_col ~= p1.cam_col | p2.cam_row ~= p1.cam_row), ...
        'planes are offset so holes do not overlap');
    assert(all(H.power_mW(H.skip) == 0) && all(H.burn_s(~H.skip) > 0), 'skipped holes are not burned');
    assert(all(H.power_mW <= cfg.burn.max_mW), 'burn power capped');
    assert(all(H.burn_s <= cfg.burn.max_time_s * cfg.burn.long_factor + 1e-9), 'burn time capped');
end

function t_plane_vs_mean()
%   Why holes are found plane by plane: a hole sharp on ONE of 15 planes, found
%   on that plane, is lost when the 15 planes are averaged first (the old way).
    cfg = slmalign.defaults(1100);
    s = RandStream('mt19937ar', 'Seed', 8);
    np = 15; n = 96;
    before = 100 + 3 * randn(s, n, n, np);
    after = before + 3 * randn(s, n, n, np);
    [C, R] = meshgrid(1:n, 1:n);
    after(:, :, 9) = after(:, :, 9) - 18 * exp(-((R - 40).^2 + (C - 57).^2) / (2 * 2.5^2));
    zp = -Inf;
    for q = 1:np
        [r, cc, z] = slmalign.detect.hole_peak(before(:, :, q), after(:, :, q), true(n), cfg);
        if z > zp, zp = z; rq = [r cc]; end
    end
    [~, ~, zm] = slmalign.detect.hole_peak(mean(before, 3), mean(after, 3), true(n), cfg);
    assert(zp >= cfg.holes.fit_min_z && all(abs(rq - [40 57]) <= 1), ...
        'per plane, the hole is found and strong enough to fit (z %.1f)', zp);
    assert(zm < cfg.holes.fit_min_z, ...
        'averaged over 15 planes it should fall below the fit gate (z %.1f)', zm);
end

function t_stack_io()
    f = [tempname() '.tif'];
    c = onCleanup(@() delete(f));
    S = zeros(20, 30, 3, 2);
    for p = 1:3, for v = 1:2, S(:, :, p, v) = 10 * p + v; end, end
    slmalign.io.write_stack(f, S, [1 2]);
    R = slmalign.io.read_stack(f, 3, [1 2], 'last');
    assert(isequal(R, S), 'read_stack must undo write_stack, plane and volume order included');

    % channels that DIFFER, written in ScanImage's order (channel fastest), so a
    % reader that took the wrong channel or the wrong stride would be caught
    g = [tempname() '.tif'];
    c2 = onCleanup(@() delete(g));
    first = true;
    for v = 1:2, for p = 1:3, for ch = 1:2
        img = uint16(100 * ch + 10 * p + v) * ones(8, 9, 'uint16');
        if first, imwrite(img, g, 'tif'); first = false;
        else, imwrite(img, g, 'tif', 'WriteMode', 'append'); end
    end, end, end
    A = slmalign.io.read_stack(g, 3, [1 2], 1);
    B = slmalign.io.read_stack(g, 3, [1 2], 'last');
    assert(A(1, 1, 2, 2) == 122 && B(1, 1, 2, 2) == 222 && B(1, 1, 3, 1) == 231, ...
        'read_stack must pick the right channel, plane and volume out of the interleave');
    try
        slmalign.io.read_stack(f, 4, [1 2]);
        error('test:noThrow', 'a frame count that does not divide must be an error');
    catch err
        assert(strcmp(err.identifier, 'slmalign:stackShape'), 'got %s', err.identifier);
    end
end
