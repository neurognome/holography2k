function out = slm_camera(pts, cam_size, cfg, which)
%SLM_CAMERA SLM <-> camera position fits and the SLM -> power fit.
%   out = slmalign.fit.slm_camera(pts, cam_size, cfg, 'fine' | 'superfine')
%   (old process_holograms, and the same again at the end of superfine_holograms)
%
%   pts  .slm (n x 3), .cam (n x 3: row, col, depth um), .value (n x 1, the
%        Gaussian peak), .fwhm (n x 1)
%
%   Points are excluded for: the dead-pixel corner (1,1), touching the far image
%   edge, a depth outside the stage's limits, NaN, or a peak below min_value.
%   A held-out fraction is never fitted and is what the reported error is
%   measured on. Fits:
%     SLMtoCam, camToSLM   3D quadratic, iterative outlier rejection
%     SLMtoPower           sqrt(peak) normalised to its max -- 2P fluorescence to
%                          1P-like illumination, the old conversion
    f = cfg.fit.(which);
    slm = pts.slm(:, 1:3);
    cam = pts.cam;
    val = pts.value(:);
    n = size(slm, 1);

    corner = all(cam(:, 1:2) == 1, 2);
    edge = cam(:, 1) >= cam_size(1) - 1 | cam(:, 2) >= cam_size(2) - 1;
    depth = cam(:, 3) < f.depth_limits_um(1) | cam(:, 3) > f.depth_limits_um(2);
    nanv = any(~isfinite([slm cam val]), 2);
    dim = val < f.min_value;
    bad = corner | edge | depth | nanv | dim;
    use = find(~bad);
    assert(numel(use) > 40, 'slmalign:fewSpots', ...
        ['Only %d of %d holographic spots are usable for the %s fit. Check the ' ...
         'probe power and camera exposure.'], numel(use), n, which);

    test_l = slmalign.fit.holdout_split(numel(use), cfg.fit.holdout_frac, cfg.fit.seed);
    train = use(~test_l);
    test = use(test_l);
    terms = slmalign.fit.model_terms(cfg.fit.camera_terms);

    [SLMtoCam, keep_a, info_a] = slmalign.fit.poly3d_iterative(slm(train, :), cam(train, :), ...
        terms, f.err_scalar, cfg.fit.outlier_mode, cfg.fit.max_iter);
    [camToSLM, keep_b, info_b] = slmalign.fit.poly3d_iterative(cam(train, :), slm(train, :), ...
        terms, f.err_scalar, cfg.fit.outlier_mode, cfg.fit.max_iter);

    pxum = cfg.camera.px_per_um;
    err_cam = slmalign.fit.rms_report(slmalign.fit.eval3d(SLMtoCam, slm(test, :)), cam(test, :), pxum);
    err_slm = slmalign.fit.rms_report(slmalign.fit.eval3d(camToSLM, cam(test, :)), slm(test, :));
    rt = slmalign.fit.eval3d(SLMtoCam, slmalign.fit.eval3d(camToSLM, cam(test, :)));
    err_rt = slmalign.fit.rms_report(rt, cam(test, :), pxum);

    intv = sqrt(max(val, 0));
    intv = intv / max(intv(use));
    SLMtoPower = polyfitn(slm(train, :), intv(train), slmalign.fit.model_terms(cfg.fit.power_terms));
    pe = polyvaln(SLMtoPower, slm(test, :)) - intv(test);

    out = struct();
    out.SLMtoCam = SLMtoCam;
    out.camToSLM = camToSLM;
    out.SLMtoPower = SLMtoPower;
    out.slm = slm; out.cam = cam; out.value = val; out.intensity = intv;
    if isfield(pts, 'fwhm'), out.fwhm = pts.fwhm(:); else, out.fwhm = nan(n, 1); end
    out.used = false(n, 1); out.used(use) = true;
    out.train = train; out.test = test;
    out.kept_slm_to_cam = train(keep_a);
    out.kept_cam_to_slm = train(keep_b);
    out.fit_info = struct('slm_to_cam', info_a, 'cam_to_slm', info_b);
    out.excluded = struct('total', n, 'corner', nnz(corner), 'edge', nnz(edge & ~corner), ...
        'depth', nnz(depth & ~corner & ~edge), 'nan', nnz(nanv), 'dim', nnz(dim & ~nanv), ...
        'used', numel(use));
    out.err = struct('slm_to_cam', err_cam, 'cam_to_slm', err_slm, 'round_trip', err_rt, ...
        'power_mean', mean(abs(pe)), 'power_max', max(abs(pe)));
    out.summary = sprintf(['%s: %d of %d spots used, %d held out. SLM->camera error %.2f px ' ...
        'mean (x %.2f, y %.2f px, z %.2f um); round trip %.2f px. Power fit %.1f%% mean, %.1f%% max.'], ...
        which, numel(use), n, numel(test), err_cam.mean3d, err_cam.x, err_cam.y, err_cam.z, ...
        err_rt.mean3d, 100 * out.err.power_mean, 100 * out.err.power_max);
end
