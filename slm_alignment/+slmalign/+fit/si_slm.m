function out = si_slm(holes, si_size, cfg)
%SI_SLM ScanImage <-> camera and ScanImage <-> SLM, from the detected holes.
%   out = slmalign.fit.si_slm(holes, si_size, cfg)  (old process_holeburns fits)
%
%   holes  .si  (n x 3: SI row, SI col, optotune plane)
%          .cam (n x 3: camera row, camera col, optotune plane) -- NOTE the third
%               coordinate is the optotune plane, not a camera depth. That is what
%               the old cam3XYZ was, and what function_SItoSLM expects SItoCam to
%               return (it feeds the result to OptZToCam as the plane).
%          .slm (n x 3), .z (n x 1 detection z-score), .detected (n x 1 logical)
%
%   Only holes detected at z >= fit_min_z and at least edge_si_px from the frame
%   edge are fitted.
    h = cfg.holes;
    si = holes.si; cam = holes.cam; slm = holes.slm;
    edge = h.edge_si_px;
    in_frame = si(:, 1) > edge & si(:, 1) < si_size(1) - edge & ...
               si(:, 2) > edge & si(:, 2) < si_size(2) - edge;
    use = holes.detected(:) & holes.z(:) >= h.fit_min_z & in_frame & ...
          all(isfinite([si cam slm]), 2);
    n_use = nnz(use);
    assert(n_use > 20, 'slmalign:fewHoles', ...
        ['Only %d hole(s) were found well enough to fit (z >= %g, inside the frame). ' ...
         'Look at the detection figure: raise the burn power, or check the stack ' ...
         'actually imaged the burned plane.'], n_use, h.fit_min_z);
    terms = slmalign.fit.model_terms(cfg.fit.si_terms);
    k = h.err_scalar; m = cfg.fit.outlier_mode; it = cfg.fit.max_iter;

    [SItoCam, ka] = slmalign.fit.poly3d_iterative(si(use, :), cam(use, :), terms, k, m, it);
    [CamToSI, kb] = slmalign.fit.poly3d_iterative(cam(use, :), si(use, :), terms, k, m, it);
    [SItoSLM, kc] = slmalign.fit.poly3d_iterative(si(use, :), slm(use, :), terms, k, m, it);
    [SLMtoSI, kd] = slmalign.fit.poly3d_iterative(slm(use, :), si(use, :), terms, k, m, it);

    idx = find(use);
    out = struct('SItoCam', SItoCam, 'CamToSI', CamToSI, 'SItoSLM', SItoSLM, 'SLMtoSI', SLMtoSI);
    out.used = use;
    out.kept = struct('si_to_cam', idx(ka), 'cam_to_si', idx(kb), 'si_to_slm', idx(kc), ...
        'slm_to_si', idx(kd));
    out.err = struct( ...
        'si_to_cam', slmalign.fit.rms_report(slmalign.fit.eval3d(SItoCam, si(use, :)), cam(use, :)), ...
        'cam_to_si', slmalign.fit.rms_report(slmalign.fit.eval3d(CamToSI, cam(use, :)), si(use, :)));
    out.summary = sprintf(['%d of %d holes fitted (%d excluded: weak or at the edge). ' ...
        'SI->camera %.2f px mean, camera->SI %.2f SI px mean (on the fitted holes).'], ...
        n_use, numel(use), numel(use) - n_use, out.err.si_to_cam.mean3d, out.err.cam_to_si.mean3d);
end
