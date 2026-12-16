function test_replay()
%TEST_REPLAY  replay_slm_alignment on a run folder and on an old-style workspace.
%
%   >> cd slm_alignment/tests; test_replay        (~1 min)
%
%   1. Replaying a finished run with the same config reproduces its calibration
%      exactly (the analysis is deterministic: every random choice is seeded).
%   2. Replaying with an override changes only what it should.
%   3. An OLD-format workspace -- the variables align_slm_to_camera_scope2k
%      saved, built here from a simulated run -- converts and replays, and its
%      calibration agrees with the run it was built from.
    slmalign_test_paths();
    base = tempname(); mkdir(base);
    cleanup = onCleanup(@() local_rm(base));
    w = slmalign.hw.SimWorld('Seed', 21);
    P = struct('calib_dir', fullfile(base, 'c'), 'run_root', fullfile(base, 'r'), ...
        'scratch', fullfile(base, 's'));
    s = run_slm_alignment('Simulate', true, 'World', w, 'Config', struct('paths', P), ...
        'SetReference', true, 'Plots', false);
    s.close();

    % ---- 1. same config: identical ------------------------------------------------
    logf = fullfile(s.run_dir, 'run.log');
    before = dir(logf);
    [r1, c1] = replay_slm_alignment(s.run_dir, 'Plots', false);
    after = dir(logf);
    assert(after.bytes == before.bytes, 'a replay must not write to the source run''s log');
    assert(max(c1.xy_px) < 1e-6 && max(c1.z_um) < 1e-6, ...
        'a replay with the same config must reproduce the calibration exactly (%.3g px)', max(c1.xy_px));
    assert(isfile(fullfile(s.run_dir, 'stage_si_fit.mat')), 'the source run is untouched');
    assert(~strcmp(r1.run_dir, s.run_dir), 'the replay is its own folder');

    % ---- 2. an override ----------------------------------------------------------
    [~, c2] = replay_slm_alignment(s.run_dir, 'Plots', false, ...
        'Config', struct('holes', struct('search', 'global')));
    fprintf('global hole search vs predicted: %s\n', c2.summary);
    assert(mean(c2.xy_px) < 1, 'both searches should agree on a clean simulated slide');

    % ---- 3. an old workspace -------------------------------------------------------
    L = local_legacy(s);
    f = fullfile(base, 'CalibWorkspace_1100.mat');
    save(f, '-struct', 'L', '-v7.3');
    [r3, c3] = replay_slm_alignment(f, 'Plots', false, 'SISize', s.results.holes.si_size);
    fprintf('legacy workspace replay vs the run it came from: %s\n', c3.summary);
    assert(mean(c3.xy_px) < 0.5, 'the legacy path must reproduce the run''s calibration closely');
    assert(strcmp(r3.status.si_fit, 'done'), 'legacy replay finished');

    fprintf('PASS test_replay\n');
end

function L = local_legacy(s)
%LOCAL_LEGACY The variables align_slm_to_camera_scope2k left in its workspace,
%   filled from a run of this package, in the old shapes.
    R = s.results;
    L.calibration_wavelength = s.cfg.wavelength;
    L.stdBgd = R.background.std;
    L.nBackgroundFrames = R.background.n_frames;
    L.Bgd = uint8(R.background.frame);
    L.SIVals = R.si_depth.vals; L.XYSI = R.si_depth.grid_xy; L.zsToUse = R.si_depth.planes;
    L.SIUZ = R.si_depth.sutter_um; L.framesToAcquire = R.si_depth.n_frames;
    L.slmXYZBackup2 = [R.fine.slm'; ones(1, size(R.fine.slm, 1))];
    L.basXYZBackup2 = R.fine.cam'; L.basValBackup2 = R.fine.value'; L.FWHMBackup2 = R.fine.fwhm';
    % superfine as one plane of one hologram per target group, with the old +1 bias
    sf = R.superfine;
    L.slm_coords = {{[sf.slm ones(size(sf.slm, 1), 1)]}};
    L.xyFine4 = {{sf.cam(:, 1:2)' + 1}};
    L.peakValue4 = {{sf.value'}}; L.peakDepth4 = {{sf.cam(:, 3)'}}; L.peakFWHM4 = {{sf.fwhm'}};
    T = R.burn_plan.holes;
    np = numel(R.burn_plan.planes);
    L.zsToBlast = R.burn_plan.planes;
    L.XYtarg = cell(1, np); L.SLMtarg = cell(1, np);
    si = []; z = [];
    for k = 1:np
        rr = T.plane == k & ~T.skip;
        L.XYtarg{k} = [T.cam_row(rr)'; T.cam_col(rr)'; T.opt_z(rr)'];
        L.SLMtarg{k} = [T.slm(rr, :) T.de(rr)];
        si = [si; R.holes.si(rr, :)]; %#ok<AGROW>
        z = [z; R.holes.z(rr)]; %#ok<AGROW>
    end
    L.SIXYZbackup = si'; L.z_scores = z';
    L.CoC = R.si_fit.CoC;
end

function local_rm(d)
    try, rmdir(d, 's'); catch, end
end
