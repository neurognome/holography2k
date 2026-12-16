function test_sim_end_to_end()
%TEST_SIM_END_TO_END  The whole alignment on a simulated rig with a known answer.
%
%   >> cd slm_alignment/tests; test_sim_end_to_end      (~3 min)
%
%   1. A full run, plots on, recovers the truth: a point clicked in ScanImage,
%      sent through the SAVED calibration by function_SItoSLM (what the holo
%      listener does), lands where ScanImage was looking.
%   2. The file is where find_latest_calib looks, with every CoC field, and
%      nothing else in that folder matches its pattern.
%   3. A run interrupted after 'fine' resumes without redoing finished stages.
%   4. An abort mid-stage leaves the beam off, the Sutter home, the SLM blank,
%      and the stage can be run again.
%   5. The old behaviours (mean_all / global hole search, one-at-a-time outlier
%      rejection) still run; re-running a stage marks what depends on it stale.
    slmalign_test_paths();
    base = tempname();
    mkdir(base);
    cleanup = onCleanup(@() local_rm(base));

    % ---- 1 + 2: a full run ----------------------------------------------------
    w = slmalign.hw.SimWorld('Seed', 11);
    P = local_paths(base, 'full');
    s = run_slm_alignment('Simulate', true, 'World', w, 'Config', struct('paths', P), ...
        'SetReference', true, 'Plots', true);
    assert(all(strcmp(struct2cell(s.status), 'done')), 'every stage must finish');
    close(findobj(groot, 'Type', 'figure'));

    d = dir(fullfile(P.calib_dir, '*_Calib_1100*.mat'));
    assert(numel(d) == 1, 'exactly one *_Calib_1100*.mat, got %d', numel(d));
    CoC = find_latest_calib(1100, P.calib_dir);
    need = {'camToOpto', 'OptZToCam', 'camToSLM', 'SLMtoCam', 'SLMtoPower', 'CamToSI', ...
            'SItoCam', 'SItoSLM', 'SLMtoSI'};
    assert(all(isfield(CoC, need)), 'the saved CoC must carry every field the listener uses');
    assert(isfile(fullfile(P.calib_dir, 'ActiveCalib.mat')), 'ActiveCalib.mat');
    assert(isfile(fullfile(s.run_dir, 'calibration_report.txt')), 'report');

    [e_xy, e_z] = local_truth_error(CoC, w, 400);
    fprintf('ground truth through function_SItoSLM: %.2f px xy (95%%: %.2f), %.2f um z\n', ...
        mean(e_xy), prctile(e_xy, 95), mean(e_z));
    assert(mean(e_xy) < 1.5 && prctile(e_xy, 95) < 3, ...
        'a ScanImage target must land within ~1 camera px of where SI looked (%.2f px)', mean(e_xy));
    assert(mean(e_z) < 2, 'and at the right depth (%.2f um)', mean(e_z));
    s.close();

    % ---- 3: resume ---------------------------------------------------------------
    w2 = slmalign.hw.SimWorld('Seed', 12);
    P2 = local_paths(base, 'resume');
    s2 = run_slm_alignment('Simulate', true, 'World', w2, 'Config', struct('paths', P2), ...
        'SetReference', true, 'Plots', false, 'Upto', 'fine');
    assert(strcmp(s2.status.fine, 'done') && strcmp(s2.status.fit_fine, 'pending'), 'stopped after fine');
    coarse_done = s2.results.coarse.finished;
    rd = s2.run_dir;
    delete(s2);
    s3 = run_slm_alignment('Simulate', true, 'World', w2, 'Resume', rd, 'SetReference', true, ...
        'Plots', false, 'Upto', 'superfine');
    assert(strcmp(s3.results.coarse.finished, coarse_done), 'resume must not redo a finished stage');
    assert(strcmp(s3.status.superfine, 'done'), 'resume carries on to the end');
    assert(~isfield(s3.cache, 'probes'), ...
        'probe holograms are not needed after coarse, so a resume must not recompile them');

    % ---- 4: abort mid-stage --------------------------------------------------------
    s3.on_progress = @(frac, ~) local_abort_at(s3, frac, 0.3);
    [ok, err] = s3.run('coarse');
    assert(~ok && strcmp(err.identifier, 'slmalign:aborted'), 'the abort must stop the stage');
    assert(strcmp(s3.status.coarse, 'aborted'), 'status aborted');
    assert(~w2.beam_on && w2.sutter_z == 0 && isempty(w2.slm_coords), ...
        'an aborted stage must leave the beam off, the Sutter home and the SLM blank');
    assert(strcmp(s3.status.fine, 'done'), 'an abort does not touch other stages');
    s3.on_progress = [];
    assert(s3.run('coarse'), 'an aborted stage runs again');
    assert(strcmp(s3.status.fine, 'stale'), 're-running coarse makes fine stale');
    s3.close();

    % ---- 5: old behaviours, and stale propagation -------------------------------
    s4 = slmalign.Session.resume(s.run_dir, slmalign.hw.connect(s.cfg, 'Simulate', true, 'World', w), ...
        'Plots', false, 'TimeScale', 0);
    strong_new = nnz(s4.results.holes.z >= s4.cfg.holes.fit_min_z);
    s4.cfg.holes.plane_mode = 'mean_all';
    s4.cfg.holes.search = 'global';
    s4.cfg.fit.outlier_mode = 'one_at_a_time';
    assert(s4.run('holes'), 'mean_all/global hole search must run');
    assert(strcmp(s4.status.si_fit, 'stale') && strcmp(s4.status.save, 'stale'), ...
        're-running holes makes si_fit and save stale');
    strong_old = nnz(s4.results.holes.z >= s4.cfg.holes.fit_min_z);
    fprintf('strong holes: per-plane %d, old all-plane average %d\n', strong_new, strong_old);
    assert(strong_old <= strong_new, 'averaging every plane cannot find MORE strong holes');
    assert(s4.run('si_fit'), 'one_at_a_time outlier rejection must run');
    s4.close();

    fprintf('PASS test_sim_end_to_end\n');
end

function P = local_paths(base, tag)
    P = struct('calib_dir', fullfile(base, tag, 'calibs'), 'run_root', fullfile(base, tag, 'runs'), ...
        'scratch', fullfile(base, tag, 'scratch'));
end

function [e_xy, e_z] = local_truth_error(CoC, w, n)
%LOCAL_TRUTH_ERROR Where a ScanImage point actually lands through the saved CoC.
    r = RandStream('mt19937ar', 'Seed', 99);
    si = [20 + (w.si_size(1) - 40) * rand(r, n, 1), 20 + (w.si_size(2) - 40) * rand(r, n, 1), ...
          90 * rand(r, n, 1)];
    slm = function_SItoSLM(si, CoC);
    hit = w.slm_to_cam(slm(:, 1:3));
    [row, col] = w.si_to_cam(si(:, 1), si(:, 2), si(:, 3));
    D = w.plane_depth(row, col, si(:, 3));
    e_xy = hypot(hit(:, 1) - row, hit(:, 2) - col);
    e_z = abs(hit(:, 3) - D);
end

function local_abort_at(s, frac, at)
    if frac >= at, s.abort(); end
end

function local_rm(d)
    try, rmdir(d, 's'); catch, end
end
