function test_gui_sim()
%TEST_GUI_SIM  SLMAlignmentApp on a simulated rig, driven through its own actions.
%
%   >> cd slm_alignment/tests; test_gui_sim        (~1 min)
%
%   Builds the real window (invisible), connects every simulated device through
%   the Connect path, sets the reference, runs every stage the way the buttons
%   do, and checks the lamps, the stage tabs and the saved calibration. Then an
%   abort from inside a stage, and close() handing everything back.
    slmalign_test_paths();
    base = tempname(); mkdir(base);
    cleanup = onCleanup(@() local_rm(base));
    P = struct('calib_dir', fullfile(base, 'c'), 'run_root', fullfile(base, 'r'), ...
        'scratch', fullfile(base, 's'));
    app = SLMAlignmentApp('Simulate', true, 'Visible', false, 'Config', struct('paths', P));
    s = app.session;
    assert(~s.ready('coarse'), 'nothing can run before devices are connected');
    assert(app.connect('all'), 'every simulated device must connect');
    assert(~s.ready('si_depth'), 'si_depth needs the background first');
    app.set_reference(false);
    assert(s.hw.stage.reference_set, 'reference set through the app');

    assert(app.run_stage('compile_probes'), 'compile_probes from its button');
    assert(isfield(app.stage_tabs, 'compile_probes'), 'a stage draws into its own tab');
    assert(app.run_remaining(), 'Run remaining must finish the alignment');
    assert(all(strcmp(struct2cell(s.status), 'done')), 'every stage done');
    assert(isfile(s.results.save.files{1}), 'calibration saved');
    app.select_stage('si_fit');

    % abort from inside a stage, as the ABORT button does mid-run
    s.on_progress = @(frac, msg) local_abort(app, frac);
    assert(~app.run_stage('coarse'), 'an aborted stage reports failure');
    assert(strcmp(s.status.coarse, 'aborted'), 'coarse aborted');
    assert(strcmp(s.status.fine, 'done'), 'an abort leaves other stages alone');
    w = s.hw.world;
    assert(~w.beam_on && w.sutter_z == 0, 'abort leaves the beam off and the Sutter home');

    app.close_app();
    assert(~isvalid(app), 'closing deletes the app');
    fprintf('PASS test_gui_sim\n');
end

function local_abort(app, frac)
    if frac > 0.2, app.abort(); end
end

function local_rm(d)
    try, rmdir(d, 's'); catch, end
end
