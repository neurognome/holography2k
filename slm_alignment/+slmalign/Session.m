classdef Session < handle
    %SESSION One alignment run: config, devices, results per stage, and its folder.
    %   s = slmalign.Session(cfg, hw)                % a new run folder
    %   s = slmalign.Session.resume(run_dir, hw)     % carry on where a run stopped
    %   s.set_reference()                            % after focusing (manual step)
    %   ok = s.run('coarse')                         % one stage
    %   ok = s.run_remaining()                       % every stage not done yet, in order
    %   s.close()                                    % beam off, ScanImage restored, ports closed
    %
    %   The GUI and run_slm_alignment both drive this; neither holds any state of
    %   its own. Stages are functions slmalign.stages.<name>(session) that read
    %   s.cfg and earlier s.results, and return their own result struct.
    %
    %   EVERY STAGE IS CHECKPOINTED to <run_dir>/stage_<name>.mat the moment it
    %   finishes, so a crash at hour two costs the stage it happened in, not the
    %   run: resume() reloads every finished stage. Re-running a stage marks the
    %   finished stages that depend on it 'stale'.
    %
    %   SAFETY. A stage that fails or is aborted leaves the hardware safe before
    %   the error is reported: beam off, ScanImage stopped, Sutter at its
    %   reference, SLM blank. close() also closes the DAQ and ScanImage sessions,
    %   which is what puts ScanImage's settings back.
    %
    %   Hooks the GUI sets (all optional, all called with try/catch):
    %     on_log(line)  on_progress(frac, msg)  on_stage(name, status)
    %     on_frame(img, label)  figure_host(stage_name, n_axes) -> axes array

    properties
        cfg
        hw = struct()
        results = struct()
        status = struct()
        setup = struct('reference_set', false, 'test_spot', [], 'notes', {{}})
        run_dir = ''
        id = ''
        cache = struct()          % compiled holograms: rebuilt on demand, never saved
        abort_requested = false
        last_error = []
        plots = true
        time_scale = 1            % multiplies every settle pause (0 in fast simulation)
        on_log = []
        on_progress = []
        on_stage = []
        on_frame = []
        figure_host = []
    end

    properties (SetAccess = private)
        stages
        opened = struct('power', false, 'si', false)
        log_fid = -1
    end

    properties (Constant)
        STATES = {'pending', 'running', 'done', 'stale', 'failed', 'aborted'}
    end

    methods
        function obj = Session(cfg, hw, varargin)
            p = inputParser;
            p.addParameter('RunDir', '');
            p.addParameter('Id', '');
            p.addParameter('Plots', true);
            p.addParameter('TimeScale', 1);
            p.addParameter('Resume', false);
            p.parse(varargin{:});
            obj.cfg = cfg;
            obj.hw = hw;
            obj.plots = logical(p.Results.Plots);
            obj.time_scale = p.Results.TimeScale;
            obj.stages = slmalign.stage_list();
            for k = 1:numel(obj.stages)
                obj.status.(obj.stages(k).name) = 'pending';
            end
            obj.cfg = slmalign.resolve_paths(obj.cfg, obj.simulated());
            obj.id = p.Results.Id;
            if isempty(obj.id)
                obj.id = char(datetime('now', 'Format', 'yyMMdd_HHmmss'));
            end
            obj.run_dir = p.Results.RunDir;
            if isempty(obj.run_dir)
                obj.run_dir = fullfile(obj.cfg.paths.run_root, ...
                    sprintf('%s_%dnm', obj.id, obj.cfg.wavelength));
            end
            if ~isfolder(obj.run_dir)
                [ok, msg] = mkdir(obj.run_dir);
                assert(ok, 'slmalign:runDir', 'Could not create the run folder %s: %s', obj.run_dir, msg);
            end
            obj.log_fid = fopen(fullfile(obj.run_dir, 'run.log'), 'a');
            if ~p.Results.Resume
                obj.log('New alignment run %s at %d nm -> %s', obj.id, obj.cfg.wavelength, obj.run_dir);
                if ~isempty(obj.cfg.unconfirmed)
                    obj.log(['NOTE: these %d nm defaults were never run and come from comments ' ...
                             'in the old script -- check them: %s'], obj.cfg.wavelength, ...
                        strjoin(obj.cfg.unconfirmed, ', '));
                end
                obj.save_session();
            end
        end

        function delete(obj)
            if obj.log_fid > 0
                try, fclose(obj.log_fid); catch, end
            end
        end

        % ---- running stages ----------------------------------------------------
        function [ok, err] = run(obj, name)
            %RUN One stage. Never throws: returns ok and the error, and logs it.
            %   An explicit run starts with a clean abort flag; run_remaining clears
            %   it once for the whole sequence instead, so an ABORT that lands
            %   between two stages stops the sequence rather than being forgotten.
            obj.abort_requested = false;
            [ok, err] = obj.run_stage(name);
        end

        function [ok, err] = run_stage(obj, name)
            %RUN_STAGE run() without clearing the abort flag (see run_remaining).
            st = obj.stage(name);
            err = [];
            try
                obj.check_ready(st);
            catch err
                obj.log('Cannot run %s: %s', st.title, err.message);
                obj.last_error = err;
                ok = false;
                return
            end
            if obj.abort_requested
                % Requested before the stage could start (e.g. while the previous
                % stage was compiling and the click could not land until it ended).
                err = MException('slmalign:aborted', 'Aborted by the operator.');
                obj.last_error = err;
                obj.log('Abort requested: not starting %s.', st.title);
                ok = false;
                return
            end
            obj.set_status(name, 'running');
            obj.log('--- %s ---', st.title);
            t0 = tic;
            try
                if any(strcmp(st.uses, 'power')), obj.ensure_power(); end
                if any(strcmp(st.uses, 'si')), obj.ensure_si(); end
                fn = str2func(['slmalign.stages.' name]);
                res = fn(obj);
                res.seconds = toc(t0);
                res.finished = char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss'));
                obj.results.(name) = res;
                obj.set_status(name, 'done');
                obj.mark_stale_after(name);
                obj.save_stage(name);
                if isfield(res, 'summary'), obj.log('%s', res.summary); end
                obj.log('%s done in %s.', st.title, local_dur(res.seconds));
                ok = true;
            catch err
                ok = false;
                obj.last_error = err;
                if strcmp(st.kind, 'acquire'), obj.make_safe(); end
                if strcmp(err.identifier, 'slmalign:aborted')
                    obj.set_status(name, 'aborted');
                    obj.log('%s ABORTED after %s; hardware made safe.', st.title, local_dur(toc(t0)));
                else
                    obj.set_status(name, 'failed');
                    obj.log('%s FAILED: %s', st.title, err.message);
                    if ~isempty(err.stack)
                        obj.log('  at %s line %d', err.stack(1).name, err.stack(1).line);
                    end
                end
            end
            obj.save_session();
        end

        function [ok, err] = run_remaining(obj, upto)
            %RUN_REMAINING Every stage that is not done, in order; stops at a failure.
            %   The abort flag is cleared once, here, and checked before every
            %   stage: an ABORT that lands between two stages -- which is when a
            %   click queued during a long compile is delivered -- stops the
            %   sequence instead of being cleared by the next stage's start.
            if nargin < 2, upto = obj.stages(end).name; end
            obj.abort_requested = false;
            ok = true; err = [];
            for k = 1:numel(obj.stages)
                n = obj.stages(k).name;
                if ~strcmp(obj.status.(n), 'done')
                    [ok, err] = obj.run_stage(n);
                    if ~ok, return; end
                end
                if strcmp(n, upto), return; end
            end
        end

        function abort(obj)
            %ABORT Ask the running stage to stop at its next check (between grabs).
            obj.abort_requested = true;
            obj.log('Abort requested.');
        end

        function tf = ready(obj, name)
            %READY Could this stage run now? (For the GUI's buttons.)
            try
                obj.check_ready(obj.stage(name));
                tf = true;
            catch
                tf = false;
            end
        end

        % ---- manual steps (the GUI's Setup panel) -------------------------------
        function set_reference(obj)
            %SET_REFERENCE The Sutter's current position is depth 0 from here on.
            %   Do it focused on the slide, at the ScanImage imaging plane: every
            %   depth in the calibration is measured from here.
            obj.require('stage');
            obj.hw.stage.set_reference();
            obj.setup.reference_set = true;
            obj.log('Sutter reference set (all depths are relative to this position).');
            obj.save_session();
        end

        function test_sutter(obj, dz)
            %TEST_SUTTER Move by dz um and back, to check the Sutter moves at all.
            obj.require('stage');
            obj.hw.stage.move(dz);
            obj.log('Sutter at reference %+g um -- check it moved.', dz);
        end

        function home(obj)
            obj.require('stage');
            obj.hw.stage.to_reference();
        end

        function peak = test_spot(obj, slm_xyz, mW)
            %TEST_SPOT Display one hologram and open the beam (old "find the spot").
            %   Leaves the beam ON (up to cfg.power.live_max_on_s; the DAQ closes
            %   it after that) so the live view shows the spot. beam_off() ends it.
            obj.require('slm'); obj.require('power'); obj.require('camera');
            obj.require_slm_wavelength();
            obj.ensure_power();
            holo = obj.hw.slm.compile([slm_xyz(:)' 1], false);
            obj.hw.slm.feed(holo);
            r = obj.hw.power.beam_on(mW, obj.cfg.power.live_max_on_s);
            f = obj.grab_mean(5);
            peak = max(f(:));
            obj.setup.test_spot = struct('slm', slm_xyz(:)', 'mW', mW, 'peak', peak);
            obj.log('Test spot at SLM [%s], %s: peak %.0f of %d.', num2str(slm_xyz(:)', '%.3g '), ...
                local_mw(r, mW), peak, obj.hw.camera.max_value);
        end

        function stop_scanimage(obj)
            %STOP_SCANIMAGE Make sure ScanImage is not imaging (old script's [0 0]).
            %   Opening the alignment session on the SI computer stops any
            %   acquisition (and snapshots the settings it will restore). Without
            %   the service, say what the operator has to check by hand.
            if isfield(obj.hw, 'si') && ~isempty(obj.hw.si)
                obj.ensure_si();
                obj.hw.si.stop_focus();
            else
                obj.log(['ScanImage service not connected: make sure ScanImage is NOT ' ...
                         'imaging, or its fluorescence ends up in the background.']);
            end
        end

        function plan = burned_plan(obj)
            %BURNED_PLAN The burn plan the burn actually executed.
            %   Holes are matched to plan rows by index, so the analysis must use
            %   the plan the stacks came from -- not a burn_plan re-run since. A run
            %   with no burn result (an old workspace being replayed) has only one.
            if isfield(obj.results, 'burn') && isfield(obj.results.burn, 'plan')
                plan = obj.results.burn.plan;
            else
                plan = obj.results.burn_plan;
            end
        end

        function beam_off(obj)
            if isfield(obj.hw, 'power') && ~isempty(obj.hw.power)
                try, obj.hw.power.beam_off(); catch err
                    obj.log('beam_off failed: %s', err.message);
                end
            end
        end

        function f = live_frame(obj)
            %LIVE_FRAME One camera frame for the live view.
            obj.require('camera');
            f = obj.hw.camera.grab(1);
        end

        % ---- helpers for the stages --------------------------------------------
        function f = grab_mean(obj, n)
            %GRAB_MEAN The mean of n camera frames, as double.
            f = mean(double(obj.hw.camera.grab(n)), 3);
        end

        function f = grab_signal(obj, n)
            %GRAB_SIGNAL grab_mean minus the background, floored at zero.
            f = max(obj.grab_mean(n) - obj.results.background.frame, 0);
        end

        function r = beam_on(obj, mW)
            r = obj.hw.power.beam_on(mW, obj.cfg.power.max_on_s);
            if isfield(r, 'clamped') && r.clamped && ~isfield(obj.cache, 'warned_clamp')
                obj.cache.warned_clamp = true;
                obj.log(['WARNING: %.4g mW was CLAMPED to %.4g mW by the DAQ (the power ' ...
                         'LUT''s maximum). Spots will be dimmer than planned.'], ...
                    r.requested_mW, r.delivered_mW);
            end
        end

        function wait(obj, seconds)
            %WAIT A settle pause that stays abortable and scales in simulation.
            t = seconds * obj.time_scale;
            t0 = tic;
            while toc(t0) < t
                pause(min(0.1, t - toc(t0)));
                obj.check_abort();
            end
            obj.check_abort();
        end

        function check_abort(obj)
            drawnow limitrate
            if obj.abort_requested
                error('slmalign:aborted', 'Aborted by the operator.');
            end
        end

        function progress(obj, frac, fmt, varargin)
            msg = sprintf(fmt, varargin{:});
            if ~isempty(obj.on_progress)
                try, obj.on_progress(frac, msg); catch, end
            end
        end

        function frame(obj, img, label)
            if ~isempty(obj.on_frame)
                try, obj.on_frame(img, label); catch, end
            end
        end

        function ax = axes_for(obj, name, n)
            %AXES_FOR n axes to draw a stage's figure into: the GUI's tab, or a figure.
            if ~isempty(obj.figure_host)
                ax = obj.figure_host(name, n);
                return
            end
            st = obj.stage(name);
            f = findobj(groot, 'Type', 'figure', 'Tag', ['slmalign_' name]);
            if isempty(f)
                f = figure('Name', ['Alignment: ' st.title], 'NumberTitle', 'off', ...
                    'Tag', ['slmalign_' name]);
            end
            clf(f);
            t = tiledlayout(f, 1, n, 'TileSpacing', 'compact');
            ax = gobjects(1, n);
            for k = 1:n, ax(k) = nexttile(t); end
        end

        function log(obj, fmt, varargin)
            line = sprintf(fmt, varargin{:});
            stamp = char(datetime('now', 'Format', 'HH:mm:ss'));
            fprintf('[align %s] %s\n', stamp, line);
            if obj.log_fid > 0
                fprintf(obj.log_fid, '%s %s\n', stamp, line);
            end
            if ~isempty(obj.on_log)
                try, obj.on_log(sprintf('%s  %s', stamp, line)); catch, end
            end
        end

        function H = holograms(obj, kind)
            %HOLOGRAMS Compiled holograms from the cache, recompiled after a resume.
            %   Compiled holograms are never checkpointed (hundreds of MB), only the
            %   coordinates they came from, so a resumed run rebuilds them here.
            if isfield(obj.cache, kind) && ~isempty(obj.cache.(kind))
                H = obj.cache.(kind);
                return
            end
            switch kind
                case 'probes'
                    slm = obj.results.compile_probes.slm;
                    coords = arrayfun(@(i) slm(:, i)', 1:size(slm, 2), 'UniformOutput', false);
                    obj.log('Recompiling %d probe holograms (not kept across a resume)...', numel(coords));
                    obj.ensure_pool();
                    H = obj.hw.slm.compile_many(coords, false, ~obj.simulated());
                case 'burn'
                    T = obj.results.burn_plan.holes;
                    k = find(~T.skip);
                    coords = arrayfun(@(i) [T.slm(i, :) 1], k, 'UniformOutput', false);
                    obj.log('Recompiling %d burn holograms...', numel(coords));
                    obj.ensure_pool();
                    Hk = obj.hw.slm.compile_many(coords, false, ~obj.simulated());
                    H = cell(1, height(T));
                    H(k) = Hk;
                otherwise
                    error('slmalign:holograms', 'No hologram set ''%s''.', kind);
            end
            obj.cache.(kind) = H;
        end

        function ensure_pool(obj)
            %ENSURE_POOL One parallel pool for the whole run (the old script deleted
            %   and recreated it, then recreated it again at a different size).
            if obj.simulated(), return; end
            p = gcp('nocreate');
            if isempty(p)
                obj.log('Starting a parallel pool of %d workers (this takes a minute)...', ...
                    obj.cfg.compile.workers);
                parpool(obj.cfg.compile.workers, 'IdleTimeout', 360);
            end
        end

        function tf = use_gpu_multi(obj)
            tf = obj.cfg.compile.use_gpu_multi;
            if isempty(tf)
                tf = true;
                try, tf = logical(rig_remote_get('holo.use_gpu', true)); catch, end
            end
            if tf && ~obj.simulated()
                try
                    tf = gpuDeviceCount > 0;
                catch
                    tf = false;
                end
            end
            tf = logical(tf) && ~obj.simulated();
        end

        function tf = simulated(obj)
            tf = isfield(obj.hw, 'simulated') && obj.hw.simulated;
        end

        function make_safe(obj)
            %MAKE_SAFE Beam off, ScanImage stopped, Sutter home, SLM blank. Never throws.
            obj.beam_off();
            if isfield(obj.hw, 'si') && ~isempty(obj.hw.si) && obj.opened.si
                try, obj.hw.si.stop_focus(); catch, end
            end
            if isfield(obj.hw, 'stage') && ~isempty(obj.hw.stage)
                try, obj.hw.stage.to_reference(); catch, end
            end
            if isfield(obj.hw, 'slm') && ~isempty(obj.hw.slm)
                try, obj.hw.slm.blank(); catch, end
            end
        end

        function close(obj)
            %CLOSE End the run: safe, then hand back the DAQ and ScanImage, then ports.
            obj.release();
            for d = {'camera', 'stage', 'slm'}
                if isfield(obj.hw, d{1}) && ~isempty(obj.hw.(d{1}))
                    try, obj.hw.(d{1}).close(); catch, end
                    obj.hw.(d{1}) = [];
                end
            end
            obj.log('Run %s closed.', obj.id);
            obj.save_session();
        end

        function release(obj)
            %RELEASE Safe, and hand back the DAQ and ScanImage -- devices stay open.
            %   For handing the devices to another run (the window's wavelength
            %   switch and Resume): ScanImage is restored now, not whenever the
            %   new run happens to touch it.
            obj.make_safe();
            if obj.opened.power
                try
                    obj.hw.power.close();
                catch err
                    obj.log(['Could not close the DAQ power session (%s). Check the beam is ' ...
                             'off on ScopeController.'], err.message);
                end
                obj.opened.power = false;
            end
            if obj.opened.si
                try
                    r = obj.hw.si.close();
                    if isstruct(r) && isfield(r, 'n_restored')
                        obj.log('ScanImage handed back: %d setting(s) restored.', r.n_restored);
                    end
                catch err
                    obj.log(['Could not close the ScanImage session (%s). On the SI computer ' ...
                             'run r.services{1}.restore().'], err.message);
                end
                obj.opened.si = false;
            end
        end

        function st = stage(obj, name)
            k = find(strcmp({obj.stages.name}, name), 1);
            assert(~isempty(k), 'slmalign:stage', 'No stage ''%s''.', name);
            st = obj.stages(k);
        end

        function save_session(obj)
            S = struct('cfg', obj.cfg, 'status', obj.status, 'setup', obj.setup, ...
                'id', obj.id, 'wavelength', obj.cfg.wavelength, 'simulated', obj.simulated(), ...
                'saved', char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss')));
            try
                save(fullfile(obj.run_dir, 'session.mat'), '-struct', 'S');
            catch err
                fprintf('[align] could not save session.mat: %s\n', err.message);
            end
        end
    end

    methods (Static)
        function [S, results] = load_run(run_dir)
            %LOAD_RUN A run folder's session.mat and finished results, read-only.
            %   Unlike resume, writes nothing: no log line, no new session.mat.
            f = fullfile(run_dir, 'session.mat');
            assert(isfile(f), 'slmalign:noRun', 'No alignment run in %s (no session.mat).', run_dir);
            S = load(f);
            results = struct();
            for n = reshape(fieldnames(S.status), 1, [])
                sf = fullfile(run_dir, ['stage_' n{1} '.mat']);
                if any(strcmp(S.status.(n{1}), {'done', 'stale'})) && isfile(sf)
                    L = load(sf, 'res');
                    results.(n{1}) = L.res;
                end
            end
        end

        function obj = resume(run_dir, hw, varargin)
            %RESUME Reopen a run folder: config, finished stages and their results.
            f = fullfile(run_dir, 'session.mat');
            assert(isfile(f), 'slmalign:noRun', 'No alignment run in %s (no session.mat).', run_dir);
            S = load(f);
            obj = slmalign.Session(S.cfg, hw, 'RunDir', run_dir, 'Id', S.id, 'Resume', true, varargin{:});
            obj.setup = S.setup;
            obj.setup.reference_set = false;   % a new Sutter connection has no reference
            for k = 1:numel(obj.stages)
                n = obj.stages(k).name;
                st = 'pending';
                if isfield(S.status, n), st = S.status.(n); end
                sf = fullfile(run_dir, ['stage_' n '.mat']);
                if any(strcmp(st, {'done', 'stale'})) && isfile(sf)
                    L = load(sf, 'res');
                    obj.results.(n) = L.res;
                elseif any(strcmp(st, {'running', 'done', 'stale'}))
                    st = 'pending';
                end
                if strcmp(st, 'running'), st = 'aborted'; end
                obj.status.(n) = st;
            end
            done = {obj.stages(strcmp(struct2cell(obj.status)', 'done')).name};
            obj.log('Resumed run %s: %d stage(s) done (%s). Set the Sutter reference again before acquiring.', ...
                obj.id, numel(done), strjoin(done, ', '));
        end
    end

    methods (Access = private)
        function check_ready(obj, st)
            for k = 1:numel(st.needs)
                n = st.needs{k};
                assert(any(strcmp(obj.status.(n), {'done', 'stale'})), 'slmalign:needs', ...
                    '''%s'' needs ''%s'' first.', st.title, obj.stage(n).title);
            end
            for k = 1:numel(st.uses)
                obj.require(st.uses{k});
            end
            if any(strcmp(st.uses, 'stage'))
                assert(obj.hw.stage.reference_set, 'slmalign:noReference', ...
                    ['Set the Sutter reference first (focus on the slide at the imaging ' ...
                     'plane, then "Set reference").']);
            end
            if any(strcmp(st.uses, 'slm'))
                obj.require_slm_wavelength();
            end
        end

        function require_slm_wavelength(obj)
            %   The SLM device belongs to a wavelength (its board and LUT); a run at
            %   another wavelength would put holograms on the wrong arm while the
            %   DAQ fires this run's laser.
            w = obj.hw.slm.wavelength;
            assert(isequal(w, obj.cfg.wavelength), 'slmalign:slmWavelength', ...
                ['The connected SLM is the %g nm one, but this run is at %g nm. ' ...
                 'Reconnect the SLM for this run.'], w, obj.cfg.wavelength);
        end

        function require(obj, dev)
            assert(isfield(obj.hw, dev) && ~isempty(obj.hw.(dev)), 'slmalign:notConnected', ...
                'The %s is not connected.', local_devname(dev));
        end

        function ensure_power(obj)
            if obj.opened.power, return; end
            r = obj.hw.power.open(obj.cfg.wavelength, obj.id);
            obj.opened.power = true;
            obj.log('DAQ power session open: %d nm, calibrated %.4g-%.4g mW.', ...
                obj.cfg.wavelength, r.min_mW, r.max_mW);
            assert(obj.cfg.power.probe_mW >= r.min_mW, 'slmalign:probeBelowRange', ...
                ['The probe power (%.4g mW) is below the %d nm power LUT''s minimum (%.4g mW). ' ...
                 'Raise cfg.power.probe_mW and lower the camera exposure, or recalibrate the ' ...
                 'LUT down to this range.'], obj.cfg.power.probe_mW, obj.cfg.wavelength, r.min_mW);
            obj.setup.power_range_mW = [r.min_mW r.max_mW];
        end

        function ensure_si(obj)
            if obj.opened.si, return; end
            run_name = sprintf('%s_%dnm', obj.id, obj.cfg.wavelength);
            here = fullfile(obj.cfg.paths.scratch, run_name);
            there = [obj.cfg.paths.scratch_si, '\', run_name];
            if obj.simulated(), there = here; end
            r = obj.hw.si.open(obj.id, run_name, there, here);
            obj.opened.si = true;
            obj.setup.si = r;
            obj.log('ScanImage session open: zoom %g, %d x %d px, %d setting(s) snapshotted for restore.', ...
                r.zoom, r.lines_per_frame, r.pixels_per_line, r.n_snapshot);
        end

        function set_status(obj, name, st)
            obj.status.(name) = st;
            if ~isempty(obj.on_stage)
                try, obj.on_stage(name, st); catch, end
            end
        end

        function mark_stale_after(obj, name)
            %MARK_STALE_AFTER A re-run makes everything downstream of it out of date.
            changed = {name};
            for k = 1:numel(obj.stages)
                st = obj.stages(k);
                if any(ismember(st.needs, changed)) && strcmp(obj.status.(st.name), 'done')
                    obj.set_status(st.name, 'stale');
                    changed{end+1} = st.name; %#ok<AGROW>
                end
            end
        end

        function save_stage(obj, name)
            res = obj.results.(name); %#ok<NASGU>
            try
                save(fullfile(obj.run_dir, ['stage_' name '.mat']), 'res', '-v7.3');
            catch err
                obj.log('WARNING: could not checkpoint %s: %s', name, err.message);
            end
        end
    end
end

function s = local_dur(t)
    if t < 90
        s = sprintf('%.1f s', t);
    else
        s = sprintf('%.1f min', t / 60);
    end
end

function s = local_mw(r, mW)
    if isstruct(r) && isfield(r, 'delivered_mW') && r.delivered_mW ~= mW
        s = sprintf('%.4g mW (asked %.4g, clamped)', r.delivered_mW, mW);
    else
        s = sprintf('%.4g mW', mW);
    end
end

function s = local_devname(d)
    switch d
        case 'camera', s = 'camera';
        case 'stage',  s = 'Sutter';
        case 'slm',    s = 'SLM';
        case 'power',  s = 'DAQ power service';
        case 'si',     s = 'ScanImage service';
        otherwise,     s = d;
    end
end
