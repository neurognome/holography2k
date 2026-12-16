classdef SLMAlignmentApp < handle
    %SLMALIGNMENTAPP Run the SLM <-> camera <-> ScanImage alignment from a window.
    %   SLMAlignmentApp                         % on the holography computer
    %   SLMAlignmentApp('Wavelength', 900)
    %   SLMAlignmentApp('Simulate', true)       % a simulated rig, anywhere
    %   SLMAlignmentApp('Resume', '<run folder>')
    %
    %   Before opening it: ScopeController running on the DAQ, start_si_listener on
    %   the ScanImage computer. Nothing else -- the window replaces running
    %   align_slm_to_camera_scope2k by sections, alignCodeDAQ2K and autoCalibSI.
    %
    %   The window is a thin layer over slmalign.Session; it holds no alignment
    %   state of its own, so anything it does can be scripted with
    %   run_slm_alignment, and a run started here can be resumed there (or the
    %   other way round).
    %
    %   LAYOUT
    %     top     connections: one lamp per device, wavelength, run folder
    %     left    SETUP -- the manual steps, as buttons: live view, test spot,
    %             set the Sutter reference -- then the STAGES, each with a lamp
    %             and a Run button, Run remaining and ABORT
    %     centre  the live camera, and one tab of figures per stage
    %     right   the selected stage: what it does, its key parameters
    %             (editable), and its result
    %     bottom  the log (also written to run.log in the run folder)
    %
    %   A STAGE BLOCKS THE WINDOW while it runs (MATLAB is single-threaded), but
    %   it yields between grabs, so ABORT works and the live view, progress and
    %   log keep updating. Abort leaves the beam off, the Sutter at its reference
    %   and the SLM blank; the stage can then be run again. Closing the window
    %   hands the DAQ and ScanImage back (ScanImage's settings are restored) and
    %   closes the ports; the run folder keeps everything for 'Resume'.
    %
    %   See also run_slm_alignment, slmalign.Session, slmalign.defaults.

    properties
        session                  % slmalign.Session ([] before the first connect)
        simulate = false
        cfg                      % config used for the next new run
    end

    properties (SetAccess = private)
        UIFigure
        busy = false
        selected = ''
        live = []                % live-view timer
        live_img = []
        stage_tabs = struct()
        last_frame_t = []
    end

    properties (Access = private)
        WlDrop
        RunLabel
        ResumeButton
        UseProbeButton
        DevLamps = struct()
        DevButtons = struct()
        LiveButton
        SpotX
        SpotY
        SpotZ
        SpotMW
        SpotOn
        SpotOff
        PeakLabel
        RefButton
        RefLabel
        UpButton
        HomeButton
        Checks
        StageLamps = struct()
        StageButtons = struct()
        StageLabels = struct()
        RunAllButton
        AbortButton
        ProgressLabel
        Tabs
        LiveTab
        LiveAxes
        InfoTitle
        InfoText
        ParamTable
        ResultText
        LogBox
    end

    properties (Constant)
        DEVICES = {'camera', 'slm', 'stage', 'power', 'si'}
        DEV_NAMES = {'Camera', 'SLM', 'Sutter', 'DAQ power', 'ScanImage'}
        GREY = [0.6 0.6 0.6]
        GREEN = [0.20 0.65 0.30]
        AMBER = [0.95 0.65 0.10]
        RED = [0.85 0.16 0.16]
        BLUE = [0.15 0.45 0.80]
        HOT = [0.80 0.25 0.10]
        % Key parameters shown for each stage (dotted cfg paths).
        PARAMS = struct( ...
            'compile_probes', {{'probes.n', 'slm.x_range', 'slm.y_range', 'slm.z_range'}}, ...
            'background', {{'background.n_frames'}}, ...
            'si_depth', {{'si_depth.planes', 'si_depth.sutter_um', 'si_depth.n_frames', ...
                'si_depth.grid_n', 'si_depth.settle_s'}}, ...
            'si_depth_fit', {{'si_depth.peak_method', 'si_depth.thresh_k', ...
                'si_depth.depth_limits_um', 'si_depth.saturation'}}, ...
            'coarse', {{'power.probe_mW', 'coarse.z_um', 'coarse.n_frames', 'coarse.settle_s'}}, ...
            'fine', {{'fine.half_range_um', 'fine.n_steps', 'fine.power_factor', 'fine.n_frames', ...
                'fine.min_sep_px', 'fine.skip_two_target'}}, ...
            'fit_fine', {{'fit.fine.err_scalar', 'fit.fine.min_value', 'fit.holdout_frac', ...
                'fit.outlier_mode'}}, ...
            'superfine', {{'superfine.power_factor', 'superfine.planes', ...
                'superfine.holos_per_plane', 'superfine.targets_per_holo', ...
                'superfine.min_sep_px', 'superfine.n_frames'}}, ...
            'fit_superfine', {{'fit.superfine.err_scalar', 'fit.superfine.min_value', ...
                'camera.px_per_um'}}, ...
            'burn_plan', {{'burn.grid_n', 'burn.omit_frac', 'burn.power_factor', ...
                'burn.base_time_s', 'burn.long_factor', 'burn.de_floor', 'burn.max_mW'}}, ...
            'burn', {{'burn.si_volumes', 'burn.si_beam_power', 'burn.post_burn_wait_s', ...
                'burn.reference_per_plane'}}, ...
            'holes', {{'holes.plane_mode', 'holes.search', 'holes.min_z', 'holes.fit_min_z', ...
                'holes.search_radius_si_px', 'holes.excl_radius_si_px'}}, ...
            'si_fit', {{'holes.err_scalar', 'holes.edge_si_px'}}, ...
            'save', {{}})
    end

    methods
        function app = SLMAlignmentApp(varargin)
            p = inputParser;
            p.addParameter('Simulate', false);
            p.addParameter('Wavelength', 1100);
            p.addParameter('Resume', '');
            p.addParameter('Visible', true);
            p.addParameter('Config', struct());
            p.addParameter('World', []);
            p.parse(varargin{:});
            o = p.Results;
            app.simulate = logical(o.Simulate);
            slmalign_paths(app.simulate);
            app.cfg = app.make_cfg(o.Wavelength, o.Config);
            app.buildUI(logical(o.Visible));
            if app.simulate
                hw = slmalign.hw.connect(app.cfg, 'Simulate', true, 'Only', {}, 'World', o.World);
            else
                hw = struct('simulated', false);
            end
            if isempty(o.Resume)
                app.attach(slmalign.Session(app.cfg, hw, 'TimeScale', double(~app.simulate)));
            else
                app.attach(slmalign.Session.resume(o.Resume, hw, 'TimeScale', double(~app.simulate)));
            end
            app.select_stage('compile_probes');
            app.refresh();
            app.log_line(sprintf(['%sStart with Connect all. Then SETUP, top to bottom: find ' ...
                'the objective in the live view, check the test spot, focus on the slide and ' ...
                'set the Sutter reference. Then run the stages in order.'], ...
                local_iif(app.simulate, '[SIMULATED RIG] ', '')));
        end

        function delete(app)
            app.stop_live();
            if ~isempty(app.UIFigure) && isvalid(app.UIFigure)
                delete(app.UIFigure);
            end
        end

        % ---- actions (public so they can be scripted and tested) ---------------
        function ok = connect(app, which)
            %CONNECT Open one device ('camera', 'slm', 'stage', 'power', 'si') or 'all'.
            if nargin < 2 || strcmp(which, 'all'), which = app.DEVICES; end
            which = cellstr(which);
            ok = true;
            for k = 1:numel(which)
                d = which{k};
                app.set_lamp(app.DevLamps.(d), app.AMBER);
                drawnow;
                try
                    hw = slmalign.hw.connect(app.session.cfg, 'Simulate', app.simulate, ...
                        'Only', {d}, 'Into', app.session.hw);
                    if any(strcmp(d, {'power', 'si'}))
                        [alive, info, why] = hw.(d).ping();
                        if ~alive
                            hw.(d) = [];
                            error('slmalign:noService', '%s', why);
                        end
                        if strcmp(d, 'power') && isfield(info, 'wavelengths')
                            app.offer_wavelengths(info.wavelengths);
                        end
                    end
                    app.session.hw = hw;
                    app.set_lamp(app.DevLamps.(d), app.GREEN);
                    app.session.log('%s connected.', app.devname(d));
                catch err
                    ok = false;
                    app.set_lamp(app.DevLamps.(d), app.RED);
                    app.session.log('%s did NOT connect: %s', app.devname(d), err.message);
                end
            end
            app.refresh();
        end

        function ok = run_stage(app, name)
            %RUN_STAGE Run one stage (what its Run button does).
            ok = app.guarded(@() app.session.run(name));
        end

        function ok = run_remaining(app)
            ok = app.guarded(@() app.session.run_remaining());
        end

        function abort(app)
            if ~isempty(app.session), app.session.abort(); end
            app.ProgressLabel.Text = 'Aborting at the next safe point...';
        end

        function set_reference(app, confirm)
            if nargin < 2, confirm = true; end
            if confirm
                c = uiconfirm(app.UIFigure, ['Make the Sutter''s current position depth 0 ' ...
                    'for this run? Focus on the slide at the ScanImage imaging plane first.'], ...
                    'Set reference', 'Options', {'Set reference', 'Cancel'});
                if ~strcmp(c, 'Set reference'), return; end
            end
            app.try_do(@() app.session.set_reference());
            app.refresh();
        end

        function select_stage(app, name)
            app.selected = name;
            st = app.session.stage(name);
            app.InfoTitle.Text = sprintf('%s  (%s)', st.title, st.kind);
            app.InfoText.Text = st.about;
            paths = app.PARAMS.(name);
            data = cell(numel(paths), 2);
            for k = 1:numel(paths)
                data{k, 1} = paths{k};
                data{k, 2} = local_show(local_getpath(app.session.cfg, paths{k}));
            end
            app.ParamTable.Data = data;
            if isfield(app.session.results, name) && isfield(app.session.results.(name), 'summary')
                app.ResultText.Value = {app.session.results.(name).summary};
            else
                app.ResultText.Value = {sprintf('Not run yet (%s).', app.session.status.(name))};
            end
            names = fieldnames(app.StageLabels);
            for k = 1:numel(names)
                app.StageLabels.(names{k}).FontWeight = local_iif(strcmp(names{k}, name), 'bold', 'normal');
            end
            if isfield(app.stage_tabs, name)
                app.Tabs.SelectedTab = app.stage_tabs.(name).tab;
            end
        end

        function close_app(app)
            if app.busy
                app.log_line('A stage is running: ABORT it first, then close.');
                return
            end
            app.stop_live();
            if ~isempty(app.session)
                app.session.close();
            end
            delete(app);
        end
    end

    methods (Access = private)
        % ---- session wiring ------------------------------------------------------
        function attach(app, s)
            app.session = s;
            s.on_log = @(line) app.log_line(line);
            s.on_stage = @(name, st) app.on_stage(name, st);
            s.on_progress = @(frac, msg) app.on_progress(frac, msg);
            s.on_frame = @(img, label) app.show_frame(img, label);
            s.figure_host = @(name, n) app.stage_axes(name, n);
            app.RunLabel.Text = sprintf('Run %s  (%d nm)  %s', s.id, s.cfg.wavelength, s.run_dir);
            app.UIFigure.Name = sprintf('SLM Alignment - %d nm%s', s.cfg.wavelength, ...
                local_iif(app.simulate, ' [SIMULATED]', ''));
            app.WlDrop.Value = num2str(s.cfg.wavelength);
            names = fieldnames(app.StageLamps);
            for k = 1:numel(names)
                app.on_stage(names{k}, s.status.(names{k}));
            end
            hw = s.hw;
            for k = 1:numel(app.DEVICES)
                d = app.DEVICES{k};
                if isfield(hw, d) && ~isempty(hw.(d))
                    app.set_lamp(app.DevLamps.(d), app.GREEN);
                else
                    app.set_lamp(app.DevLamps.(d), app.GREY);
                end
            end
        end

        function c = make_cfg(app, wl, over)
            c = slmalign.defaults(wl);
            if app.simulate, c = slmalign.sim_config(c); end
            c = slmalign.merge_cfg(c, over);
        end

        function ok = guarded(app, fn)
            %GUARDED Run a stage-like action with the window in its busy state.
            if app.busy
                ok = false;
                return
            end
            was_live = ~isempty(app.live);
            app.stop_live();          % the live view must not grab between a stage's frames
            app.busy = true;
            app.refresh();
            ok = false;
            try
                ok = fn();
            catch err
                app.session.log('ERROR: %s', err.message);
            end
            app.busy = false;
            app.ProgressLabel.Text = local_iif(ok, 'Done.', 'Stopped -- see the log.');
            if was_live, app.start_live(); end
            app.refresh();
            if ~isempty(app.selected), app.select_stage(app.selected); end
        end

        function try_do(app, fn)
            try
                fn();
            catch err
                app.session.log('ERROR: %s', err.message);
            end
        end

        function on_stage(app, name, st)
            if ~isfield(app.StageLamps, name), return; end
            switch st
                case 'done',    col = app.GREEN;
                case 'running', col = app.BLUE;
                case 'stale',   col = app.AMBER;
                case {'failed', 'aborted'}, col = app.RED;
                otherwise,      col = app.GREY;
            end
            app.set_lamp(app.StageLamps.(name), col);
            app.StageLamps.(name).Tooltip = st;
            drawnow limitrate
        end

        function on_progress(app, frac, msg)
            app.ProgressLabel.Text = sprintf('%3.0f%%  %s', 100 * frac, msg);
        end

        function show_frame(app, img, label)
            %SHOW_FRAME Live view of what a stage is grabbing, at most ~5 per second.
            if ~isempty(app.last_frame_t) && toc(app.last_frame_t) < 0.2, return; end
            app.last_frame_t = tic;
            if isempty(app.live_img) || ~isvalid(app.live_img)
                app.live_img = imagesc(app.LiveAxes, img);
                axis(app.LiveAxes, 'image');
                colorbar(app.LiveAxes);
            else
                app.live_img.CData = img;
            end
            title(app.LiveAxes, label, 'Interpreter', 'none');
            if app.Tabs.SelectedTab ~= app.LiveTab && app.busy
                app.Tabs.SelectedTab = app.LiveTab;
            end
            drawnow limitrate
        end

        function ax = stage_axes(app, name, n)
            %STAGE_AXES The session's figure_host: a tab per stage, n axes in it.
            if ~isfield(app.stage_tabs, name) || ~isvalid(app.stage_tabs.(name).tab)
                t = uitab(app.Tabs, 'Title', app.session.stage(name).title);
                app.stage_tabs.(name) = struct('tab', t, 'grid', []);
            end
            t = app.stage_tabs.(name).tab;
            delete(t.Children);
            g = uigridlayout(t, [1 n]);
            ax = gobjects(1, n);
            for k = 1:n
                ax(k) = uiaxes(g);
            end
            app.Tabs.SelectedTab = t;
        end

        function offer_wavelengths(app, wls)
            items = arrayfun(@num2str, wls(:)', 'UniformOutput', false);
            if ~isempty(items)
                cur = app.WlDrop.Value;
                app.WlDrop.Items = items;
                if any(strcmp(items, cur)), app.WlDrop.Value = cur; end
            end
        end

        function on_wavelength(app)
            wl = str2double(app.WlDrop.Value);
            if wl == app.session.cfg.wavelength, return; end
            if any(strcmp(struct2cell(app.session.status), 'done'))
                c = uiconfirm(app.UIFigure, sprintf(['This run already has finished stages at ' ...
                    '%d nm. Start a NEW run at %d nm? (The current one stays resumable.)'], ...
                    app.session.cfg.wavelength, wl), 'Change wavelength', ...
                    'Options', {'New run', 'Cancel'});
                if ~strcmp(c, 'New run')
                    app.WlDrop.Value = num2str(app.session.cfg.wavelength);
                    return
                end
            end
            try
                c = app.make_cfg(wl, struct());
            catch err
                app.session.log('%s', err.message);
                app.WlDrop.Value = num2str(app.session.cfg.wavelength);
                return
            end
            app.new_run(c);
        end

        function new_run(app, c)
            hw = app.session.hw;
            % Hand the old run's DAQ and ScanImage sessions back NOW: the new run
            % only reopens them when one of its stages needs them, and closing the
            % window before that would leave ScanImage in alignment settings.
            app.session.release();
            % The SLM belongs to a wavelength; a different one must be reopened.
            if isfield(hw, 'slm') && ~isempty(hw.slm) && hw.slm.wavelength ~= c.wavelength
                try, hw.slm.close(); catch, end
                hw.slm = [];
            end
            app.cfg = c;
            app.attach(slmalign.Session(c, hw, 'TimeScale', double(~app.simulate)));
            app.select_stage('compile_probes');
            app.refresh();
        end

        function on_resume(app)
            d = uigetdir(app.session.cfg.paths.run_root, 'Choose an alignment run folder');
            if isequal(d, 0), return; end
            try
                S = load(fullfile(d, 'session.mat'), 'cfg');
            catch err
                app.session.log('Cannot resume %s: %s', d, err.message);
                return
            end
            hw = app.session.hw;
            app.session.release();
            % The SLM belongs to a wavelength (board + LUT). A run at another one
            % must not drive it -- its holograms would go to the wrong arm while
            % the DAQ fires this run's laser.
            if isfield(hw, 'slm') && ~isempty(hw.slm) && hw.slm.wavelength ~= S.cfg.wavelength
                app.session.log(['The connected SLM is the %g nm one; this run is %g nm. ' ...
                    'Closed it: connect the SLM again.'], hw.slm.wavelength, S.cfg.wavelength);
                try, hw.slm.close(); catch, end
                hw.slm = [];
            end
            try
                s = slmalign.Session.resume(d, hw, 'TimeScale', double(~app.simulate));
            catch err
                app.session.log('Cannot resume %s: %s', d, err.message);
                return
            end
            app.attach(s);
            app.refresh();
        end

        function on_param_edit(app, evt)
            path = app.ParamTable.Data{evt.Indices(1), 1};
            old = local_getpath(app.session.cfg, path);
            raw = evt.NewData;
            try
                if ischar(old) || isstring(old)
                    val = char(raw);
                elseif islogical(old)
                    val = logical(str2num(char(raw))); %#ok<ST2NM>
                else
                    val = str2num(char(raw)); %#ok<ST2NM>
                    assert(~isempty(val) && isnumeric(val), 'not a number');
                end
                app.session.cfg = local_setpath(app.session.cfg, path, val);
                app.session.log('cfg.%s: %s -> %s%s', path, local_show(old), local_show(val), ...
                    local_iif(strcmp(app.session.status.(app.selected), 'done'), ...
                    ' (re-run the stage to apply it)', ''));
                app.session.save_session();
            catch err
                app.session.log('cfg.%s not changed: %s', path, err.message);
            end
            app.select_stage(app.selected);
        end

        % ---- the manual steps -----------------------------------------------------
        function toggle_live(app)
            if isempty(app.live)
                app.start_live();
            else
                app.stop_live();
            end
            app.refresh();
        end

        function start_live(app)
            if ~isempty(app.live), return; end
            if ~isfield(app.session.hw, 'camera') || isempty(app.session.hw.camera)
                app.session.log('Connect the camera first.');
                return
            end
            app.Tabs.SelectedTab = app.LiveTab;
            app.live = timer('Name', 'SLMAlignmentLive', 'ExecutionMode', 'fixedSpacing', ...
                'BusyMode', 'drop', 'Period', 0.15, 'TimerFcn', @(~, ~) app.live_tick());
            start(app.live);
        end

        function stop_live(app)
            if ~isempty(app.live) && isvalid(app.live)
                try, stop(app.live); catch, end
                try, delete(app.live); catch, end
            end
            app.live = [];
        end

        function live_tick(app)
            try
                f = app.session.live_frame();
                app.last_frame_t = [];
                app.show_frame(f, sprintf('live  (max %d)', max(f(:))));
            catch err
                app.stop_live();
                app.session.log('Live view stopped: %s', err.message);
                app.refresh();
            end
        end

        function spot_on(app)
            xyz = [app.SpotX.Value app.SpotY.Value app.SpotZ.Value];
            try
                peak = app.session.test_spot(xyz, app.SpotMW.Value);
                app.PeakLabel.Text = sprintf('peak %.0f / %d', peak, app.session.hw.camera.max_value);
                app.start_live();
            catch err
                app.session.log('Test spot failed: %s', err.message);
            end
            app.refresh();
        end

        function spot_off(app)
            app.session.beam_off();
            app.refresh();
        end

        function use_probe_power(app)
            %USE_PROBE_POWER The test spot's power becomes the run's probe power.
            mW = app.SpotMW.Value;
            app.session.cfg.power.probe_mW = mW;
            app.session.log('Probe power for this run set to %.4g mW (from the test spot).', mW);
            app.session.save_session();
            if strcmp(app.selected, 'coarse'), app.select_stage('coarse'); end
        end

        % ---- display ---------------------------------------------------------------
        function refresh(app)
            if isempty(app.UIFigure) || ~isvalid(app.UIFigure) || isempty(app.session), return; end
            s = app.session;
            idle = ~app.busy;
            has = @(d) isfield(s.hw, d) && ~isempty(s.hw.(d));
            for k = 1:numel(app.DEVICES)
                app.DevButtons.(app.DEVICES{k}).Enable = local_onoff(idle);
            end
            app.WlDrop.Enable = local_onoff(idle);
            app.LiveButton.Enable = local_onoff(idle && has('camera'));
            app.LiveButton.Text = local_iif(isempty(app.live), 'Live view', 'Stop live view');
            app.SpotOn.Enable = local_onoff(idle && has('slm') && has('power') && has('camera'));
            % Beam OFF is disabled during a stage too: a second call to the DAQ
            % while the stage's is in flight would time the stage out. ABORT is the
            % way to stop a stage, and it leaves the beam off.
            app.SpotOff.Enable = local_onoff(idle && has('power'));
            app.ResumeButton.Enable = local_onoff(idle);
            app.UseProbeButton.Enable = local_onoff(idle);
            app.ParamTable.Enable = local_onoff(idle);
            app.RefButton.Enable = local_onoff(idle && has('stage'));
            ref = has('stage') && s.hw.stage.reference_set;
            app.RefLabel.Text = local_iif(ref, 'Reference SET', 'Reference not set');
            app.RefLabel.FontColor = local_iif(ref, app.GREEN, app.RED);
            app.UpButton.Enable = local_onoff(idle && ref);
            app.HomeButton.Enable = local_onoff(idle && ref);
            names = fieldnames(app.StageButtons);
            for k = 1:numel(names)
                n = names{k};
                app.StageButtons.(n).Enable = local_onoff(idle && s.ready(n));
                app.StageButtons.(n).Text = local_iif(any(strcmp(s.status.(n), {'done', 'stale'})), ...
                    'Re-run', 'Run');
            end
            app.RunAllButton.Enable = local_onoff(idle);
            app.AbortButton.Enable = local_onoff(~idle);
            drawnow limitrate
        end

        function log_line(app, line)
            if isempty(app.LogBox) || ~isvalid(app.LogBox), return; end
            v = app.LogBox.Value;
            if numel(v) == 1 && isempty(v{1}), v = {}; end
            v{end+1} = line;
            if numel(v) > 500, v = v(end-499:end); end
            app.LogBox.Value = v;
            try, scroll(app.LogBox, 'bottom'); catch, end
            drawnow limitrate
        end

        function set_lamp(~, lamp, col)
            lamp.Color = col;
        end

        function s = devname(app, d)
            s = app.DEV_NAMES{strcmp(app.DEVICES, d)};
        end

        % ---- layout ------------------------------------------------------------------
        function buildUI(app, visible)
            app.UIFigure = uifigure('Name', 'SLM Alignment', 'Position', [40 40 1440 880], ...
                'Visible', local_onoff(visible));
            app.UIFigure.CloseRequestFcn = @(~, ~) app.close_app();
            main = uigridlayout(app.UIFigure, [3 1]);
            main.RowHeight = {34, '1x', 140};

            % ---- top: connections ---------------------------------------------------
            top = uigridlayout(main, [1 2 * numel(app.DEVICES) + 6]);
            top.Padding = [0 0 0 0];
            top.ColumnWidth = [{'fit', 70, 90}, repmat({18, 'fit'}, 1, numel(app.DEVICES)), ...
                {'fit', '1x', 'fit'}];
            uilabel(top, 'Text', 'Wavelength', 'FontWeight', 'bold');
            app.WlDrop = uidropdown(top, 'Items', {'1100', '900'}, ...
                'ValueChangedFcn', @(~, ~) app.on_wavelength());
            uibutton(top, 'Text', 'Connect all', 'FontWeight', 'bold', ...
                'ButtonPushedFcn', @(~, ~) app.connect('all'));
            for k = 1:numel(app.DEVICES)
                d = app.DEVICES{k};
                app.DevLamps.(d) = uilamp(top, 'Color', app.GREY);
                app.DevButtons.(d) = uibutton(top, 'Text', app.DEV_NAMES{k}, ...
                    'Tooltip', sprintf('Connect the %s (again)', app.DEV_NAMES{k}), ...
                    'ButtonPushedFcn', @(~, ~) app.connect(d));
            end
            app.ResumeButton = uibutton(top, 'Text', 'Resume run...', ...
                'ButtonPushedFcn', @(~, ~) app.on_resume());
            app.RunLabel = uilabel(top, 'Text', '', 'FontColor', [0.3 0.3 0.3]);
            uilabel(top, 'Text', '');

            % ---- body ---------------------------------------------------------------
            body = uigridlayout(main, [1 3]);
            body.ColumnWidth = {330, '1x', 330};
            body.Padding = [0 0 0 0];

            % left: setup + stages
            left = uigridlayout(body, [2 1]);
            left.RowHeight = {'fit', '1x'};
            left.Padding = [0 0 0 0];
            setup = uipanel(left, 'Title', 'SETUP (manual steps, in order)', 'FontWeight', 'bold');
            sg = uigridlayout(setup, [9 4]);
            sg.RowHeight = repmat({24}, 1, 9);
            sg.ColumnWidth = {'1x', '1x', '1x', '1x'};
            app.LiveButton = uibutton(sg, 'Text', 'Live view', ...
                'ButtonPushedFcn', @(~, ~) app.toggle_live());
            app.LiveButton.Layout.Column = [1 4];
            lbl = uilabel(sg, 'Text', 'Test spot  SLM x / y / z, mW:');
            lbl.Layout.Column = [1 4];
            ts = app.session_cfg_default('probes.test_spot');
            app.SpotX = uieditfield(sg, 'numeric', 'Value', ts(1), 'Limits', [0 1]);
            app.SpotY = uieditfield(sg, 'numeric', 'Value', ts(2), 'Limits', [0 1]);
            app.SpotZ = uieditfield(sg, 'numeric', 'Value', ts(3));
            app.SpotMW = uieditfield(sg, 'numeric', 'Value', app.cfg.power.probe_mW, 'Limits', [0 Inf]);
            app.SpotOn = uibutton(sg, 'Text', 'Spot + beam ON', 'BackgroundColor', app.HOT, ...
                'FontColor', [1 1 1], 'ButtonPushedFcn', @(~, ~) app.spot_on());
            app.SpotOn.Layout.Column = [1 2];
            app.SpotOff = uibutton(sg, 'Text', 'Beam OFF', ...
                'ButtonPushedFcn', @(~, ~) app.spot_off());
            app.SpotOff.Layout.Column = [3 4];
            app.PeakLabel = uilabel(sg, 'Text', 'peak -');
            app.PeakLabel.Layout.Column = [1 2];
            app.UseProbeButton = uibutton(sg, 'Text', 'Use as probe power', ...
                'Tooltip', 'The test spot''s mW becomes the probe power for the stages', ...
                'ButtonPushedFcn', @(~, ~) app.use_probe_power());
            app.UseProbeButton.Layout.Column = [3 4];
            app.RefButton = uibutton(sg, 'Text', 'Set Sutter reference here', 'FontWeight', 'bold', ...
                'ButtonPushedFcn', @(~, ~) app.set_reference());
            app.RefButton.Layout.Column = [1 3];
            app.RefLabel = uilabel(sg, 'Text', '', 'FontWeight', 'bold');
            app.UpButton = uibutton(sg, 'Text', 'Test +100 um', ...
                'ButtonPushedFcn', @(~, ~) app.try_do(@() app.session.test_sutter(100)));
            app.UpButton.Layout.Column = [1 2];
            app.HomeButton = uibutton(sg, 'Text', 'Back to reference', ...
                'ButtonPushedFcn', @(~, ~) app.try_do(@() app.session.home()));
            app.HomeButton.Layout.Column = [3 4];
            items = {'Ultrasound gel on the objective', 'Both lasers on', ...
                     'ScanImage idle, gain set, near focus', 'Mouse monitor OFF'};
            ck = uigridlayout(sg, [2 2]);
            ck.Layout.Row = [8 9]; ck.Layout.Column = [1 4];
            ck.Padding = [0 0 0 0]; ck.RowSpacing = 0;
            app.Checks = gobjects(1, numel(items));
            for k = 1:numel(items)
                app.Checks(k) = uicheckbox(ck, 'Text', items{k}, 'FontSize', 10);
            end

            stp = uipanel(left, 'Title', 'STAGES', 'FontWeight', 'bold');
            S = slmalign.stage_list();
            sl = uigridlayout(stp, [numel(S) + 3 3]);
            sl.RowHeight = [repmat({22}, 1, numel(S)), {28, 28, 'fit'}];
            sl.ColumnWidth = {16, '1x', 64};
            sl.RowSpacing = 3;
            for k = 1:numel(S)
                n = S(k).name;
                app.StageLamps.(n) = uilamp(sl, 'Color', app.GREY);
                % The title is a button: clicking it shows the stage on the right
                % (what it does, its parameters, its result) without running it.
                app.StageLabels.(n) = uibutton(sl, 'Text', sprintf('%d. %s', k, S(k).title), ...
                    'HorizontalAlignment', 'left', 'BackgroundColor', [0.97 0.97 0.97], ...
                    'ButtonPushedFcn', @(~, ~) app.select_stage(n));
                app.StageButtons.(n) = uibutton(sl, 'Text', 'Run', ...
                    'ButtonPushedFcn', @(~, ~) app.stage_button(n));
                app.StageLabels.(n).Tooltip = S(k).about;
            end
            app.RunAllButton = uibutton(sl, 'Text', 'Run remaining', 'FontWeight', 'bold', ...
                'BackgroundColor', app.GREEN, 'FontColor', [1 1 1], ...
                'ButtonPushedFcn', @(~, ~) app.run_remaining());
            app.RunAllButton.Layout.Column = [1 3];
            app.AbortButton = uibutton(sl, 'Text', 'ABORT', 'FontWeight', 'bold', ...
                'BackgroundColor', app.RED, 'FontColor', [1 1 1], ...
                'ButtonPushedFcn', @(~, ~) app.abort());
            app.AbortButton.Layout.Column = [1 3];
            app.ProgressLabel = uilabel(sl, 'Text', '', 'WordWrap', 'on');
            app.ProgressLabel.Layout.Column = [1 3];

            % centre: tabs
            app.Tabs = uitabgroup(body);
            app.LiveTab = uitab(app.Tabs, 'Title', 'Live camera');
            lg = uigridlayout(app.LiveTab, [1 1]);
            app.LiveAxes = uiaxes(lg);
            title(app.LiveAxes, 'camera');

            % right: the selected stage
            right = uigridlayout(body, [6 1]);
            right.RowHeight = {22, 'fit', 22, '1x', 22, '1x'};
            right.Padding = [0 0 0 0];
            app.InfoTitle = uilabel(right, 'Text', '', 'FontWeight', 'bold');
            app.InfoText = uilabel(right, 'Text', '', 'WordWrap', 'on');
            uilabel(right, 'Text', 'Parameters (double-click a value to edit)', 'FontWeight', 'bold');
            app.ParamTable = uitable(right, 'ColumnName', {'cfg', 'value'}, ...
                'ColumnEditable', [false true], 'ColumnWidth', {170, 'auto'}, ...
                'CellEditCallback', @(~, evt) app.on_param_edit(evt));
            uilabel(right, 'Text', 'Result', 'FontWeight', 'bold');
            app.ResultText = uitextarea(right, 'Editable', 'off', 'Value', {''});

            % bottom: log
            app.LogBox = uitextarea(main, 'Editable', 'off', 'Value', {''}, ...
                'FontName', 'Monospaced', 'FontSize', 11);

        end

        function stage_button(app, name)
            app.select_stage(name);
            app.run_stage(name);
        end

        function v = session_cfg_default(app, path)
            v = local_getpath(app.cfg, path);
        end
    end
end

% ---------------------------------------------------------------------------
function v = local_getpath(s, path)
    parts = strsplit(path, '.');
    v = s;
    for k = 1:numel(parts), v = v.(parts{k}); end
end

function s = local_setpath(s, path, val)
    parts = strsplit(path, '.');
    s = setfield(s, parts{:}, val); %#ok<SFLD>
end

function t = local_show(v)
    if ischar(v) || isstring(v)
        t = char(v);
    elseif islogical(v) && isscalar(v)
        t = mat2str(v);
    elseif isnumeric(v) && numel(v) > 6 && all(abs(diff(v, 2)) < 1e-9)
        t = sprintf('linspace(%g, %g, %d)', v(1), v(end), numel(v));
    elseif isnumeric(v)
        t = mat2str(v, 5);
    else
        t = class(v);
    end
end

function s = local_onoff(tf)
    if tf, s = 'on'; else, s = 'off'; end
end

function v = local_iif(c, a, b)
    if c, v = a; else, v = b; end
end
