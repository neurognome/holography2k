function cfg = defaults(wavelength)
%DEFAULTS Every tunable of the SLM alignment, with units, in one place.
%   cfg = slmalign.defaults(1100)
%
%   The values are what align_slm_to_camera_scope2k and its sub-scripts actually
%   ran with (not what their comments said), so a run with these defaults
%   reproduces the old calibration procedure. Where the rewrite changed a
%   behaviour, the option for the old one sits next to it and says so.
%
%   Units: um = micrometres at the sample (Sutter travel), px = camera pixels
%   unless the name says si_px, mW = milliwatts at the sample as the DAQ's power
%   LUT defines them, s = seconds.
%
%   COORDINATES. Camera and ScanImage image coordinates are (row, col), and the
%   old code called them (x, y): x = ROW, y = COLUMN. That is preserved exactly,
%   because the saved CoC is consumed by function_SItoSLM in that convention.
%   SLM coordinates are (x, y, z) in SLM units, x and y in [0, 1].

    if nargin < 1 || isempty(wavelength), wavelength = 1100; end
    cfg = struct();
    cfg.wavelength = wavelength;

    % ---- per-wavelength values ----------------------------------------------
    % 1100: the values align_slm_to_camera_scope2k last ran with.
    % 900:  taken from that script's COMMENTS ("0.3 for 900", "900: 5X",
    %       "2 for 900", the 900 X/Y ranges). Never run in this form -- confirm
    %       them on the first 900 nm alignment.
    switch wavelength
        case 1100
            cfg.slm.x_range = [0.10 0.95];
            cfg.slm.y_range = [0.10 0.95];
            cfg.slm.z_range = [-0.07 0.02];
            cfg.power.probe_mW = 0.75;          % one single-target hologram
            cfg.superfine.power_factor = 5;     % x n_targets x probe_mW
            cfg.burn.power_factor = 12;         % x probe_mW / DE^de_power_exponent
            cfg.burn.long_factor = 3;           % burns longer than long_s are x this
            cfg.unconfirmed = {};
        case 900
            cfg.slm.x_range = [0.00 0.85];
            cfg.slm.y_range = [0.05 0.95];
            cfg.slm.z_range = [-0.07 0.02];
            cfg.power.probe_mW = 0.3;
            cfg.superfine.power_factor = 2;
            cfg.burn.power_factor = 5;
            cfg.burn.long_factor = 2;
            cfg.unconfirmed = {'slm.x_range', 'slm.y_range', 'power.probe_mW', ...
                'superfine.power_factor', 'burn.power_factor', 'burn.long_factor'};
        otherwise
            error('slmalign:wavelength', ...
                ['No alignment defaults for %g nm. Add a case to slmalign.defaults ' ...
                 '(copy 1100 and adjust the SLM ranges and powers).'], wavelength);
    end

    % ---- camera and display ----------------------------------------------------
    cfg.camera.max_value = 255;        % 8-bit Basler
    cfg.camera.px_per_um = 1.0;        % ONLY for reporting errors in um. The old
                                       % scripts used 0.577, 1.3 and 1.0 in
                                       % different places; measure it and set it.
    cfg.si.fov_um_zoom1 = 800;         % ONLY for reporting SI errors in um (the old
                                       % hole analysis used 400 and 800 in turn).

    % ---- probe holograms (old create_holograms) --------------------------------
    cfg.probes.n = 250;                % "you can almost get through 750 with water"
    cfg.probes.z_decimals = 3;         % rounding SLM z speeds up the compile
    cfg.probes.test_spot = [0.55 0.55 -0.01];   % the manual "find the spot" hologram

    % ---- background ---------------------------------------------------------------
    cfg.background.n_frames = 10;

    % ---- ScanImage depth calibration (old SI Depth calibration + process_optotune)
    cfg.si_depth.planes = linspace(0, 90, 15);  % optotune planes; SI maxes out at 89
    cfg.si_depth.sutter_um = -15:5:130;         % Sutter sweep at each plane
    cfg.si_depth.n_frames = 6;                  % frames averaged per Sutter step
    cfg.si_depth.grid_n = 25;                   % grid_n x grid_n sample boxes
    cfg.si_depth.box_half_px = 15;              % box is (2*box_half+1)^2
    cfg.si_depth.first_settle_s = 3;
    cfg.si_depth.settle_s = 0.3;
    cfg.si_depth.peak_method = 'max';           % 'max' (what ran) | 'gauss'
    cfg.si_depth.thresh_k = 1.5;                % keep peaks > k*bg_std/sqrt(nbg+n)
    cfg.si_depth.depth_limits_um = [-15 110];   % peaks outside are excluded
    % The old script's saturation exclusion was dead code (overwritten on the next
    % line). It is applied now; set to Inf to reproduce the old behaviour.
    cfg.si_depth.saturation = 255;

    % ---- coarse holographic search (old Coarse Data) --------------------------------
    cfg.coarse.z_um = linspace(-25, 150, 9);
    cfg.coarse.n_frames = 10;
    cfg.coarse.blur_sigma_px = 2;
    cfg.coarse.box_half_px = 5;
    cfg.coarse.first_settle_s = 2;
    cfg.coarse.settle_s = 0.2;

    % ---- multi-target fine search (old create_multiholograms + second pass) ---------
    cfg.fine.n_steps = 13;
    cfg.fine.half_range_um = 40;
    cfg.fine.group_size = 5;           % targets per hologram, shrinking to min_size
    cfg.fine.min_size = 3;
    cfg.fine.min_sep_px = 30;          % no two targets of a hologram closer than this
    cfg.fine.max_iter = 1000;
    cfg.fine.power_factor = 2;         % x n_targets x probe_mW ("remove *2 later")
    cfg.fine.n_frames = 10;
    cfg.fine.box_half_px = 20;         % must stay below min_sep_px
    cfg.fine.first_settle_s = 1;
    cfg.fine.settle_s = 0.1;
    % The old pass skipped every 2-target hologram (`== 2`, with "% or <3 ??") and
    % kept 1-target ones. All are used now; true reproduces the old skip.
    cfg.fine.skip_two_target = false;

    % ---- SLM <-> camera fits (old process_holograms / superfine fits) ----------------
    cfg.fit.camera_terms = 'quadratic_full';   % 23-term 3D polynomial
    cfg.fit.power_terms = 'quadratic';         % 11-term
    cfg.fit.si_terms = 'quadratic';            % 11-term (SI <-> camera/SLM)
    cfg.fit.optotune_terms = 'quadratic_full';
    % The old code had two function_3DCoCIterative copies; the one that ran (the
    % repo root's, by path order) dropped every outlier above the threshold each
    % pass. 'one_at_a_time' is the alignment folder's copy: drop the worst only.
    cfg.fit.outlier_mode = 'batch';
    cfg.fit.max_iter = 500;
    % Fraction held out to REPORT error (never used to fit). The old fits held out
    % fixed counts: 50 (fine) and 750 of ~1400 (superfine).
    cfg.fit.holdout_frac = 0.15;
    cfg.fit.seed = 1;                          % reproducible holdout split

    % fine-pass exclusions and fit
    cfg.fit.fine.err_scalar = 2.5;
    cfg.fit.fine.min_value = 10;
    cfg.fit.fine.depth_limits_um = [-20 200];
    % superfine exclusions and fit
    cfg.fit.superfine.err_scalar = 3;
    cfg.fit.superfine.min_value = 1;
    cfg.fit.superfine.depth_limits_um = [-25 150];

    % ---- superfine search (old superfine_holograms) --------------------------------
    cfg.superfine.n_sim = 10000;       % candidate targets drawn in camera space
    cfg.superfine.planes = 7;          % k-means depth groups
    cfg.superfine.holos_per_plane = 10;
    cfg.superfine.targets_per_holo = 20;
    cfg.superfine.min_sep_px = 100;    % enforced now (the old check looked at the
                                       % wrong points, so it never was)
    cfg.superfine.max_iter = 10000;
    cfg.superfine.n_steps = 13;
    cfg.superfine.half_range_um = 40;
    cfg.superfine.n_frames = 5;
    cfg.superfine.box_half_px = 20;
    cfg.superfine.first_settle_s = 1;
    cfg.superfine.settle_s = 0.2;

    % ---- burn plan (old SI FOV boundary + "Plot Hole Burn Stuff") -------------------
    cfg.burn.grid_n = 8;               % grid_n x grid_n per plane before omissions
    cfg.burn.si_match_threshold = 0;   % SI-detection probability to count as in-FOV
    cfg.burn.margin_frac = 0.01;       % grid box beyond the FOV boundary
    cfg.burn.omit_frac = 0.1;          % random holes dropped, so the pattern is unique
    cfg.burn.planes = [];              % [] = the SI depth calibration's planes
    cfg.burn.seed = 2;

    % ---- burning (old Burn section) ----------------------------------------------
    cfg.burn.si_volumes = 5;           % SI volumes averaged per grab
    cfg.burn.si_beam_power = 15;       % ScanImage imaging power, % ("don't bleach")
    cfg.burn.base_time_s = 0.3;        % burn time = base / DE^de_time_exponent
    cfg.burn.max_time_s = 3;
    cfg.burn.long_s = 0.5;             % burns longer than this are x long_factor
    cfg.burn.de_floor = 0.05;          % below this the hole is skipped, not burned
    cfg.burn.de_power_exponent = 1.25;
    cfg.burn.de_time_exponent = 2;
    cfg.burn.max_mW = 2000;            % "cap for errors"
    cfg.burn.first_settle_s = 5;
    cfg.burn.settle_s = 2;
    cfg.burn.post_burn_wait_s = 2;     % before the grab that images the hole
    cfg.burn.grab_timeout_s = 60;
    % A reference grab at the start of every plane, so the first hole of a plane
    % has a before-image taken at the same Sutter position. The old flow had none
    % and threw the first hole of every plane away.
    cfg.burn.reference_per_plane = true;

    % ---- hole detection (old process_holeburns_claude) ---------------------------
    % 'max_plane': difference each plane of the stack against the previous grab's
    % same plane, keep the strongest. 'mean_all' is the old behaviour (average all
    % planes, which dilutes a hole that is in focus on one of them).
    cfg.holes.plane_mode = 'max_plane';
    % 'predicted': once predict_after holes are found, search a window around
    % where a running camera->SI fit says the next one is, falling back to the
    % whole frame. 'global' is the old behaviour.
    cfg.holes.search = 'predicted';
    cfg.holes.predict_after = 6;
    cfg.holes.search_radius_si_px = 40;
    cfg.holes.fine_gauss = 1;
    cfg.holes.dog_sigma = [1.5 5];
    cfg.holes.min_z = 2.5;             % detection gate (z-score of the DoG peak)
    cfg.holes.fit_min_z = 7;           % only holes this strong go into the fit
    cfg.holes.excl_radius_si_px = 30;  % never re-find one of the last n_previous
    cfg.holes.n_previous = 4;
    cfg.holes.edge_si_px = 9;          % holes this close to the frame edge excluded
    cfg.holes.err_scalar = 3;

    % ---- hologram compilation -------------------------------------------------------
    cfg.compile.workers = 10;          % parpool size, created once and reused
    cfg.compile.use_gpu_multi = [];    % [] = the rig's holo.use_gpu
    cfg.compile.cgh_method = [];       % [] = the rig's holo.cgh_method (as the listener)

    % ---- power safety -------------------------------------------------------------
    cfg.power.max_on_s = 5;            % DAQ watchdog for a grab's beam_on
    cfg.power.live_max_on_s = 60;      % for the GUI's live test-spot view

    % ---- paths ----------------------------------------------------------------------
    % [] = resolved from the rig (rig_remote_get) at connect time.
    cfg.paths.calib_dir = [];          % where *_Calib_<nm>.mat goes (find_latest_calib)
    cfg.paths.run_root = [];           % [] = <calib_dir>/alignment_runs
    cfg.paths.scratch = [];            % shared folder grabs are moved to (holo_scratch)
    cfg.paths.scratch_si = [];         % the SAME folder as the SI computer names it
                                       % ([] = same string as scratch)
    cfg.paths.legacy_mirror = 'C:\Users\holos\Documents\SLM_Management\Calib_Data';

    % ---- timeouts (s) ------------------------------------------------------------
    cfg.timeout.daq = 10;
    cfg.timeout.si = 20;
end
