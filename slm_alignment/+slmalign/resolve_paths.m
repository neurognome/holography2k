function cfg = resolve_paths(cfg, simulated)
%RESOLVE_PATHS Fill the empty cfg.paths from the rig, or a temp folder in simulation.
%   cfg = slmalign.resolve_paths(cfg, simulated)
%
%   On the rig, from the config the DAQ published (rig_remote_get), exactly as
%   the holo listener reads it -- so the calibration lands in the folder
%   find_latest_calib reads:
%     calib_dir   paths.calib_dir
%     run_root    <calib_dir>/alignment_runs
%     scratch     paths.holo_scratch (the shared folder ScanImage grabs go to)
%   A simulated run NEVER writes to those: everything goes under tempdir, and
%   the legacy mirror is switched off.
    P = cfg.paths;
    if simulated
        base = fullfile(tempdir, 'slmalign_sim');
        P = local_fill(P, 'calib_dir', fullfile(base, 'calibs'));
        P = local_fill(P, 'run_root', fullfile(base, 'runs'));
        P = local_fill(P, 'scratch', fullfile(base, 'scratch'));
        P.legacy_mirror = '';
    else
        P = local_fill(P, 'calib_dir', local_rig('paths.calib_dir', 'C:\Users\holos\Documents\calibs'));
        P = local_fill(P, 'run_root', fullfile(P.calib_dir, 'alignment_runs'));
        P = local_fill(P, 'scratch', local_rig('paths.holo_scratch', 'K:\Calib\Temp3'));
    end
    P = local_fill(P, 'scratch_si', P.scratch);
    cfg.paths = P;
end

function P = local_fill(P, f, v)
    if ~isfield(P, f) || isempty(P.(f)), P.(f) = v; end
end

function v = local_rig(path, fallback)
    try
        v = rig_remote_get(path, fallback);
    catch
        v = fallback;
    end
end
