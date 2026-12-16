function [s, cmp] = replay_slm_alignment(source, varargin)
%REPLAY_SLM_ALIGNMENT Re-run the alignment's ANALYSIS on saved data, and compare.
%   [s, cmp] = replay_slm_alignment('<run folder>')
%   [s, cmp] = replay_slm_alignment('<run folder>', 'Config', struct('holes', struct('search', 'global')))
%   [s, cmp] = replay_slm_alignment('CalibWorkspace_1100.mat')      % an OLD run
%   [s, cmp] = replay_slm_alignment(..., 'SISize', [512 512], 'Plots', false)
%
%   Nothing is acquired and nothing is written to the calibration folder: the
%   measurements are taken from the source, the analysis stages run again with
%   this code (and any 'Config' overrides), and the result is compared with the
%   source's calibration by putting the same ScanImage targets through both
%   (slmalign.io.compare_coc). The replay is its own run folder, beside the
%   source's, so nothing of the source is touched.
%
%   A run folder of this package: si_depth_fit, fit_fine, fit_superfine, holes
%   (if the burn's tiffs are still where the burn left them) and si_fit re-run.
%   An old align_slm_to_camera_scope2k workspace (CalibWorkspace_<nm>.mat):
%   si_depth_fit, fit_fine, fit_superfine and si_fit re-run on its measurements;
%   the holes are the OLD detections (the workspace has no tiffs). This is the
%   check to make before trusting the new analysis with a real rig's data.
%
%   cmp.summary is the one line to read.
    p = inputParser;
    p.addParameter('Config', struct());
    p.addParameter('Plots', true);
    p.addParameter('SISize', [512 512]);
    p.addParameter('Out', '');
    p.addParameter('Wavelength', []);
    p.parse(varargin{:});
    o = p.Results;
    here = fileparts(mfilename('fullpath'));
    addpath(here, fileparts(here), fullfile(fileparts(here), 'holorequest'));

    stamp = char(datetime('now', 'Format', 'yyMMdd_HHmmss'));
    if isfolder(source)
        S = load(fullfile(source, 'session.mat'));
        cfg = slmalign.merge_cfg(S.cfg, o.Config);
        old = slmalign.Session.resume(source, struct('simulated', S.simulated), 'Plots', false);
        R = old.results;
        old_coc = [];
        if isfield(R, 'si_fit'), old_coc = R.si_fit.CoC; end
        keep = {'compile_probes', 'background', 'si_depth', 'coarse', 'fine', 'superfine', ...
                'burn_plan', 'burn'};
        redo = {'si_depth_fit', 'fit_fine', 'fit_superfine', 'holes', 'si_fit'};
        burn_files_here = isfield(R, 'burn') && isfile(R.burn.base_file);
        if ~burn_files_here
            keep{end+1} = 'holes';
            redo = setdiff(redo, {'holes'}, 'stable');
        end
        out = o.Out;
        if isempty(out), out = [source '_replay_' stamp]; end
        sim = S.simulated;
    else
        [R, info] = slmalign.io.legacy_results(source, o.SISize);
        wl = o.Wavelength;
        if isempty(wl) && isfield(info, 'wavelength'), wl = info.wavelength; end
        if isempty(wl), wl = 1100; end
        cfg = slmalign.merge_cfg(slmalign.defaults(wl), o.Config);
        old_coc = [];
        if isfield(info, 'old_CoC'), old_coc = info.old_CoC; end
        keep = {'background', 'si_depth', 'fine', 'superfine', 'burn_plan', 'holes'};
        redo = {'si_depth_fit', 'fit_fine', 'fit_superfine', 'si_fit'};
        out = o.Out;
        if isempty(out)
            [d, f] = fileparts(source);
            out = fullfile(d, [f '_replay_' stamp]);
        end
        sim = false;
        if ~isempty(info.missing)
            fprintf('replay: the workspace lacks %s.\n', strjoin(info.missing, ', '));
        end
    end

    s = slmalign.Session(cfg, struct('simulated', sim), 'RunDir', out, 'Plots', o.Plots, 'Resume', true);
    s.log('Replay of %s: keeping %s; re-running %s.', source, strjoin(keep, ', '), strjoin(redo, ', '));
    for k = 1:numel(keep)
        if isfield(R, keep{k})
            s.results.(keep{k}) = R.(keep{k});
            s.status.(keep{k}) = 'done';
        end
    end
    for k = 1:numel(redo)
        [ok, err] = s.run(redo{k});
        if ~ok, rethrow(err); end
    end

    cmp = [];
    if ~isempty(old_coc)
        cmp = slmalign.io.compare_coc(s.results.si_fit.CoC, old_coc, ...
            s.results.holes.si_size, s.results.burn_plan.planes);
        s.log('Compared with the source''s calibration: %s', cmp.summary);
    end
    s.save_session();
end
