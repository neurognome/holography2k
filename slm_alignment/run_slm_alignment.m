function s = run_slm_alignment(varargin)
%RUN_SLM_ALIGNMENT The whole SLM alignment without the GUI.
%   s = run_slm_alignment('Wavelength', 1100)         % on the rig, every stage
%   s = run_slm_alignment('Simulate', true)           % a SimWorld, in minutes
%   s = run_slm_alignment('Resume', '<run folder>')   % finish an interrupted run
%   s = run_slm_alignment(..., 'Upto', 'fit_superfine')   % stop after a stage
%   s = run_slm_alignment(..., 'Config', struct('probes', struct('n', 120)))
%
%   On the rig, focus on the slide at the ScanImage imaging plane FIRST, then pass
%   'SetReference', true: that position becomes depth 0 for the whole run. (The
%   GUI does this with a button, after its live view.) Without it the first
%   stage that moves the Sutter refuses to start.
%
%   Returns the Session, still connected; s.close() hands back the DAQ and
%   ScanImage and closes the ports. If a stage fails it closes the session
%   itself -- beam off, ScanImage restored, ports released, since nothing else
%   could once the error unwinds -- and then raises the error; the run folder
%   keeps every stage that finished, so 'Resume' carries on from there.
%
%   See also SLMAlignmentApp, slmalign.Session, slmalign.defaults.
    p = inputParser;
    p.addParameter('Wavelength', 1100);
    p.addParameter('Simulate', false);
    p.addParameter('Config', struct());
    p.addParameter('Resume', '');
    p.addParameter('Upto', 'save');
    p.addParameter('Plots', true);
    p.addParameter('SetReference', false);
    p.addParameter('TimeScale', []);
    p.addParameter('World', []);
    p.parse(varargin{:});
    o = p.Results;
    sim = logical(o.Simulate);
    slmalign_paths(sim);
    ts = o.TimeScale;
    if isempty(ts), ts = double(~sim); end

    if isempty(o.Resume)
        cfg = slmalign.defaults(o.Wavelength);
        if sim, cfg = slmalign.sim_config(cfg); end
        cfg = slmalign.merge_cfg(cfg, o.Config);
        hw = slmalign.hw.connect(cfg, 'Simulate', sim, 'World', o.World);
        s = slmalign.Session(cfg, hw, 'Plots', o.Plots, 'TimeScale', ts);
    else
        S = load(fullfile(o.Resume, 'session.mat'), 'cfg');
        hw = slmalign.hw.connect(S.cfg, 'Simulate', sim, 'World', o.World);
        s = slmalign.Session.resume(o.Resume, hw, 'Plots', o.Plots, 'TimeScale', ts);
    end
    if o.SetReference
        s.set_reference();
    end
    [ok, err] = s.run_remaining(o.Upto);
    if ~ok
        s.log(['Stopped. Every finished stage is kept in %s; carry on with ' ...
               'run_slm_alignment(''Resume'', ''%s'', ''SetReference'', true).'], s.run_dir, s.run_dir);
        s.close();
        rethrow(err);
    end
end
