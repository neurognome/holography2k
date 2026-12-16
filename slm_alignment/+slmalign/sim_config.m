function cfg = sim_config(cfg)
%SIM_CONFIG Scale a config to the simulated rig, so a whole run takes minutes.
%   cfg = slmalign.sim_config(slmalign.defaults(1100))
%
%   SimWorld's camera is 480 x 640 (the Basler is 768 x 1024) and its ScanImage
%   frame 256 x 256, so the pixel-sized spacings shrink with it, and the burn is
%   cut to a 6 x 6 grid on 5 planes, 1 volume each, so the stacks written to disk
%   stay small. Everything else -- the algorithm, the thresholds, the fits -- is
%   exactly what runs on the rig.
    cfg.superfine.min_sep_px = 70;
    cfg.superfine.targets_per_holo = 12;
    cfg.burn.grid_n = 6;
    cfg.burn.planes = linspace(0, 90, 5);
    cfg.burn.si_volumes = 1;
    cfg.compile.workers = 1;
end
