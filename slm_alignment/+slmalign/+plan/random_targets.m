function slm = random_targets(n, slm_cfg, z_decimals, seed)
%RANDOM_TARGETS Probe hologram targets, uniform in the SLM box (old create_holograms).
%   slm = slmalign.plan.random_targets(250, cfg.slm, 3, seed)   % 4 x n: x;y;z;1
%
%   z is rounded to z_decimals because the compile groups targets by distinct
%   depth, and fewer distinct depths is faster.
    s = RandStream('mt19937ar', 'Seed', seed);
    u = rand(s, 3, n);
    lo = [slm_cfg.x_range(1); slm_cfg.y_range(1); slm_cfg.z_range(1)];
    hi = [slm_cfg.x_range(2); slm_cfg.y_range(2); slm_cfg.z_range(2)];
    slm = [lo + u .* (hi - lo); ones(1, n)];
    slm(3, :) = round(slm(3, :), z_decimals);
end
