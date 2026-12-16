function res = burn_plan(s)
%BURN_PLAN Holes to burn, and their holograms (old FOV boundary + burn compile).
    res = slmalign.plan.burn_grid(s.results.si_depth_fit, s.results.fit_superfine, ...
        s.results.background.size, s.cfg);
    if isfield(s.cache, 'burn'), s.cache = rmfield(s.cache, 'burn'); end
    s.results.burn_plan = res;      % holograms() compiles from it
    s.holograms('burn');
    if s.plots, slmalign.plot.burn_plan(s.axes_for('burn_plan', 2), res); end
end
