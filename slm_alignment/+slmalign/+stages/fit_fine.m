function res = fit_fine(s)
%FIT_FINE First SLM <-> camera and SLM -> power fits (old process_holograms).
    res = slmalign.fit.slm_camera(s.results.fine, s.results.background.size, s.cfg, 'fine');
    if s.plots, slmalign.plot.slm_camera(s.axes_for('fit_fine', 3), res); end
end
