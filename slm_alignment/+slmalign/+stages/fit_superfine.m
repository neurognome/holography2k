function res = fit_superfine(s)
%FIT_SUPERFINE The SLM <-> camera and SLM -> power fits that are saved.
    res = slmalign.fit.slm_camera(s.results.superfine, s.results.background.size, s.cfg, 'superfine');
    ok = res.used & res.cam(:, 3) > 0 & res.cam(:, 3) < 60;
    res.fwhm_typical = median(res.fwhm(ok), 'omitnan');
    res.summary = sprintf('%s FWHM in the usable volume (0-60 um): %.1f um median.', ...
        res.summary, res.fwhm_typical);
    if s.plots, slmalign.plot.slm_camera(s.axes_for('fit_superfine', 3), res); end
end
