function res = si_depth_fit(s)
%SI_DEPTH_FIT Optotune plane <-> camera depth (old process_optotune).
    res = slmalign.fit.si_depth(s.results.si_depth, s.results.background, s.cfg);
    if s.plots, slmalign.plot.si_depth(s.axes_for('si_depth_fit', 3), res); end
end
