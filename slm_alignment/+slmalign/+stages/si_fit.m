function res = si_fit(s)
%SI_FIT ScanImage <-> camera and ScanImage <-> SLM, and the assembled CoC.
    plan = s.burned_plan();          % the plan the holes were burned from
    T = plan.holes;
    Hs = s.results.holes;
    holes = struct('si', Hs.si, 'cam', [T.cam_row T.cam_col T.opt_z], 'slm', T.slm, ...
        'z', Hs.z, 'detected', Hs.detected);
    res = slmalign.fit.si_slm(holes, Hs.si_size, s.cfg);
    sd = s.results.si_depth_fit;
    fs = s.results.fit_superfine;
    res.CoC = struct('camToOpto', sd.camToOpto, 'OptZToCam', sd.OptZToCam, ...
        'camToSLM', fs.camToSLM, 'SLMtoCam', fs.SLMtoCam, 'SLMtoPower', fs.SLMtoPower, ...
        'CamToSI', res.CamToSI, 'SItoCam', res.SItoCam, 'SItoSLM', res.SItoSLM, ...
        'SLMtoSI', res.SLMtoSI);
    rt = slmalign.fit.roundtrip(res.CoC, Hs.si_size, plan.planes, 10000, s.cfg.fit.seed);
    res.roundtrip = rt;
    res.summary = sprintf('%s %s', res.summary, rt.summary);
    if s.plots, slmalign.plot.si_fit(s.axes_for('si_fit', 2), res); end
end
