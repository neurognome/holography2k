function res = compile_probes(s)
%COMPILE_PROBES Random single-target holograms across the SLM box (old create_holograms).
%   With cfg.probes.reload_file set to an old tempHololist*.mat, its out.slmCoords
%   and out.hololist are used instead (the old reloadHolos = 1).
    c = s.cfg.probes;
    if isfield(c, 'reload_file') && ~isempty(c.reload_file)
        L = load(c.reload_file, 'out');
        slm = L.out.slmCoords;
        H = arrayfun(@(i) L.out.hololist(:, :, i), 1:size(slm, 2), 'UniformOutput', false);
        s.log('Reloaded %d probe holograms from %s.', size(slm, 2), c.reload_file);
    else
        slm = slmalign.plan.random_targets(c.n, s.cfg.slm, c.z_decimals, s.cfg.fit.seed + 10);
        coords = arrayfun(@(i) slm(:, i)', 1:c.n, 'UniformOutput', false);
        s.log('Compiling %d probe holograms...', c.n);
        s.ensure_pool();
        H = s.hw.slm.compile_many(coords, false, ~s.simulated());
    end
    s.cache.probes = H;
    res = struct('slm', slm, 'n', size(slm, 2), 'setup_note', s.hw.slm.setup_note);
    res.summary = sprintf('%d probe holograms in SLM x %s, y %s, z %s (%s).', res.n, ...
        mat2str(s.cfg.slm.x_range), mat2str(s.cfg.slm.y_range), mat2str(s.cfg.slm.z_range), ...
        res.setup_note);
    if s.plots, slmalign.plot.probes(s.axes_for('compile_probes', 1), res); end
end
