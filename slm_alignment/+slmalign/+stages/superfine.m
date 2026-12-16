function res = superfine(s)
%SUPERFINE Dense, well-separated multi-target holograms (old superfine_holograms).
%   Targets are chosen where the first-pass fits predict them, grouped by
%   predicted depth; each depth group is swept once with all its holograms shown
%   in turn at every step. Each target's xy is the spot centre in its box, its
%   depth the Gaussian peak of its profile.
    c = s.cfg.superfine;
    plan = slmalign.plan.superfine_targets(s.results.fit_fine, c, s.cfg.slm, s.cfg.fit.seed + 30);
    if plan.shortfall > 0
        s.log(['%d hologram(s) short of the %d planned: not enough well-separated ' ...
               'candidates in some depth groups.'], plan.shortfall, c.planes * c.holos_per_plane);
    end
    flat = [plan.groups{:}];
    coords = cellfun(@(g) plan.slm(g, :), flat, 'UniformOutput', false);
    s.log('Compiling %d superfine holograms (%d targets)...', numel(flat), numel([flat{:}]));
    H = s.hw.slm.compile_many(coords, s.use_gpu_multi(), false);

    sz = s.results.background.size;
    T = {};
    j0 = 0;
    for p = 1:numel(plan.groups)
        gs = plan.groups{p};
        zs = plan.plane_z(p) + linspace(-c.half_range_um, c.half_range_um, c.n_steps);
        stack = zeros([sz c.n_steps numel(gs)], 'single');
        for k = 1:c.n_steps
            s.hw.stage.move(zs(k));
            if k == 1, s.wait(c.first_settle_s); else, s.wait(c.settle_s); end
            for j = 1:numel(gs)
                s.hw.slm.feed(H{j0 + j});
                s.beam_on(c.power_factor * numel(gs{j}) * s.cfg.power.probe_mW);
                stack(:, :, k, j) = s.grab_signal(c.n_frames);
                s.hw.power.beam_off();
            end
            s.frame(max(stack(:, :, k, :), [], 4), sprintf('depth group %d/%d, %+.0f um', ...
                p, numel(plan.groups), zs(k)));
            s.progress(((p - 1) * c.n_steps + k) / (numel(plan.groups) * c.n_steps), ...
                'depth group %d/%d, step %d/%d', p, numel(plan.groups), k, c.n_steps);
        end
        s.hw.stage.to_reference();
        for j = 1:numel(gs)
            for t = gs{j}
                [prof, r, cc] = slmalign.detect.box_profile(stack(:, :, :, j), plan.expect(t, 1:2), c.box_half_px);
                [v, d, fw] = slmalign.fit.gauss_peak(zs, prof);
                T{end+1} = [plan.slm(t, 1:3), r, cc, d, v, fw, plan.expect(t, :)]; %#ok<AGROW>
            end
        end
        j0 = j0 + numel(gs);
    end
    s.hw.slm.blank();
    M = vertcat(T{:});
    res = struct('slm', M(:, 1:3), 'cam', M(:, 4:6), 'value', M(:, 7), 'fwhm', M(:, 8), ...
        'expect', M(:, 9:11), 'plan', plan);
    res.summary = sprintf('%d targets measured in %d holograms over %d depth groups.', ...
        size(M, 1), numel(flat), numel(plan.groups));
end
