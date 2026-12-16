function res = fine(s)
%FINE Probes regrouped into multi-target holograms, swept finely (old second pass).
%   Targets that peaked at the same coarse depth are grouped (up to group_size,
%   min_sep_px apart), each group swept over +/- half_range_um around that depth,
%   and every target's depth profile fitted with a Gaussian. Its xy stays the
%   coarse one (the old "approach 1").
    c = s.cfg.fine;
    co = s.results.coarse;
    xyz = [co.xy; co.depth];
    [groups, plane_z] = slmalign.plan.group_targets(xyz, c, s.cfg.fit.seed + 20);
    flat = [groups{:}];
    if c.skip_two_target
        flat = flat(cellfun(@numel, flat) ~= 2);
    end
    coords = cellfun(@(g) co.slm(:, g)', flat, 'UniformOutput', false);
    s.log('Compiling %d multi-target holograms (%d targets) over %d planes...', ...
        numel(flat), numel([flat{:}]), numel(plane_z));
    H = s.hw.slm.compile_many(coords, s.use_gpu_multi(), false);

    sz = s.results.background.size;
    T = {};
    for j = 1:numel(flat)
        g = flat{j};
        z0 = co.depth(g(1));
        zs = z0 + linspace(-c.half_range_um, c.half_range_um, c.n_steps);
        stack = zeros([sz c.n_steps]);
        s.hw.slm.feed(H{j});
        mW = numel(g) * s.cfg.power.probe_mW * c.power_factor;
        for k = 1:c.n_steps
            s.hw.stage.move(zs(k));
            if k == 1, s.wait(c.first_settle_s); else, s.wait(c.settle_s); end
            s.beam_on(mW);
            stack(:, :, k) = s.grab_signal(c.n_frames);
            s.hw.power.beam_off();
            s.frame(stack(:, :, k), sprintf('hologram %d/%d, %+.0f um', j, numel(flat), zs(k)));
        end
        s.hw.stage.to_reference();
        for t = g
            [prof, r, cc] = slmalign.detect.box_profile(stack, co.xy(:, t)', c.box_half_px);
            [v, d, fw] = slmalign.fit.gauss_peak(zs, prof);
            T{end+1} = [t, co.slm(1:3, t)', co.xy(:, t)', d, v, fw, r, cc]; %#ok<AGROW>
        end
        s.progress(j / numel(flat), 'hologram %d/%d', j, numel(flat));
    end
    s.hw.slm.blank();
    M = vertcat(T{:});
    res = struct('probe', M(:, 1), 'slm', M(:, 2:4), 'cam', M(:, 5:7), 'value', M(:, 8), ...
        'fwhm', M(:, 9), 'fine_xy', M(:, 10:11), 'groups', {groups}, 'plane_z', plane_z);
    res.summary = sprintf('%d targets measured in %d holograms (%d of %d probes grouped).', ...
        size(M, 1), numel(flat), size(M, 1), size(co.slm, 2));
end
