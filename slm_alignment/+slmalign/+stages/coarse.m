function res = coarse(s)
%COARSE Every probe hologram at a few Sutter depths (old "Coarse Data").
%   Each probe's xy is the spot centre of its blurred max projection over depth;
%   its coarse depth is the depth where the mean of a small box there peaks.
    c = s.cfg.coarse;
    H = s.holograms('probes');
    slm = s.results.compile_probes.slm;
    n = numel(H);
    zs = c.z_um;
    sz = s.results.background.size;
    stack = zeros([sz numel(zs) n], 'uint8');
    mW = s.cfg.power.probe_mW;
    for i = 1:numel(zs)
        s.hw.stage.move(zs(i));
        if i == 1, s.wait(c.first_settle_s); else, s.wait(c.settle_s); end
        for k = 1:n
            s.hw.slm.feed(H{k});
            s.beam_on(mW);
            f = s.grab_signal(c.n_frames);
            s.hw.power.beam_off();
            f = imgaussfilt(f, c.blur_sigma_px);
            stack(:, :, i, k) = uint8(min(f, 255));
            if mod(k, 10) == 0 || k == n
                s.frame(max(stack(:, :, i, 1:k), [], 4), sprintf('depth %+g um, probe %d/%d', zs(i), k, n));
            end
            s.progress(((i - 1) * n + k) / (numel(zs) * n), 'depth %d/%d, probe %d/%d', i, numel(zs), k, n);
            s.check_abort();
        end
    end
    s.hw.stage.to_reference();
    s.hw.slm.blank();

    xy = nan(2, n); vals = nan(numel(zs), n); depth = nan(1, n);
    for k = 1:n
        mx = max(stack(:, :, :, k), [], 3);
        [r, cc] = slmalign.detect.spot_center(mx);
        xy(:, k) = [r; cc];
        [rows, cols] = slmalign.detect.clipped_box([r cc], c.box_half_px, sz);
        v = squeeze(mean(mean(double(stack(rows, cols, :, k)), 1), 2));
        vals(:, k) = v;
        [~, b] = max(v);
        depth(k) = zs(b);
    end
    res = struct('xy', xy, 'vals', vals, 'depth', depth, 'z_um', zs, 'slm', slm, ...
        'overview', max(max(stack, [], 4), [], 3));
    res.summary = sprintf('%d probes located; coarse depths %s um.', n, ...
        mat2str(unique(depth)));
    if s.plots, slmalign.plot.coarse(s.axes_for('coarse', 2), res); end
end
