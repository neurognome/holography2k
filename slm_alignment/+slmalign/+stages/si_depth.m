function res = si_depth(s)
%SI_DEPTH Where each part of the ScanImage field is in focus, for each optotune plane.
%   (old "Scan Image Planes Calibration")
%   For every optotune plane, ScanImage images it continuously while the Sutter
%   steps through sutter_um; the camera's mean in each grid box at each step is
%   recorded. A box is brightest when the slide sits at that plane's depth there.
    c = s.cfg.si_depth;
    bg = s.results.background;
    sz = bg.size;
    n = c.grid_n;
    xs = round(linspace(1, sz(1), n + 2)); xs([1 end]) = [];
    ys = round(linspace(1, sz(2), n + 2)); ys([1 end]) = [];
    [Y, X] = meshgrid(ys, xs);
    X = X'; Y = Y';
    grid_xy = [X(:)'; Y(:)'];              % rows outer, columns inner, as the old loop
    lin = sub2ind(sz, grid_xy(1, :), grid_xy(2, :));
    box = ones(2 * c.box_half_px + 1) / (2 * c.box_half_px + 1)^2;

    planes = c.planes; zs = c.sutter_um;
    vals = zeros(numel(zs), size(grid_xy, 2), numel(planes));
    s.beam_off();
    s.log('ScanImage depth sweep: %d planes x %d Sutter steps x %d frames.', ...
        numel(planes), numel(zs), c.n_frames);
    for k = 1:numel(planes)
        s.hw.si.focus_at(planes(k));
        for i = 1:numel(zs)
            s.hw.stage.move(zs(i));
            if i == 1, s.wait(c.first_settle_s); else, s.wait(c.settle_s); end
            f = s.grab_signal(c.n_frames);
            m = conv2(f, box, 'same');
            vals(i, :, k) = m(lin);
            s.frame(f, sprintf('plane %g, Sutter %+g um', planes(k), zs(i)));
            s.progress(((k - 1) * numel(zs) + i) / (numel(planes) * numel(zs)), ...
                'plane %d/%d, Sutter %+g um', k, numel(planes), zs(i));
        end
        s.hw.stage.to_reference();
        s.hw.si.stop_focus();
    end
    res = struct('vals', vals, 'grid_xy', grid_xy, 'planes', planes, 'sutter_um', zs, ...
        'n_frames', c.n_frames);
    res.summary = sprintf('Swept %d planes x %d depths over a %dx%d grid.', numel(planes), ...
        numel(zs), n, n);
end
