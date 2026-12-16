function res = background(s)
%BACKGROUND Camera frames with every laser dark, to subtract from everything after.
    s.beam_off();
    s.stop_scanimage();     % ScanImage's own fluorescence must not be in the background
    n = s.cfg.background.n_frames;
    frames = double(s.hw.camera.grab(n));
    res = struct();
    res.frame = mean(frames, 3);
    res.mean = mean(frames(:));
    res.std = std(frames(:));
    res.n_frames = n;
    res.threshold = res.mean + 3 * res.std;
    res.size = size(res.frame);
    s.frame(res.frame, 'background');
    res.summary = sprintf('Background %.2f +/- %.2f counts over %d frames (%d x %d px).', ...
        res.mean, res.std, n, res.size(1), res.size(2));
    if s.plots, slmalign.plot.image(s.axes_for('background', 1), res.frame, 'Background'); end
end
