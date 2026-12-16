function r = rms_report(pred, truth, scale_xy)
%RMS_REPORT Per-axis and 3D error of a prediction, for the stage summaries.
%   r = slmalign.fit.rms_report(pred, truth)            % n x 3 each
%   r = slmalign.fit.rms_report(pred, truth, px_per_um) % adds _um for x and y
%
%   mean3d/max3d are the mean/max Euclidean error, the number the old scripts
%   printed as "the RMS error". x/y/z are mean absolute errors per axis.
    e = pred - truth;
    d = sqrt(sum(e.^2, 2));
    r = struct('n', size(e, 1), 'mean3d', mean(d, 'omitnan'), 'max3d', max(d), ...
        'x', mean(abs(e(:, 1)), 'omitnan'), 'y', mean(abs(e(:, 2)), 'omitnan'), ...
        'z', mean(abs(e(:, 3)), 'omitnan'), 'x_max', max(abs(e(:, 1))), ...
        'y_max', max(abs(e(:, 2))), 'z_max', max(abs(e(:, 3))));
    if nargin >= 3 && ~isempty(scale_xy)
        r.x_um = r.x / scale_xy;
        r.y_um = r.y / scale_xy;
    end
end
