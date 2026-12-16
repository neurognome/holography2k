function burn_plan(ax, res)
%BURN_PLAN The ScanImage field, the hole grid, and burn power per hole.
    T = res.holes;
    k = ~T.skip;
    plot(ax(1), res.fov.col([1:end 1]), res.fov.row([1:end 1]), 'k-', 'LineWidth', 1);
    hold(ax(1), 'on');
    scatter(ax(1), T.cam_col(k), T.cam_row(k), 14, T.plane(k), 'filled');
    plot(ax(1), T.cam_col(~k), T.cam_row(~k), 'x', 'Color', [0.85 0.3 0.1]);
    hold(ax(1), 'off');
    set(ax(1), 'YDir', 'reverse'); axis(ax(1), 'image');
    xlabel(ax(1), 'camera col'); ylabel(ax(1), 'camera row');
    title(ax(1), sprintf('%d holes (x = skipped)', nnz(k)));
    cb = colorbar(ax(1)); cb.Label.String = 'plane';
    scatter3(ax(2), T.slm(k, 1), T.slm(k, 2), T.slm(k, 3), 14, T.power_mW(k), 'filled');
    xlabel(ax(2), 'SLM x'); ylabel(ax(2), 'SLM y'); zlabel(ax(2), 'SLM z');
    title(ax(2), 'Burn power (mW)');
    colorbar(ax(2));
end
