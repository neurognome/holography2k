function slm_camera(ax, res)
%SLM_CAMERA Measured spot positions, held-out error, and the power fit.
    u = res.used;
    c = res.cam;
    scatter3(ax(1), c(u, 2), c(u, 1), c(u, 3), 10, res.value(u), 'filled');
    set(ax(1), 'YDir', 'reverse');
    xlabel(ax(1), 'camera col'); ylabel(ax(1), 'camera row'); zlabel(ax(1), 'depth (um)');
    title(ax(1), sprintf('%d spots (colour = peak)', nnz(u)));
    colorbar(ax(1));

    t = res.test;
    pred = slmalign.fit.eval3d(res.SLMtoCam, res.slm(t, :));
    e = sqrt(sum((pred - c(t, :)).^2, 2));
    scatter(ax(2), c(t, 2), c(t, 1), 20, e, 'filled');
    set(ax(2), 'YDir', 'reverse'); axis(ax(2), 'image');
    xlabel(ax(2), 'camera col'); ylabel(ax(2), 'camera row');
    title(ax(2), sprintf('Held-out SLM->camera error: %.2f px mean', res.err.slm_to_cam.mean3d));
    cb = colorbar(ax(2)); cb.Label.String = '3D error (px / um)';

    s = res.slm(u, :);
    scatter3(ax(3), s(:, 1), s(:, 2), s(:, 3), 10, polyvaln(res.SLMtoPower, s), 'filled');
    xlabel(ax(3), 'SLM x'); ylabel(ax(3), 'SLM y'); zlabel(ax(3), 'SLM z');
    title(ax(3), sprintf('SLMtoPower (%.1f%% mean err)', 100 * res.err.power_mean));
    colorbar(ax(3));
end
