function si_depth(ax, res)
%SI_DEPTH ScanImage plane depths in camera space, the fit error, and the SI field.
    v = res.valid;
    p = res.cam_xyz;
    scatter3(ax(1), p(2, v), p(1, v), p(3, v), 6, res.opt_z(v), 'filled');
    xlabel(ax(1), 'camera col'); ylabel(ax(1), 'camera row'); zlabel(ax(1), 'depth (um)');
    title(ax(1), 'Peak depth of each optotune plane');
    c = colorbar(ax(1)); c.Label.String = 'optotune plane';
    set(ax(1), 'YDir', 'reverse');

    in2 = [p(1:2, :); res.opt_z'];
    e = polyvaln(res.OptZToCam, in2(:, v)') - p(3, v)';
    histogram(ax(2), e, 40);
    xlabel(ax(2), 'OptZToCam error (um)'); ylabel(ax(2), 'grid points');
    title(ax(2), sprintf('Depth fit: %.2f um mean |err| (held out)', res.err.opto_to_cam_mean_um));

    g = res.grid_xy;
    scatter(ax(3), g(2, :), g(1, :), 18, res.in_fov, 'filled');
    set(ax(3), 'YDir', 'reverse'); axis(ax(3), 'image');
    xlabel(ax(3), 'camera col'); ylabel(ax(3), 'camera row');
    title(ax(3), 'ScanImage field: fraction of planes seen');
    colorbar(ax(3)); clim(ax(3), [0 1]);
end
