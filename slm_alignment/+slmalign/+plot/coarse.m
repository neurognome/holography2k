function coarse(ax, res)
%COARSE All probe spots on one image, and their coarse depths.
    imagesc(ax(1), res.overview); axis(ax(1), 'image');
    hold(ax(1), 'on');
    plot(ax(1), res.xy(2, :), res.xy(1, :), 'r+', 'MarkerSize', 5);
    hold(ax(1), 'off');
    title(ax(1), sprintf('%d probes (max over depth and probe)', size(res.xy, 2)));
    xlabel(ax(1), 'camera col'); ylabel(ax(1), 'camera row');
    histogram(ax(2), res.depth, [res.z_um - diff(res.z_um(1:2)) / 2, res.z_um(end) + diff(res.z_um(1:2)) / 2]);
    xlabel(ax(2), 'coarse depth (um)'); ylabel(ax(2), 'probes');
    title(ax(2), 'Coarse depth of each probe');
end
