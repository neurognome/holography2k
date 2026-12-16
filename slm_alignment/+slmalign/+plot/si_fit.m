function si_fit(ax, res)
%SI_FIT Round-trip error SI -> SLM -> SI, through the camera and direct.
    rt = res.roundtrip;
    top = max(prctile([rt.four_step_xy; rt.one_step_xy], 99.5), 0.5);
    e = linspace(0, top, 40);
    histogram(ax(1), min(rt.four_step_xy, top), e); hold(ax(1), 'on');
    histogram(ax(1), min(rt.one_step_xy, top), e); hold(ax(1), 'off');
    legend(ax(1), {'through camera (used)', 'direct'});
    xlabel(ax(1), 'xy error (SI px)'); ylabel(ax(1), 'test points');
    title(ax(1), sprintf('Round trip xy: %.2f px mean', mean(rt.four_step_xy, 'omitnan')));
    scatter3(ax(2), rt.test(:, 2), rt.test(:, 1), rt.test(:, 3), 4, min(rt.four_step_xy, top), 'filled');
    set(ax(2), 'YDir', 'reverse');
    xlabel(ax(2), 'SI col'); ylabel(ax(2), 'SI row'); zlabel(ax(2), 'optotune plane');
    title(ax(2), 'Round-trip xy error across the volume');
    colorbar(ax(2));
end
