function holes(ax, res, T)
%HOLES Where the holes were found in ScanImage, and how strongly.
    d = res.detected;
    scatter(ax(1), res.si(d, 2), res.si(d, 1), 16, res.z(d), 'filled');
    set(ax(1), 'YDir', 'reverse'); axis(ax(1), 'image');
    xlim(ax(1), [1 res.si_size(2)]); ylim(ax(1), [1 res.si_size(1)]);
    xlabel(ax(1), 'SI col'); ylabel(ax(1), 'SI row');
    title(ax(1), sprintf('%d of %d holes found', nnz(d), nnz(~T.skip)));
    cb = colorbar(ax(1)); cb.Label.String = 'z-score';
    histogram(ax(2), res.z(~T.skip), 30);
    xlabel(ax(2), 'detection z-score'); ylabel(ax(2), 'holes');
    title(ax(2), 'Detection strength');
end
