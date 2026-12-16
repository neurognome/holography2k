function probes(ax, res)
%PROBES Probe holograms in SLM space.
    s = res.slm;
    scatter3(ax(1), s(1, :), s(2, :), s(3, :), 12, s(3, :), 'filled');
    xlabel(ax(1), 'SLM x'); ylabel(ax(1), 'SLM y'); zlabel(ax(1), 'SLM z');
    title(ax(1), sprintf('%d probe holograms', res.n));
   
    grid(ax(1), 'on');
end
