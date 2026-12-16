function c = compare_coc(a, b, si_size, planes, n)
%COMPARE_COC How differently two calibrations would place the same ScanImage targets.
%   c = slmalign.io.compare_coc(CoC_new, CoC_old, si_size, planes)
%
%   Random ScanImage points across the frame and the optotune range go through
%   function_SItoSLM with each CoC -- exactly what the holo listener does with a
%   clicked cell. The two SLM targets are then put through ONE common SLMtoCam
%   (b's), so the difference is in camera pixels and um of depth: how far apart
%   the two calibrations would actually put the spot.
    if nargin < 5, n = 5000; end
    r = RandStream('mt19937ar', 'Seed', 5);
    test = [1 + (si_size(1) - 1) * rand(r, n, 1), 1 + (si_size(2) - 1) * rand(r, n, 1), ...
            min(planes) + (max(planes) - min(planes)) * rand(r, n, 1)];
    sa = function_SItoSLM(test, a);
    sb = function_SItoSLM(test, b);
    ca = slmalign.fit.eval3d(b.SLMtoCam, sa(:, 1:3));
    cb = slmalign.fit.eval3d(b.SLMtoCam, sb(:, 1:3));
    c = struct();
    c.xy_px = hypot(ca(:, 1) - cb(:, 1), ca(:, 2) - cb(:, 2));
    c.z_um = abs(ca(:, 3) - cb(:, 3));
    c.power = abs(sa(:, 4) - sb(:, 4));
    c.summary = sprintf(['Over %d ScanImage targets the two calibrations place the spot ' ...
        '%.2f px apart in xy (95%%: %.2f, max %.2f) and %.2f um in depth (95%%: %.2f); ' ...
        'power factor differs by %.3f on average.'], n, mean(c.xy_px), prctile(c.xy_px, 95), ...
        max(c.xy_px), mean(c.z_um), prctile(c.z_um, 95), mean(c.power));
end
