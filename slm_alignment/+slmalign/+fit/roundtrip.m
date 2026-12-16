function r = roundtrip(CoC, si_size, planes, n, seed)
%ROUNDTRIP How well the saved CoC maps ScanImage -> SLM -> ScanImage.
%   r = slmalign.fit.roundtrip(CoC, si_size, planes, n, seed)
%
%   Random SI points across the frame and the optotune range go out to the SLM and
%   back, two ways (the old figure 12):
%     four_step  function_SItoSLM then function_SLMtoSI -- through the camera, what
%                the holo listener actually uses
%     one_step   SItoSLM then SLMtoSI directly
%   Errors are in SI pixels (xy) and optotune units (z).
    if nargin < 4 || isempty(n), n = 10000; end
    if nargin < 5 || isempty(seed), seed = 3; end
    s = RandStream('mt19937ar', 'Seed', seed);
    test = [round((si_size(1) - 1) * rand(s, n, 1)), round((si_size(2) - 1) * rand(s, n, 1)), ...
            round(min(planes) + (max(planes) - min(planes)) * rand(s, n, 1))];

    back4 = function_SLMtoSI(function_SItoSLM(test, CoC), CoC);
    back1 = slmalign.fit.eval3d(CoC.SLMtoSI, slmalign.fit.eval3d(CoC.SItoSLM, test));
    r = struct();
    r.test = test;
    r.four_step_xy = sqrt(sum((back4(:, 1:2) - test(:, 1:2)).^2, 2));
    r.four_step_z = abs(back4(:, 3) - test(:, 3));
    r.one_step_xy = sqrt(sum((back1(:, 1:2) - test(:, 1:2)).^2, 2));
    r.one_step_z = abs(back1(:, 3) - test(:, 3));
    r.summary = sprintf(['Round trip SI->SLM->SI over %d random points: through the camera ' ...
        '(what the listener uses) %.2f SI px xy, %.2f optotune z; direct %.2f px, %.2f z (means).'], ...
        n, mean(r.four_step_xy, 'omitnan'), mean(r.four_step_z, 'omitnan'), ...
        mean(r.one_step_xy, 'omitnan'), mean(r.one_step_z, 'omitnan'));
end
