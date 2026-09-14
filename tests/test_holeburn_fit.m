function test_holeburn_fit()
%TEST_HOLEBURN_FIT Detect a synthetic burn, fit it, and prove the fix works.
%   Run from the repo root (no hardware, no images needed):
%       matlab -batch "addpath(genpath(pwd)); test_holeburn_fit"
%   Errors on the first failure; prints PASS on success.
%
%   THE CLAIM THIS TEST EXISTS TO CHECK. The adjustment to write is not "minus
%   the residual". Because the delivery mapping has a scale in it, the correct
%   inversion is scale = 1/s and offset = -t/s. On a rig with s = 1 the two are
%   indistinguishable, so a sign or inversion error here would pass every casual
%   check and then drift as soon as the scale moved off unity. So the test does
%   what the operator's verify pass does, in silico: fit the offsets, apply them
%   through the SAME arithmetic generate_holograms_new uses, and require the
%   residual to collapse.
%
%   It also pins the axis convention. commanded is [row col] = [ScanImage Y,
%   ScanImage X], xoffset goes to column 1 and yoffset to column 2, matching a
%   holoRequest's [y x z] targets. The simulated truth here is deliberately
%   ASYMMETRIC (different offset per axis) so a transposition cannot pass.
%
%   See also: detect_holeburns, fit_holeburn_offsets, apply_holo_adjustments

    root = fileparts(fileparts(mfilename('fullpath')));
    p = strsplit(genpath(root), pathsep);
    p = p(~cellfun(@isempty, p));
    % Skip dot-directories BELOW root (.git, nested .claude worktrees, which
    % hold stale copies that would shadow the real files) -- but judge them
    % RELATIVE to root, so a root that itself sits under a dot-directory is not
    % refused outright. That is the case whenever this runs from a worktree.
    rel = cellfun(@(x) x(min(numel(root)+1, numel(x)+1):end), p, 'UniformOutput', false);
    p = p(~contains(rel, [filesep '.']));
    addpath(strjoin(p, pathsep));

    rng(7);

    SZ = 512;
    C  = [256 256];          % the pivot everything is defined about
    S_TRUE = 1.018;          % delivery is 1.8% too big
    T_TRUE = [-13.2, 11.4];  % [row col] -- deliberately different per axis

    % ---- a 6x6 commanded grid, inset from the edge ------------------------
    lo = 70; hi = 442; n = 6;
    v = linspace(lo, hi, n);
    [gc, gr] = meshgrid(v, v);
    commanded = [gr(:), gc(:)];          % [row col]

    % ---- where the light actually lands -----------------------------------
    land = S_TRUE .* (commanded - C) + C + T_TRUE;

    [base, post] = local_scene(SZ, land);

    % ---- detect ------------------------------------------------------------
    [measured, found] = detect_holeburns(base, post, commanded);
    assert(sum(found) >= 34, 'only detected %d of 36 holes', sum(found));

    err = sqrt(sum((measured(found,:) - land(found,:)).^2, 2));
    assert(max(err) < 1.5, ...
        'detection is off by up to %.2f px from the simulated truth', max(err));

    % ---- fit ---------------------------------------------------------------
    fit = fit_holeburn_offsets(commanded, measured, found, 'ScaleCenter', C);
    assert(fit.ok, 'fit refused: %s', fit.why);

    assert(abs(fit.s - S_TRUE) < 5e-4, ...
        'recovered s %.5f, expected %.5f', fit.s, S_TRUE);
    assert(norm(fit.t - T_TRUE) < 0.5, ...
        'recovered t %s, expected %s', mat2str(fit.t, 4), mat2str(T_TRUE));

    % The inversion: scale = 1/s, offset = -t/s. Checked as VALUES, so a lazy
    % "offset = -t" cannot pass -- at s = 1.018 the two differ by ~0.2 px, which
    % is small but systematically wrong and grows with the scale error.
    assert(abs(fit.scale - 1/S_TRUE) < 1e-4, ...
        'scale should be 1/s = %.5f, got %.5f', 1/S_TRUE, fit.scale);
    expect_off = -T_TRUE / S_TRUE;
    assert(abs(fit.xoffset - expect_off(1)) < 0.5, ...
        'xoffset should be %.3f (row axis), got %.3f', expect_off(1), fit.xoffset);
    assert(abs(fit.yoffset - expect_off(2)) < 0.5, ...
        'yoffset should be %.3f (col axis), got %.3f', expect_off(2), fit.yoffset);

    % A transposed answer must NOT pass: the two offsets differ enough that
    % swapping them is a >20 px error.
    assert(abs(fit.xoffset - expect_off(2)) > 5, ...
        'the test grid is too symmetric to catch a row/col transposition');

    assert(fit.rms_before_px > 5, ...
        'the simulated misalignment should be obvious, rms_before was %.2f', ...
        fit.rms_before_px);
    assert(fit.rms_after_px < 1.0, ...
        'a translation+scale model should describe this exactly, rms_after %.2f', ...
        fit.rms_after_px);
    assert(abs(fit.rotation_deg) < 0.2, ...
        'no rotation was simulated but %.3f deg was reported', fit.rotation_deg);

    % ---- the verify pass, in silico ----------------------------------------
    % Rewrite the targets exactly as generate_holograms_new does, then deliver
    % them through the same physical mapping. This is the acceptance test the
    % operator runs on the rig, and it is the only thing that actually proves
    % the sign and the inversion.
    q2 = local_apply(commanded, fit.xoffset, fit.yoffset, fit.scale, C);
    land2 = S_TRUE .* (q2 - C) + C + T_TRUE;
    verify_rms = sqrt(mean(sum((land2 - commanded).^2, 2)));
    % 0.1 px, not 0: the adjustment is fitted from sub-pixel centroids of noisy
    % spots, so it inherits their scatter. Measured at ~0.02 px here, which is
    % two orders below the misalignment being corrected and far below the ~5 px
    % the naive inversion leaves behind (checked next) -- so this bound
    % discriminates between a right and a wrong answer without pretending the
    % fit is exact.
    assert(verify_rms < 0.1, ...
        ['applying the fitted adjustment should put the light where it was ' ...
         'asked for, but the residual is %.3f px'], verify_rms);

    % ---- and a wrong answer must fail that same check -----------------------
    % "offset = -t, scale = 1" is the plausible mistake. It must not pass.
    q3 = local_apply(commanded, -T_TRUE(1), -T_TRUE(2), 1, C);
    land3 = S_TRUE .* (q3 - C) + C + T_TRUE;
    naive_rms = sqrt(mean(sum((land3 - commanded).^2, 2)));
    assert(naive_rms > 10 * verify_rms && naive_rms > 1, ...
        ['the naive inversion happens to work on this test case, so the test ' ...
         'does not discriminate (rms %.3f)'], naive_rms);

    % ---- A Z STACK: the holes are in ONE plane, the rest are blank ---------
    % This is why a stack is worth commanding at all. The burn is judged on a
    % focal plane, and the plane may simply be wrong; a dense stack means the
    % holes are somewhere in it. detect_holeburns takes the difference PLANE BY
    % PLANE and keeps the maximum, so whichever plane saw them wins. Averaging
    % the stack first would dilute a small local intensity drop by every
    % out-of-focus plane -- here, by four of five.
    NP = 5;
    IN_FOCUS = 4;
    base_st = zeros(SZ, SZ, NP);
    post_st = zeros(SZ, SZ, NP);
    for s = 1:NP
        if s == IN_FOCUS
            [b, p_] = local_scene(SZ, land);
        else
            [b, p_] = local_scene(SZ, zeros(0, 2));   % no holes in this plane
        end
        base_st(:,:,s) = b;
        post_st(:,:,s) = p_;
    end

    [m_st, f_st, d_st] = detect_holeburns(base_st, post_st, commanded);
    assert(sum(f_st) >= 34, ...
        'a stack with the holes in plane %d should still find them, found %d', ...
        IN_FOCUS, sum(f_st));
    err_st = sqrt(sum((m_st(f_st,:) - land(f_st,:)).^2, 2));
    assert(max(err_st) < 1.5, ...
        'stack detection is off by up to %.2f px', max(err_st));
    planes = [d_st(f_st).plane];
    assert(median(planes) == IN_FOCUS, ...
        ['the reported plane should be the one the holes are in (%d), median was ' ...
         '%g -- that number is how a tilted slide or a bad focus shows itself'], ...
        IN_FOCUS, median(planes));

    fit_st = fit_holeburn_offsets(commanded, m_st, f_st, 'ScaleCenter', C);
    assert(fit_st.ok && abs(fit_st.s - S_TRUE) < 1e-3, ...
        'the fit from a stack should match the 2-D one (s %.5f)', fit_st.s);

    % ---- HOLES THAT REALLY MISS MUST NOT MOVE THE ANSWER --------------------
    % Some holes always land badly: a dust grain, a half-burned hole, a centroid
    % dragged onto a neighbouring blemish. They are DETECTED -- they look like
    % holes -- they are just in the wrong place, so nothing upstream filters
    % them. Least squares has no defence: one hole 40 px out moves the answer by
    % 40/N px, and that error is then written and steers every future beam.
    %
    % The fit is median-based for this reason, so here four of 36 holes are
    % displaced hard and the answer must not move.
    BADPOS = [5 11 19 28];
    m_out = measured;
    m_out(BADPOS, :) = m_out(BADPOS, :) + repmat([38, -45], numel(BADPOS), 1);

    fit_o = fit_holeburn_offsets(commanded, m_out, found, 'ScaleCenter', C);
    assert(fit_o.ok, 'fit refused with outliers present: %s', fit_o.why);
    assert(abs(fit_o.s - S_TRUE) < 1e-3, ...
        'four bad holes moved the scale to %.5f (truth %.5f)', fit_o.s, S_TRUE);
    assert(norm(fit_o.t - T_TRUE) < 1.0, ...
        'four bad holes moved the translation to %s (truth %s)', ...
        mat2str(fit_o.t, 4), mat2str(T_TRUE, 4));

    % The same data through least squares, to show the test discriminates -- this
    % is what the fit used to do, and it is wrong by pixels, not hundredths.
    ls = local_ls(commanded(found,:), m_out(found,:), C);
    assert(norm(ls - T_TRUE) > 2, ...
        ['least squares survives this data (t %s), so the test does not ' ...
         'discriminate -- make the outliers worse'], mat2str(ls, 4));
    assert(norm(fit_o.t - T_TRUE) < 0.2 * norm(ls - T_TRUE), ...
        'the median fit (%.2f px off) is not clearly better than least squares (%.2f px off)', ...
        norm(fit_o.t - T_TRUE), norm(ls - T_TRUE));

    % The bad holes must also be VISIBLY dropped rather than quietly averaged in:
    % n_used below n_detected is what tells the operator some holes landed
    % nowhere near the others.
    assert(fit_o.n_used <= fit_o.n_detected - numel(BADPOS), ...
        'the outliers were kept: %d used of %d detected', ...
        fit_o.n_used, fit_o.n_detected);

    % And the reported error: the median barely moves while the rms jumps. The
    % before-fit numbers are the honest place to see this, since nothing trims
    % them -- which is the point of reporting both. Measured here: rms 17.8 ->
    % 22.0, median 17.65 -> 18.17. The median does move a little, and should --
    % four of 34 values shifting does move a rank -- so the claim is the ratio,
    % not immunity.
    d_med = fit_o.med_before_px - fit.med_before_px;
    d_rms = fit_o.rms_before_px - fit.rms_before_px;
    assert(d_rms > 3, ...
        ['the rms should visibly react to four bad holes (%.2f -> %.2f), or ' ...
         'reporting both numbers tells the operator nothing'], ...
        fit.rms_before_px, fit_o.rms_before_px);
    assert(d_med < 0.25 * d_rms, ...
        ['the median should barely react (moved %.2f px against the rms %.2f px), ' ...
         'otherwise it is no more robust than the rms it sits next to'], ...
        d_med, d_rms);

    % ---- A BRIGHT ARTEFACT MUST BE REFUSED ---------------------------------
    % A hole is darker. That sounds too obvious to test, but the detector works
    % on a difference-of-Gaussians, and the DoG of a spot that got BRIGHTER has
    % a positive RING around it. The ring is a genuine local maximum, it is not
    % marginal -- measured at z = 6 to 8 here, well clear of the 2.5 threshold
    % and more convincing-looking than a real but faint hole -- and its centroid
    % sits about 7 px off to one side. So the failure is not "an artefact is
    % counted": it is "an artefact is counted AT THE WRONG PLACE", which feeds a
    % 7 px lie into a fit whose whole job is to measure a shift of that order.
    %
    % Bright specks are not hypothetical on this rig: debris, a bead, or a patch
    % that simply photoactivated rather than bleached.
    BAD = [3 9 14 22 30 33];
    is_bad = false(size(commanded, 1), 1);
    is_bad(BAD) = true;

    [b_a, p_a] = local_scene(SZ, land(~is_bad, :), land(is_bad, :));
    [m_a, f_a, d_a] = detect_holeburns(b_a, p_a, commanded);

    assert(~any(f_a(is_bad)), ...
        'a spot that got BRIGHTER was accepted as a burned hole (targets %s)', ...
        mat2str(find(f_a & is_bad)'));
    assert(sum(f_a(~is_bad)) >= 28, ...
        ['rejecting bright artefacts must not cost the real holes: only %d of ' ...
         '30 survived'], sum(f_a(~is_bad)));
    assert(all(contains({d_a(is_bad).rejected}, 'darker')), ...
        'the rejection reason should name the test that failed: %s', ...
        strjoin({d_a(is_bad).rejected}, ' | '));
    % The surviving holes must also still be located properly: a darkness test
    % that quietly dragged the centroids would be worse than no test.
    keep = f_a & ~is_bad;
    err_a = sqrt(sum((m_a(keep,:) - land(keep,:)).^2, 2));
    assert(max(err_a) < 1.5, ...
        'the real holes moved by up to %.2f px once artefacts were present', ...
        max(err_a));

    % And prove this test discriminates, without needing anyone to revert the
    % code: with the darkness gate opened, every artefact IS accepted, each ~7 px
    % from the truth. That is the bug, reproduced on demand.
    [m_n, f_n] = detect_holeburns(b_a, p_a, commanded, 'MinDrop', -inf);
    assert(all(f_n(is_bad)), ...
        ['with MinDrop disabled the artefacts should sail through -- if they no ' ...
         'longer do, this test has stopped testing anything']);
    off = sqrt(sum((m_n(is_bad,:) - land(is_bad,:)).^2, 2));
    assert(min(off) > 3, ...
        ['the artefacts should be mislocalised onto the DoG ring (min %.1f px) ' ...
         '-- otherwise accepting them would be harmless'], min(off));

    % ---- refusal when too little was detected -------------------------------
    few = found; few(4:end) = false;
    bad = fit_holeburn_offsets(commanded, measured, few, 'ScaleCenter', C);
    assert(~bad.ok, 'a 3-of-36 detection must be refused');
    assert(contains(bad.why, 'detected'), 'refusal should explain: %s', bad.why);

    fprintf('PASS test_holeburn_fit  (s %.4f, t %s, verify rms %.4f px, naive %.2f px)\n', ...
        fit.s, mat2str(fit.t, 4), verify_rms, naive_rms);
end

% -------------------------------------------------------------------------
function q = local_apply(q, xoffset, yoffset, scale, c)
%LOCAL_APPLY generate_holograms_new's target rewrite, verbatim in shape.
    q(:,1) = scale * (q(:,1) - c(1)) + c(1) + xoffset;
    q(:,2) = scale * (q(:,2) - c(2)) + c(2) + yoffset;
end

function t = local_ls(q, m, c)
%LOCAL_LS The least-squares fit this function used to use, kept as a foil.
%   Only used by the test, to show what the median estimator is protecting
%   against rather than asserting it in the abstract.
    u = q - c; v = m - c;
    N = size(q, 1);
    A = [u(:,1), ones(N,1), zeros(N,1)
         u(:,2), zeros(N,1), ones(N,1)];
    x = A \ [v(:,1); v(:,2)];
    t = [x(2), x(3)];
end

function [base, post] = local_scene(sz, land, bright)
%LOCAL_SCENE A fluorescent slide before and after burning holes at LAND.
%   Pass an empty LAND for a plane with no holes in it, and optionally BRIGHT --
%   positions that got BRIGHTER rather than darker, which is what debris, a bead
%   or a photoactivated patch looks like, and which must not be read as a hole.
%   Uneven illumination and shot-ish noise, because a detector that only works
%   on a flat field is not one worth testing.
    if nargin < 3, bright = zeros(0, 2); end
    [xx, yy] = meshgrid(1:sz, 1:sz);
    illum = 800 + 180 * exp(-((xx - 180).^2 + (yy - 300).^2) / (2 * 260^2));
    base = illum + 12 * randn(sz);

    post = illum;
    sigma = 2.2;
    depth = 260;            % how much fluorescence a hole removes
    for i = 1:size(land, 1)
        r0 = land(i,1); c0 = land(i,2);
        post = post - depth * exp(-((yy - r0).^2 + (xx - c0).^2) / (2 * sigma^2));
    end
    for i = 1:size(bright, 1)
        r0 = bright(i,1); c0 = bright(i,2);
        post = post + 300 * exp(-((yy - r0).^2 + (xx - c0).^2) / (2 * sigma^2));
    end
    post = post + 12 * randn(sz);
end
