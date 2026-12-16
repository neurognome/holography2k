function plan = superfine_targets(fit, c, slm_cfg, seed)
%SUPERFINE_TARGETS Dense, well-separated multi-target holograms (old superfine).
%   plan = slmalign.plan.superfine_targets(fit_fine, cfg.superfine, cfg.slm, seed)
%
%   Uses the fine-pass fits to choose targets whose camera position is already
%   predictable: n_sim candidates uniform over the measured camera volume, mapped
%   to the SLM with camToSLM and back with SLMtoCam, dropped if off the SLM;
%   k-means on predicted depth gives `planes` depth groups; each group gets
%   holos_per_plane holograms of targets_per_holo targets, no two closer than
%   min_sep_px in predicted camera ROW/COL, no candidate used twice.
%
%   FIXED: the old spacing check computed distances on expectBas(holo_idxs, :) --
%   rows of the WHOLE candidate list, not of this plane's -- so it tested
%   unrelated points and the separation was never enforced: targets of one
%   hologram could share an analysis box. Enforcing it the old way (draw 20 at
%   random, reject the set if any pair is close) almost never succeeds -- 20
%   random targets in the field have ~9 close pairs on average -- so each set is
%   built greedily instead: random candidates, each accepted only if it is far
%   enough from those already chosen. Spacing is in camera xy, because what it
%   protects is the xy analysis box (the old check also counted depth in um).
%   A set that cannot reach targets_per_holo is kept if it has at least half.
%
%   plan.groups{p}{h}  indices into plan.slm / plan.expect
%   plan.slm           n x 4 (x y z 1), z rounded to 4 decimals for the compile
%   plan.expect        n x 3 predicted camera (row col depth)
%   plan.plane_z       mean predicted depth of each plane group
    s = RandStream('mt19937ar', 'Seed', seed);
    cam = fit.cam(fit.used, :);
    lo = min(cam, [], 1); hi = max(cam, [], 1);
    cand = round(lo + (hi - lo) .* rand(s, c.n_sim, 3));
    slm = slmalign.fit.eval3d(fit.camToSLM, cand);
    expect = slmalign.fit.eval3d(fit.SLMtoCam, slm);
    on = slm(:, 1) >= 0 & slm(:, 1) <= 1 & slm(:, 2) >= 0 & slm(:, 2) <= 1 & ...
         slm(:, 3) >= slm_cfg.z_range(1) - 0.02 & slm(:, 3) <= slm_cfg.z_range(2) + 0.02;
    slm = slm(on, :);
    expect = expect(on, :);
    slm(:, 3) = round(slm(:, 3), 4);
    slm(:, 4) = 1;

    km = kmeans(expect(:, 3), c.planes, 'Options', statset('Streams', s), 'Replicates', 3);
    used = false(size(slm, 1), 1);
    groups = cell(1, c.planes);
    plane_z = nan(1, c.planes);
    shortfall = 0;
    min_keep = max(3, ceil(c.targets_per_holo / 2));
    for p = 1:c.planes
        g = {};
        while numel(g) < c.holos_per_plane
            pool = find(km == p & ~used);
            pool = pool(randperm(s, numel(pool)));
            pick = zeros(1, 0);
            for k = 1:min(numel(pool), c.max_iter)
                cand = pool(k);
                if ~isempty(pick)
                    d = sqrt(sum((expect(pick, 1:2) - expect(cand, 1:2)).^2, 2));
                    if any(d < c.min_sep_px), continue; end
                end
                pick(end+1) = cand; %#ok<AGROW>
                if numel(pick) == c.targets_per_holo, break; end
            end
            if numel(pick) < min_keep
                break
            end
            g{end+1} = pick; %#ok<AGROW>
            used(pick) = true;
        end
        shortfall = shortfall + (c.holos_per_plane - numel(g));
        groups{p} = g;
        if ~isempty(g)
            plane_z(p) = mean(expect([g{:}], 3));
        end
    end
    keep = ~cellfun(@isempty, groups);
    plan = struct('groups', {groups(keep)}, 'slm', slm, 'expect', expect, ...
        'plane_z', plane_z(keep), 'shortfall', shortfall, 'n_candidates', size(slm, 1));
end
