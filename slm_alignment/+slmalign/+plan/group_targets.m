function [groups, plane_z] = group_targets(xyz, c, seed)
%GROUP_TARGETS Multi-target holograms for the fine pass (old create_multiholograms).
%   [groups, plane_z] = slmalign.plan.group_targets(xyz, cfg.fine, seed)
%
%   xyz is 3 x n (camera row, col, coarse depth). Targets that peaked at the same
%   coarse depth are one "plane"; within a plane, random sets of group_size are
%   accepted when no two are closer than min_sep_px. After max_iter failed draws
%   the size halves (not below min_size) once; after another max_iter the plane
%   is done and its leftover targets are not measured.
%
%   groups{p}{h} are indices into xyz; plane_z(p) is the plane's coarse depth.
    s = RandStream('mt19937ar', 'Seed', seed);
    plane_z = unique(xyz(3, isfinite(xyz(3, :))));
    groups = cell(1, numel(plane_z));
    for p = 1:numel(plane_z)
        members = find(xyz(3, :) == plane_z(p));
        d = squareform_dist(xyz(1:2, members)');
        left = 1:numel(members);
        sz = c.group_size;
        shrunk = false;
        it = 0;
        g = {};
        while ~isempty(left)
            it = it + 1;
            last = numel(left) <= sz;
            if last
                pick = 1:numel(left);
            else
                pick = randperm(s, numel(left), sz);
            end
            sub = d(left(pick), left(pick));
            if ~any(sub(:) < c.min_sep_px)
                g{end+1} = members(left(pick)); %#ok<AGROW>
                left(pick) = [];
                it = 0;
                continue
            end
            if last
                break
            end
            if it > c.max_iter
                if shrunk, break; end
                sz = max(round(sz / 2), c.min_size);
                shrunk = true;
                it = 0;
            end
        end
        groups{p} = g;
    end
end

function d = squareform_dist(p)
    d = sqrt((p(:, 1) - p(:, 1)').^2 + (p(:, 2) - p(:, 2)').^2);
    d(1:size(d, 1) + 1:end) = NaN;   % a target is not too close to itself
end
