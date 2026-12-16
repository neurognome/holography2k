function [profile, row, col] = box_profile(stack, center, half)
%BOX_PROFILE Brightness of a spot through a Z stack, and where it is in xy.
%   [profile, row, col] = slmalign.detect.box_profile(stack, [row col], half)
%
%   stack is H x W x n_z. profile(k) is the maximum inside the box on plane k (the
%   old targ_stack); (row, col) is the spot centre of the box's max projection,
%   in WHOLE-IMAGE coordinates. The old superfine pass added the box origin
%   without the -1, putting every spot one pixel down and right.
    [rows, cols] = slmalign.detect.clipped_box(center, half, size(stack));
    if isempty(rows) || isempty(cols)
        profile = nan(size(stack, 3), 1);
        row = NaN; col = NaN;
        return
    end
    sub = double(stack(rows, cols, :));
    profile = squeeze(max(max(sub, [], 1), [], 2));
    profile = profile(:);
    [r, c] = slmalign.detect.spot_center(max(sub, [], 3));
    row = rows(1) + r - 1;
    col = cols(1) + c - 1;
end
