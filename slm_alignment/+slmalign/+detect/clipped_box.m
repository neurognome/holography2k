function [rows, cols] = clipped_box(center, half, sz)
%CLIPPED_BOX Index ranges of a (2*half+1)^2 box around center, clipped to the image.
%   [rows, cols] = slmalign.detect.clipped_box([row col], half, size(img))
%
%   The old scripts clipped one edge at a time with ranges that went wrong when a
%   box touched both edges, or started from a non-integer centre. Empty when the
%   centre lies outside the image by more than half.
    r = round(center(1)); c = round(center(2));
    rows = max(1, r - half):min(sz(1), r + half);
    cols = max(1, c - half):min(sz(2), c + half);
end
