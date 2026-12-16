function [row, col] = spot_center(img)
%SPOT_CENTER Brightest point after a 1-px Gaussian blur (old function_findcenter).
%   [row, col] = slmalign.detect.spot_center(img)
%
%   row is the old code's "x", col its "y". NaNs are treated as darkest rather
%   than allowed to spread through the blur.
    img = double(img);
    if any(isnan(img(:)))
        lo = min(img(:), [], 'omitnan');
        if isempty(lo) || isnan(lo), lo = 0; end
        img(isnan(img)) = lo;
    end
    h = imgaussfilt(img, 1);
    [~, col] = max(max(h, [], 1));
    [~, row] = max(h(:, col));
end
