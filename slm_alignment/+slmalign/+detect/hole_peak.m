function [row, col, z] = hole_peak(before, after, mask, cfg)
%HOLE_PEAK Where did a hole appear between two images, and how sure are we.
%   [row, col, z] = slmalign.detect.hole_peak(before, after, mask, cfg)
%
%   The old process_holeburns_claude detector, per image pair:
%     1. difference before - after, each lightly blurred (fine_gauss): a hole is
%        where the slide got DARKER, so it is bright here
%     2. difference of Gaussians (dog_sigma) to keep spot-sized features and
%        drop slow illumination drift
%     3. inside mask, the peak; z = (peak - mean) / std over the mask
%   (row, col) is the spot centre of the masked DoG image.
    h = cfg.holes;
    d = imgaussfilt(double(before), h.fine_gauss) - imgaussfilt(double(after), h.fine_gauss);
    dog = imgaussfilt(d, h.dog_sigma(1)) - imgaussfilt(d, h.dog_sigma(2));
    v = dog(mask);
    if isempty(v)
        row = NaN; col = NaN; z = -Inf;
        return
    end
    sd = std(v);
    z = (max(v) - mean(v)) / (sd + eps);
    m = dog;
    m(~mask) = min(v);
    [row, col] = slmalign.detect.spot_center(m);
end
