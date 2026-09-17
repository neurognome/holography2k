function [img, n_used] = read_holeburn_tiff(file, chan_idx, n_chan, n_slices)
%READ_HOLEBURN_TIFF Average one channel's frames out of a ScanImage tiff.
%   img = READ_HOLEBURN_TIFF(file) averages every page.
%   img = READ_HOLEBURN_TIFF(file, chan_idx, n_chan) averages only the pages
%   belonging to channel chan_idx, given that n_chan channels are interleaved.
%
%   ScanImage writes channels INTERLEAVED, one page per channel per frame, so
%   with two channels saved the green frames are pages 1,3,5,... Averaging every
%   page would silently mix the two PMTs into one image -- and a hole burn is
%   measured as a small local intensity DROP, which is exactly the kind of signal
%   that a wrong average buries.
%
%   Uses imread rather than bigread3 or the ScanImage tiff reader on purpose:
%   this runs on whichever machine is doing the fit, and imread is always there.
%   A calibration is a handful of frames, so the speed does not matter.
%
%   Returns double, not the native integer type: everything downstream subtracts
%   two images, and unsigned subtraction saturating at zero would throw away
%   exactly the negative half of the difference.
%
%   With n_slices > 1 the result is rows x cols x n_slices -- one averaged image
%   per PLANE, not one average over the whole stack. Averaging a stack together
%   would bury the holes: a hole is a small local intensity drop present in only
%   the plane or two that were in focus, and the out-of-focus planes contribute
%   nothing but background. detect_holeburns max-projects the per-plane
%   DIFFERENCE instead, which is what makes a wrong focal plane survivable.
%
%   See also: detect_holeburns, fit_holeburn_offsets

    if nargin < 2 || isempty(chan_idx), chan_idx = 1; end
    if nargin < 3 || isempty(n_chan),   n_chan   = 1; end
    if nargin < 4 || isempty(n_slices), n_slices = 1; end

    assert(exist(file, 'file') == 2, 'read_holeburn_tiff:noFile', ...
        'No such tiff:\n  %s', file);
    assert(n_chan >= 1 && chan_idx >= 1 && chan_idx <= n_chan, ...
        'read_holeburn_tiff:channel', ...
        'chan_idx %d is not within 1..%d.', chan_idx, n_chan);

    info = imfinfo(file);
    n_pages = numel(info);
    pages = chan_idx:n_chan:n_pages;
    assert(~isempty(pages), 'read_holeburn_tiff:noPages', ...
        ['%s has %d page(s), so there is no page for channel %d of %d.\n' ...
         'Was more than one channel actually saved?'], file, n_pages, chan_idx, n_chan);

    % PAGE ORDER. ScanImage writes in acquisition order -- for each slice, each
    % frame, each channel -- so after taking every n_chan'th page the remaining
    % list is slice-major: frames_per_slice consecutive entries per plane. That
    % is why the frame count is derived rather than asked for: it is whatever
    % the operator's # Frames happens to be, and the prime preserves it.
    n_slices = max(1, round(n_slices));
    per_slice = floor(numel(pages) / n_slices);
    assert(per_slice >= 1, 'read_holeburn_tiff:slices', ...
        ['%s has %d page(s) for channel %d of %d, which is fewer than the %d ' ...
         'slice(s)\nexpected. Did the stack actually run?'], ...
        file, numel(pages), chan_idx, n_chan, n_slices);
    if per_slice * n_slices ~= numel(pages)
        warning('read_holeburn_tiff:raggedStack', ...
            ['%d page(s) do not divide evenly into %d slice(s); using the first ' ...
             '%d per slice.'], numel(pages), n_slices, per_slice);
    end

    img = [];
    for s = 1:n_slices
        acc = [];
        for j = 1:per_slice
            k = pages((s-1)*per_slice + j);
            f = double(imread(file, k));
            if isempty(acc)
                acc = zeros(size(f));
            else
                assert(isequal(size(f), size(acc)), 'read_holeburn_tiff:ragged', ...
                    'Page %d of %s is a different size from page %d.', k, file, pages(1));
            end
            acc = acc + f;
        end
        acc = acc / per_slice;
        if isempty(img)
            img = zeros(size(acc, 1), size(acc, 2), n_slices);
        end
        img(:, :, s) = acc; %#ok<AGROW>
    end

    n_used = per_slice * n_slices;
end
