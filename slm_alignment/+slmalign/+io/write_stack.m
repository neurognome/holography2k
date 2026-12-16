function write_stack(file, S, channels_saved)
%WRITE_STACK Write planes x volumes as a ScanImage-ordered uint16 tiff (Simulate).
%   slmalign.io.write_stack(file, S, n_channels) with S H x W x planes x volumes.
%   Every saved channel gets the same image. Inverse of read_stack.
    if nargin < 3, channels_saved = 1; end
    n_ch = numel(channels_saved);
    S = uint16(max(S, 0));
    first = true;
    for v = 1:size(S, 4)
        for p = 1:size(S, 3)
            for c = 1:n_ch
                if first
                    imwrite(S(:, :, p, v), file, 'tif', 'Compression', 'none');
                    first = false;
                else
                    imwrite(S(:, :, p, v), file, 'tif', 'Compression', 'none', 'WriteMode', 'append');
                end
            end
        end
    end
end
