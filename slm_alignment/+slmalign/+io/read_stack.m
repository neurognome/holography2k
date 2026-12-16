function S = read_stack(file, n_planes, channels_saved, channel)
%READ_STACK One channel of a ScanImage stack tiff, as H x W x planes x volumes.
%   S = slmalign.io.read_stack(file, n_planes, channels_saved, 'last')
%   S = slmalign.io.read_stack(file, n_planes, [1 2], 2)
%
%   ScanImage interleaves channel fastest, then plane, then volume:
%       frame = ch + n_ch*(plane-1) + n_ch*n_planes*(volume-1)
%   channel is a saved channel NUMBER (e.g. 2), or 'last' -- the last saved
%   channel, which is what the old analysis ended up reading (bigread3's second
%   output: channel 2 of two, or every other frame of one).
%
%   Errors, naming the file, when the frame count does not divide into whole
%   volumes: that means the stack is not what the burn configured, and every
%   plane index after the mismatch would be silently wrong.
    if nargin < 3 || isempty(channels_saved), channels_saved = 1; end
    if nargin < 4 || isempty(channel), channel = 'last'; end
    n_ch = numel(channels_saved);
    if ischar(channel) || isstring(channel)
        ci = n_ch;
    else
        ci = find(channels_saved == channel, 1);
        assert(~isempty(ci), 'slmalign:channel', ...
            'Channel %d was not saved (saved: %s).', channel, mat2str(channels_saved));
    end

    t = Tiff(file, 'r');
    c = onCleanup(@() close(t));
    n = 1;
    while ~t.lastDirectory()
        t.nextDirectory();
        n = n + 1;
    end
    per_vol = n_ch * n_planes;
    assert(mod(n, per_vol) == 0, 'slmalign:stackShape', ...
        ['%s has %d frames, which is not a whole number of volumes of %d plane(s) x ' ...
         '%d channel(s). Was the stack configured as planned?'], file, n, n_planes, n_ch);
    n_vol = n / per_vol;

    t.setDirectory(1);
    first = t.read();
    S = zeros(size(first, 1), size(first, 2), n_planes, n_vol);
    for v = 1:n_vol
        for p = 1:n_planes
            f = ci + n_ch * (p - 1) + per_vol * (v - 1);
            t.setDirectory(f);
            S(:, :, p, v) = double(t.read());
        end
    end
end
