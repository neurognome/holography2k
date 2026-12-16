function sha = git_sha()
%GIT_SHA The holography2k commit this code is running from ('unknown' if not a checkout).
    sha = 'unknown';
    try
        root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
        [st, out] = system(sprintf('git -C "%s" rev-parse --short HEAD', root));
        if st == 0, sha = strtrim(out); end
        [st, out] = system(sprintf('git -C "%s" status --porcelain', root));
        if st == 0 && ~isempty(strtrim(out)), sha = [sha ' (uncommitted changes)']; end
    catch
    end
end
