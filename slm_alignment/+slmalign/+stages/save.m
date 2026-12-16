function res = save(s)
%SAVE Write the calibration where the holo listener finds it, and the run report.
%   <calib_dir>/<dd-mmm-yyyy>_Calib_<nm>.mat and ActiveCalib.mat, each holding
%   CoC -- the same names and variable the old script wrote, so find_latest_calib
%   picks it up on the next prime. A second calibration on the same day gets a
%   _2, _3 suffix rather than overwriting the first (still matched by
%   find_latest_calib's *_Calib_<nm>*.mat, which takes the newest).
%   Also mirrored to the legacy Calib_Data folder when it exists, as before.
%   The report (calibration_report.mat / .txt) stays in the run folder; nothing
%   there is named *_Calib_<nm>*, so find_latest_calib can never pick it up.
    CoC = s.results.si_fit.CoC;
    wl = s.cfg.wavelength;
    d = s.cfg.paths.calib_dir;
    if ~isfolder(d), mkdir(d); end
    stem = sprintf('%s_Calib_%d', char(datetime('now', 'Format', 'dd-MMM-yyyy')), wl);
    name = [stem '.mat'];
    k = 1;
    while isfile(fullfile(d, name))
        k = k + 1;
        name = sprintf('%s_%d.mat', stem, k);
    end
    files = {fullfile(d, name), fullfile(d, 'ActiveCalib.mat')};
    builtin('save', files{1}, 'CoC');
    builtin('save', files{2}, 'CoC');
    m = s.cfg.paths.legacy_mirror;
    if ~isempty(m) && isfolder(m)
        builtin('save', fullfile(m, name), 'CoC');
        builtin('save', fullfile(m, 'ActiveCalib.mat'), 'CoC');
        files = [files, {fullfile(m, name)}];
    end

    report = slmalign.io.report(s);
    builtin('save', fullfile(s.run_dir, 'calibration_report.mat'), 'report', 'CoC');
    fid = fopen(fullfile(s.run_dir, 'calibration_report.txt'), 'w');
    fprintf(fid, '%s', report.text);
    fclose(fid);

    % Read it back the way the listener will.
    got = find_latest_calib(wl, d);
    ok = isstruct(got) && all(isfield(got, {'SItoCam', 'OptZToCam', 'camToSLM', 'SLMtoPower'}));
    assert(ok, 'slmalign:saveCheck', ...
        'find_latest_calib(%d) did not load the calibration just written to %s.', wl, d);
    res = struct('files', {files}, 'report', fullfile(s.run_dir, 'calibration_report.txt'));
    res.summary = sprintf('Saved %s (+ ActiveCalib.mat); find_latest_calib(%d) loads it.', ...
        files{1}, wl);
end
