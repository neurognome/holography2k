function [R, info] = legacy_results(src, si_size)
%LEGACY_RESULTS Turn an old alignment workspace into this package's stage results.
%   [R, info] = slmalign.io.legacy_results('CalibWorkspace_1100.mat')
%   [R, info] = slmalign.io.legacy_results(S, [512 512])    % an already-loaded struct
%
%   align_slm_to_camera_scope2k ended with save(..., '-v7.3') of its whole
%   workspace. That holds every MEASUREMENT the new analysis needs, under the old
%   variable names; this maps them over so replay_slm_alignment can re-run the new
%   analysis on old data and compare calibrations.
%
%     background     stdBgd, nBackgroundFrames, size(Bgd)
%     si_depth       SIVals, XYSI, zsToUse, SIUZ, framesToAcquire
%     fine           slmXYZBackup2, basXYZBackup2, basValBackup2, FWHMBackup2
%     superfine      slm_coords, xyFine4, peakValue4/peakDepth4/peakFWHM4. The old
%                    xyFine4 is one pixel down and right (box origin added without
%                    the -1); it is corrected here so the comparison is of the
%                    analysis, not of that bias. info.superfine_offset says so.
%     burn_plan      XYtarg, SLMtarg, zsToBlast
%     holes          SIXYZbackup and z_scores: the OLD detections (re-finding the
%                    holes needs the tiffs, which the workspace does not hold)
%
%   si_size: the ScanImage frame the holes were found in (the old code assumed
%   512 x 512 and never recorded it).
    if nargin < 2 || isempty(si_size), si_size = [512 512]; end
    vars = {'stdBgd', 'nBackgroundFrames', 'Bgd', 'SIVals', 'XYSI', 'zsToUse', 'SIUZ', ...
        'framesToAcquire', 'slmXYZBackup2', 'basXYZBackup2', 'basValBackup2', 'FWHMBackup2', ...
        'slm_coords', 'xyFine4', 'peakValue4', 'peakDepth4', 'peakFWHM4', 'XYtarg', ...
        'SLMtarg', 'zsToBlast', 'SIXYZbackup', 'z_scores', 'CoC', 'calibration_wavelength'};
    if ischar(src) || isstring(src)
        w = whos('-file', src);
        have = intersect(vars, {w.name});
        S = load(src, have{:});
    else
        S = src;
    end
    info = struct('missing', {setdiff(vars, fieldnames(S))}, 'superfine_offset', -1);
    R = struct();

    R.background = struct('std', S.stdBgd, 'n_frames', S.nBackgroundFrames, 'size', size(S.Bgd));
    R.si_depth = struct('vals', S.SIVals, 'grid_xy', S.XYSI, 'planes', S.zsToUse, ...
        'sutter_um', S.SIUZ, 'n_frames', S.framesToAcquire);

    R.fine = struct('slm', S.slmXYZBackup2(1:3, :)', 'cam', S.basXYZBackup2(1:3, :)', ...
        'value', S.basValBackup2(:), 'fwhm', S.FWHMBackup2(:));

    T = {};
    for i = 1:numel(S.slm_coords)
        for j = 1:numel(S.slm_coords{i})
            n = size(S.slm_coords{i}{j}, 1);
            for t = 1:n
                xy = S.xyFine4{i}{j}(:, t)' + info.superfine_offset;
                T{end+1} = [S.slm_coords{i}{j}(t, 1:3), xy, S.peakDepth4{i}{j}(t), ...
                    S.peakValue4{i}{j}(t), S.peakFWHM4{i}{j}(t)]; %#ok<AGROW>
            end
        end
    end
    M = vertcat(T{:});
    R.superfine = struct('slm', M(:, 1:3), 'cam', M(:, 4:6), 'value', M(:, 7), 'fwhm', M(:, 8));

    rows = {};
    for k = 1:numel(S.XYtarg)
        n = size(S.XYtarg{k}, 2);
        rows{end+1} = table(repmat(k, n, 1), (1:n)', S.XYtarg{k}(1, :)', S.XYtarg{k}(2, :)', ...
            S.XYtarg{k}(3, :)', S.SLMtarg{k}(:, 1:3), S.SLMtarg{k}(:, 4), false(n, 1), ...
            'VariableNames', {'plane', 'k', 'cam_row', 'cam_col', 'opt_z', 'slm', 'de', 'skip'}); %#ok<AGROW>
    end
    plan = vertcat(rows{:});
    R.burn_plan = struct('holes', plan, 'planes', S.zsToBlast);

    nh = size(S.SIXYZbackup, 2);           % the last files may be missing: holes processed
    si = nan(height(plan), 3);
    z = -inf(height(plan), 1);
    si(1:nh, :) = S.SIXYZbackup';
    z(1:nh) = S.z_scores(:);
    R.holes = struct('si', si, 'z', z, 'detected', isfinite(z) & z > 0, 'si_size', si_size);
    if isfield(S, 'CoC'), info.old_CoC = S.CoC; end
    if isfield(S, 'calibration_wavelength'), info.wavelength = S.calibration_wavelength; end
end
