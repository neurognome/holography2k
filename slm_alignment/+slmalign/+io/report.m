function r = report(s)
%REPORT What a run did and how good it is, for calibration_report.txt / .mat.
    r = struct();
    r.id = s.id;
    r.wavelength = s.cfg.wavelength;
    r.run_dir = s.run_dir;
    r.simulated = s.simulated();
    r.git = slmalign.io.git_sha();
    r.cfg = s.cfg;
    r.setup = s.setup;
    r.status = s.status;
    lines = {sprintf('SLM alignment %s at %d nm%s', s.id, s.cfg.wavelength, ...
        local_iif(r.simulated, ' (SIMULATED)', '')), ...
        sprintf('code: holography2k %s', r.git), sprintf('run folder: %s', s.run_dir), ''};
    for k = 1:numel(s.stages)
        n = s.stages(k).name;
        line = sprintf('%-15s %-8s', n, s.status.(n));
        if isfield(s.results, n) && isfield(s.results.(n), 'summary')
            line = sprintf('%s %s', line, s.results.(n).summary);
            r.summary.(n) = s.results.(n).summary;
        end
        lines{end+1} = line; %#ok<AGROW>
    end
    if isfield(s.results, 'si_fit') && isfield(s.results.si_fit, 'roundtrip')
        rt = s.results.si_fit.roundtrip;
        r.roundtrip = struct('four_step_xy_mean', mean(rt.four_step_xy, 'omitnan'), ...
            'four_step_z_mean', mean(rt.four_step_z, 'omitnan'), ...
            'one_step_xy_mean', mean(rt.one_step_xy, 'omitnan'));
    end
    if ~isempty(s.cfg.unconfirmed)
        lines{end+1} = '';
        lines{end+1} = sprintf('UNCONFIRMED defaults used: %s', strjoin(s.cfg.unconfirmed, ', '));
    end
    r.text = sprintf('%s\n', lines{:});
end

function s = local_iif(c, a, b)
    if c, s = a; else, s = b; end
end
