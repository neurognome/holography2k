function res = burn(s)
%BURN Burn each planned hole and grab a ScanImage stack after it (old "Burn").
%   ScanImage is set to image every burn plane (arbitraryZs) for si_volumes
%   volumes at si_beam_power. One baseline stack first; then, per plane, the
%   Sutter goes to that plane's camera depth, a reference stack is grabbed, and
%   each hole is: hologram on the SLM -> a timed pulse ON THE DAQ -> wait ->
%   grab. Each stack arrives in the shared folder named after its hole, so the
%   analysis never has to guess which file is which.
    c = s.cfg.burn;
    plan = s.results.burn_plan;
    T = plan.holes;
    H = s.holograms('burn');
    stk = s.hw.si.configure_stack(plan.planes, c.si_volumes, c.si_beam_power, 'calib');
    ch = 1;
    if isfield(stk, 'channels_saved') && ~isempty(stk.channels_saved), ch = stk.channels_saved; end
    s.log('ScanImage stack: %d planes x %d volumes, channels saved %s.', numel(plan.planes), ...
        c.si_volumes, mat2str(ch));

    s.beam_off();
    s.hw.stage.to_reference();
    s.wait(c.settle_s);
    base = s.hw.si.grab('base', c.grab_timeout_s);

    n = height(T);
    files = repmat({''}, n, 1);
    delivered = nan(n, 1); actual = nan(n, 1); clamped = false(n, 1);
    refs = repmat({''}, 1, numel(plan.planes));
    todo = find(~T.skip);
    done = 0;
    t0 = tic;
    for p = 1:numel(plan.planes)
        rows = find(T.plane == p & ~T.skip)';
        if isempty(rows), continue; end
        s.hw.stage.move(round(plan.plane_cam_z(p)));
        if p == 1, s.wait(c.first_settle_s); else, s.wait(c.settle_s); end
        if c.reference_per_plane
            refs{p} = s.hw.si.grab(sprintf('ref_p%02d', p), c.grab_timeout_s);
        end
        for i = rows
            s.hw.slm.feed(H{i});
            r = s.hw.power.pulse(T.power_mW(i), T.burn_s(i));
            delivered(i) = r.delivered_mW;
            if isfield(r, 'actual_s'), actual(i) = r.actual_s; end
            clamped(i) = isfield(r, 'clamped') && r.clamped;
            s.wait(c.post_burn_wait_s);
            files{i} = s.hw.si.grab(sprintf('hole_%04d', i), c.grab_timeout_s);
            done = done + 1;
            eta = toc(t0) / done * (numel(todo) - done);
            s.progress(done / numel(todo), 'hole %d/%d (plane %d/%d), ~%.0f min left', ...
                done, numel(todo), p, numel(plan.planes), eta / 60);
        end
    end
    s.hw.stage.to_reference();
    s.hw.slm.blank();
    if any(clamped)
        s.log(['WARNING: %d burn(s) were clamped to the power LUT''s maximum; those holes ' ...
               'may be faint.'], nnz(clamped));
    end
    si_size = s.hw.si.frame_size;
    % The plan EXECUTED, kept with the stacks it produced: holes and si_fit match
    % stacks to holes by plan row, so they must not read a burn_plan re-run since.
    res = struct('files', {files}, 'base_file', base, 'ref_files', {refs}, ...
        'delivered_mW', delivered, 'actual_s', actual, 'clamped', clamped, ...
        'channels_saved', ch, 'si_size', si_size, 'planes', plan.planes, 'plan', plan);
    res.summary = sprintf('%d holes burned and imaged over %d planes (%d clamped).', ...
        numel(todo), numel(plan.planes), nnz(clamped));
end
