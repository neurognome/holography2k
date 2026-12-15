function test_drop_low_de_targets()
%TEST_DROP_LOW_DE_TARGETS  The DE-floor drop keeps powerbias in step. No rig.
%
%   >> test_drop_low_de_targets
%
%   Regression for "Holo prime FAILED: powerbias has 1 entries for 0 targets"
%   (first hit 2026-12-15, after a new CoC calibration). generate_holograms_new
%   dropped targets below DE 0.05 but not their powerbias, so Pattern.calculate_DE's
%   size assert failed on ANY drop -- and a single-target pattern that lost its target
%   reached the DAQ empty. Now: powerbias is trimmed with the targets, a partly
%   dropped pattern compiles, and a pattern left with nothing fails with a message
%   that names it.
%
%   The function_SItoSLM stub takes each target's DE from CoC.att_fn; here that is the
%   target's z, so a fixture states its DEs where it states its targets.

    here = fileparts(mfilename('fullpath'));
    addpath(fullfile(here, '..', 'roi_class'));
    addpath(fullfile(here, '..', 'holorequest'));
    addpath(fullfile(here, 'stubs'));
    assert(exist('function_SItoSLM', 'file') == 2, 'need the function_SItoSLM stub');
    CoC = struct('att_fn', @(t) t(:, 3));      % DE := z
    warning('off', 'Pattern:noZeroOrderDump');
    c = onCleanup(@() warning('on', 'Pattern:noZeroOrderDump'));

    % --- 1. partial drop: targets AND powerbias lose the same rows, DE computes -----
    de = [0.90 0.02 0.50 0.01 0.30]';
    p = Pattern([(1:5)' (1:5)' de], [1 2 3 4 5]);
    drop_low_de_targets(p, CoC);
    assert(isequal(p.targets(:, 3), de([1 3 5])), 'wrong targets kept');
    assert(isequal(p.powerbias, [1 3 5]), 'powerbias not trimmed with the targets');
    p.calculate_DE(CoC);      % threw Pattern:powerbiasSize before the fix
    att = de([1 3 5]); pb = [1 3 5]';
    assert(abs(p.diffraction_efficiency - sum(pb) / sum(pb ./ att)) < 1e-12, ...
        'DE of the trimmed pattern is not the closed form for what is left');

    % --- 2. a COLUMN powerbias is trimmed too, and stays a column ------------------
    p = Pattern([(1:5)' (1:5)' de], [1 2 3 4 5]');
    drop_low_de_targets(p, CoC);
    assert(isequal(p.powerbias, [1; 3; 5]), 'column powerbias mis-trimmed');

    % --- 3. nothing below the floor: untouched -------------------------------------
    t = [10 20 0.6; 30 40 0.05];               % exactly AT the floor is kept
    p = Pattern(t, [2 0.5]);
    drop_low_de_targets(p, CoC);
    assert(isequal(p.targets, t) && isequal(p.powerbias, [2 0.5]), ...
        'a pattern with nothing below the floor was changed');

    % --- 4. the floor argument is honoured -----------------------------------------
    p = Pattern(t, [2 0.5]);
    drop_low_de_targets(p, CoC, 0.1);
    assert(isequal(p.targets, t(1, :)) && isequal(p.powerbias, 2), 'floor 0.1 ignored');

    % --- 5. THE REPORTED FAILURE: a single target below the floor -----------------
    %        must fail by name, not as "powerbias has 1 entries for 0 targets"
    p = Pattern([200 470 0.01]);
    msg = expect_error(@() drop_low_de_targets(p, CoC), ...
        'drop_low_de_targets:emptiedPattern');
    assert(contains(msg, 'pattern(s) 1.') && contains(msg, 'DE 0.010') ...
        && contains(msg, 'calibration'), 'message does not name the pattern/cause:\n%s', msg);

    % --- 6. every emptied pattern is named, not just the first ---------------------
    ps = [Pattern([1 1 0.8]), Pattern([1 1 0.8; 2 2 0.01], [1 1]), ...
          Pattern([5 5 0.03; 6 6 0.04], [1 1]), Pattern([4 4 0.7]), Pattern([3 3 0.02])];
    msg = expect_error(@() drop_low_de_targets(ps, CoC), ...
        'drop_low_de_targets:emptiedPattern');
    assert(contains(msg, '2 of 5 pattern(s)') && contains(msg, 'pattern(s) 3, 5.'), ...
        'emptied patterns not all named:\n%s', msg);
    assert(contains(msg, 'and 1 more'), 'a multi-target emptied pattern hides its size');

    fprintf(['PASS test_drop_low_de_targets (powerbias trimmed with targets, row and ' ...
             'column; floor honoured; an emptied pattern fails by name).\n']);
end

function msg = expect_error(f, id)
    msg = '';
    try
        f();
    catch err
        assert(strcmp(err.identifier, id), 'expected %s, got %s: %s', ...
            id, err.identifier, err.message);
        msg = err.message;
        return
    end
    error('test_drop_low_de_targets:noError', 'expected %s, got no error', id);
end
