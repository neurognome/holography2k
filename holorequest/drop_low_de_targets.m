function patterns = drop_low_de_targets(patterns, CoC, DE_floor)
%DROP_LOW_DE_TARGETS Remove the targets the SLM cannot reach, and their powerbias.
%   patterns = DROP_LOW_DE_TARGETS(patterns, CoC) removes every target whose
%   diffraction efficiency under CoC -- column 4 of function_SItoSLM -- is below
%   0.05, TOGETHER WITH that target's powerbias entry. Patterns are handles, so
%   they change in place; the return value is the same objects.
%   DROP_LOW_DE_TARGETS(patterns, CoC, DE_floor) uses another floor. A target
%   exactly at the floor is kept, as it always was.
%
%   It prints the spread of DE over every target, then one line per target it
%   drops, so a prime says how close the field is to the edge of what the SLM
%   reaches instead of only failing once something crosses it.
%
%   A PATTERN THAT LOSES EVERY TARGET IS AN ERROR, naming the patterns, where
%   their targets are and the DE they got. It cannot be compiled (an empty
%   hologram has DE 0, and Sequence.calculate_power divides the laser command by
%   that) and it cannot be dropped either, because the DAQ's sequences index
%   patterns by position. What it nearly always means is that the CALIBRATION
%   moved -- a new CoC whose power fit puts these spots outside what the SLM
%   reaches, or offsets that push them there -- so the message points at both.
%
%   Why this is its own function: generate_holograms_new did the drop inline
%   (2024-10-30) and removed targets but NOT their powerbias. Once
%   Pattern.calculate_DE began asserting the two agree (2026-08-04), ANY drop
%   failed the prime with "powerbias has N entries for M targets", which names
%   the symptom and not the cause; before that, a partial drop silently
%   mis-weighted the hologram. It cannot be a local function of
%   generate_holograms_new (whose main function has no `end`), and it is worth
%   testing alone: tests/test_drop_low_de_targets.
%
%   See also: generate_holograms_new, Pattern.calculate_DE, function_SItoSLM

    if nargin < 3 || isempty(DE_floor)
        DE_floor = 0.05;
    end
    MAX_LINES = 20;   % per-target lines; a broken calibration can drop hundreds

    n = numel(patterns);
    all_de = cell(1, n);
    n_dropped = 0;
    n_hit = 0;              % patterns that lost at least one target
    emptied = [];           % indices of patterns that lost all of them
    first_empty = '';
    for i = 1:n
        p = patterns(i);
        n0 = size(p.targets, 1);
        if n0 == 0
            continue
        end
        slm = function_SItoSLM(p.targets, CoC);
        de = slm(:, end);
        all_de{i} = de;
        low = de < DE_floor;     % NaN compares false: kept, as before
        if ~any(low)
            continue
        end

        n_hit = n_hit + 1;
        for t = reshape(find(low), 1, [])
            n_dropped = n_dropped + 1;
            if n_dropped <= MAX_LINES
                fprintf(['   pattern %d: dropping target %d of %d at [%.1f %.1f %.1f], ' ...
                         'DE %.3f < %.2f\n'], i, t, n0, p.targets(t, :), de(t), DE_floor);
            end
        end
        if all(low)
            emptied(end+1) = i; %#ok<AGROW>
            if isempty(first_empty)
                first_empty = sprintf('pattern %d, target at [%.1f %.1f %.1f] -> DE %.3f', ...
                    i, p.targets(1, :), de(1));
                if n0 > 1
                    first_empty = sprintf('%s (and %d more, max DE %.3f)', ...
                        first_empty, n0 - 1, max(de));
                end
            end
        end

        % Trim powerbias IN STEP with the targets. Only when they agreed on
        % arrival: a pattern that came in mismatched is a DAQ-side problem, and
        % calculate_DE's own assert reports that one better than a guess here.
        if numel(p.powerbias) == n0
            p.powerbias(low) = [];
        end
        p.targets(low, :) = [];
    end

    de = vertcat(all_de{:});
    if ~isempty(de)
        fprintf(['DE over %d target(s) in %d pattern(s): min %.3f, median %.3f, ' ...
                 'max %.3f (floor %.2f)\n'], numel(de), n, min(de), ...
            median(de, 'omitnan'), max(de), DE_floor);
    end
    if n_dropped > MAX_LINES
        fprintf('   ... and %d more target(s) dropped.\n', n_dropped - MAX_LINES);
    end
    if n_dropped > 0
        fprintf('Dropped %d target(s) below DE %.2f from %d pattern(s).\n', ...
            n_dropped, DE_floor, n_hit);
    end

    if ~isempty(emptied)
        shown = emptied(1:min(end, 12));
        list = strjoin(arrayfun(@num2str, shown, 'UniformOutput', false), ', ');
        if numel(emptied) > numel(shown)
            list = sprintf('%s, ... (%d in all)', list, numel(emptied));
        end
        error('drop_low_de_targets:emptiedPattern', ...
            ['%d of %d pattern(s) have NO target the SLM can reach (every DE below ' ...
             '%.2f under this channel''s calibration): pattern(s) %s.\n' ...
             'First: %s.\n' ...
             'These spots are off the SLM''s usable field. Check, in this order:\n' ...
             '  1. the calibration loaded above (''calib <nm>nm: ...''). If it is NEW, ' ...
             'its fit is the likely cause -- compare it with the previous file.\n' ...
             '  2. the offsets printed above under ''Adjustments:''.\n' ...
             '  3. that these targets are inside the field you meant to stimulate.'], ...
            numel(emptied), n, DE_floor, list, first_empty);
    end
end
