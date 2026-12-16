function test = holdout_split(n, frac, seed)
%HOLDOUT_SPLIT A reproducible random subset to hold out for reporting error.
%   test = slmalign.fit.holdout_split(n, 0.15, 1)    % logical n x 1
%
%   Uses its own RandStream, so the global rng (and everything else random in a
%   run) is untouched, and the same seed gives the same split on a replay.
    s = RandStream('mt19937ar', 'Seed', seed);
    k = max(1, min(n - 1, round(n * frac)));
    test = false(n, 1);
    test(randperm(s, n, k)) = true;
end
