function out = function_SItoSLM(targets, CoC)
%FUNCTION_SITOSLM  Offline test stub: the CoC supplies the per-target attenuation.
%
%   The real function (repo root) maps ScanImage coordinates to SLM coordinates using a
%   measured CoC and returns [x y z attenuation], where column 4 is the diffraction
%   efficiency at that spot. Tests only need column 4 to be controllable, so this stub
%   takes it from the CoC and leaves the coordinates alone:
%
%     CoC.att     a fixed per-target list, for a test that maps one pattern
%     CoC.att_fn  @(targets) -> one attenuation per row, for a test that maps several
%                 patterns of different sizes through the same CoC (as
%                 generate_holograms_new does), so a fixed list cannot fit them all
%
%   Lives in tests/stubs/ so it is only on the path when a test puts it there -- it must
%   never shadow the real function during a run. Used by test_pattern_de and
%   test_drop_low_de_targets.
    assert(isstruct(CoC) && (isfield(CoC, 'att') || isfield(CoC, 'att_fn')), ...
        'function_SItoSLM stub needs CoC.att or CoC.att_fn (per-target attenuation)');
    if isfield(CoC, 'att_fn')
        att = CoC.att_fn(targets);
    else
        att = CoC.att;
    end
    att = att(:);
    assert(numel(att) == size(targets, 1), ...
        'the stub''s attenuation has %d entries for %d targets', numel(att), size(targets, 1));
    out = [targets, att];
end
