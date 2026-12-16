function cfg = merge_cfg(cfg, over)
%MERGE_CFG Overlay a (partial, nested) struct of overrides onto a config.
%   cfg = slmalign.merge_cfg(slmalign.defaults(1100), struct('probes', struct('n', 100)))
%   A field that does not exist in cfg is an error, so a typo cannot silently
%   leave the default in place.
    if isempty(over), return; end
    for f = reshape(fieldnames(over), 1, [])
        k = f{1};
        assert(isfield(cfg, k), 'slmalign:cfgField', 'Unknown config field ''%s''.', k);
        if isstruct(over.(k)) && isscalar(over.(k)) && isstruct(cfg.(k)) && ~isempty(fieldnames(cfg.(k)))
            cfg.(k) = slmalign.merge_cfg(cfg.(k), over.(k));
        else
            cfg.(k) = over.(k);
        end
    end
end
