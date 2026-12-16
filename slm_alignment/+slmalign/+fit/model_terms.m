function T = model_terms(name)
%MODEL_TERMS The polynomial model term sets the alignment fits use.
%   T = slmalign.fit.model_terms('quadratic_full')   % 23 terms
%   T = slmalign.fit.model_terms('quadratic')        % 11 terms
%
%   Rows are exponents of (x, y, z) for polyfitn. These are exactly the sets the
%   old scripts spelled out inline (in a few different orders):
%     quadratic_full  SLM<->camera position, optotune<->camera depth
%     quadratic       SLM->power, SI<->camera, SI<->SLM
%   A numeric matrix passes through unchanged, so a caller can try its own.
    if isnumeric(name)
        T = name;
        return
    end
    base = [0 0 0; 1 0 0; 0 1 0; 0 0 1; 1 1 0; 1 0 1; 0 1 1; 1 1 1; ...
            2 0 0; 0 2 0; 0 0 2];
    switch lower(char(name))
        case 'quadratic'
            T = base;
        case 'quadratic_full'
            T = [base; 2 0 1; 2 1 0; 0 2 1; 0 1 2; 1 2 0; 1 0 2; ...
                       2 2 0; 2 0 2; 0 2 2; 2 1 1; 1 2 1; 1 1 2];
        otherwise
            error('slmalign:terms', 'Unknown model term set ''%s''.', name);
    end
end
