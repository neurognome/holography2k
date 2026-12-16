function coc = poly3d(ask, get, terms)
%POLY3D Fit a 3D -> 3D polynomial map, one polyfitn per output axis.
%   coc = slmalign.fit.poly3d(ask, get, terms)    % ask, get: n x 3
%
%   Returns the struct the whole codebase calls a CoC: FitX, FitY, FitZ, each a
%   polyfitn model. Identical to function_3DCoC, so a saved calibration is read
%   by function_SItoSLM / function_Eval3DCoC unchanged. Rows with a NaN are
%   dropped by polyfitn.
    terms = slmalign.fit.model_terms(terms);
    coc.FitX = polyfitn(ask, get(:, 1), terms);
    coc.FitY = polyfitn(ask, get(:, 2), terms);
    coc.FitZ = polyfitn(ask, get(:, 3), terms);
end
