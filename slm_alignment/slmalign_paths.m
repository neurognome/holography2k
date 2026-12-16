function slmalign_paths(simulate)
%SLMALIGN_PATHS Put what the alignment needs on the MATLAB path.
%   On the rig: holo_paths() -- this repo and the holodaq beside it (the DAQ/SI
%   clients, rig_remote_get). Simulated: just this repo's root and holorequest
%   (polyfitn, function_SItoSLM, find_latest_calib); no holodaq needed.
    if nargin < 1, simulate = false; end
    here = fileparts(mfilename('fullpath'));    % slm_alignment
    root = fileparts(here);
    addpath(here);
    if simulate
        addpath(root, fullfile(root, 'holorequest'));
    else
        addpath(root);
        holo_paths();
    end
end
