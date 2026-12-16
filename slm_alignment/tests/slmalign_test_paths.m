function root = slmalign_test_paths()
%SLMALIGN_TEST_PATHS Put what the offline tests need on the path; return the repo root.
%   The repo root (polyfitn, polyvaln, function_SItoSLM, find_latest_calib's
%   folder) and slm_alignment (the +slmalign package). Not genpath: the rest of the
%   repo is not needed off-rig, and genpath of it is what used to shadow functions.
    here = fileparts(mfilename('fullpath'));        % slm_alignment/tests
    sa = fileparts(here);                            % slm_alignment
    root = fileparts(sa);                            % holography2k
    addpath(root, sa, here, fullfile(root, 'holorequest'));
end
