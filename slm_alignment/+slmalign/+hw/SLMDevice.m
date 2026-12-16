classdef SLMDevice < handle
    %SLMDEVICE The SLM for the alignment: compile holograms and display them.
    %   slm = slmalign.hw.SLMDevice(1100)
    %   holo = slm.compile([x y z 1; ...])        % function_Make_3D_SHOT_Holos
    %   H    = slm.compile_many(coords_cell, use_gpu, parallel)
    %   slm.feed(holo); slm.blank(); slm.close()
    %
    %   BORROWS THE BOARD from a HoloListener running in this MATLAB session, if
    %   there is one with this wavelength: a Meadowlark board cannot safely be
    %   opened twice. The listener's timer is stopped while the alignment holds it
    %   and restarted by close(). Otherwise the board is opened with get_slm, as
    %   align_slm_to_camera_scope2k did.
    %
    %   Setup (the CGH parameters) is built the way HoloListener builds it --
    %   function_loadparameters2 plus the rig's holo.cgh_method -- so SLM
    %   coordinates mean the same thing here as at run time. Recorded in .setup_note.
    properties
        slm                 % the MeadowlarkOneK (or compatible) handle
        Setup
        wavelength
        borrowed_from = []  % HoloListener we took it from, [] if we opened it
        listener_was_running = false
        old_wait = []
        setup_note = ''
        blank_frame
    end
    methods
        function obj = SLMDevice(wavelength, cgh_method)
            obj.wavelength = wavelength;
            if nargin < 2 || isempty(cgh_method)
                cgh_method = local_rig('holo.cgh_method', 2);
            end
            obj.Setup = function_loadparameters2();
            obj.Setup.CGHMethod = cgh_method;
            obj.Setup.GSoffset = 0;
            obj.Setup.verbose = 0;
            obj.Setup.useGPU = 0;
            obj.blank_frame = zeros(obj.Setup.SLM.Nx, obj.Setup.SLM.Ny, 'uint8');
            obj.setup_note = sprintf('CGHMethod %d, lambda %g m, %dx%d', cgh_method, ...
                obj.Setup.lambda, obj.Setup.SLM.Nx, obj.Setup.SLM.Ny);

            l = local_find_listener();
            if ~isempty(l) && ~isempty(l.slm_all) && any(l.wl == wavelength)
                obj.borrowed_from = l;
                obj.listener_was_running = l.is_listening();
                l.stop();
                obj.slm = l.slm_all(find(l.wl == wavelength, 1));
                fprintf('SLM %d nm borrowed from the running holo listener (its timer is paused).\n', ...
                    wavelength);
            else
                try
                    obj.slm = get_slm(wavelength);
                catch err
                    error('slmalign:slmOpen', ...
                        ['Could not open the %d nm SLM: %s\nIf a holo listener is running ' ...
                         'WITHOUT its status window (''nogui'') or in another MATLAB, it ' ...
                         'holds the board: stop it, or run the alignment in its session.'], ...
                        wavelength, err.message);
                end
                assert(~isempty(obj.slm), 'slmalign:noSLM', 'get_slm has no SLM for %d nm.', wavelength);
            end
            % The alignment feeds frames directly, untriggered -- what the old
            % script did with stop / wait_for_trigger = 0 / start.
            obj.old_wait = obj.slm.wait_for_trigger;
            obj.slm.stop();
            obj.slm.wait_for_trigger = 0;
            obj.slm.start();
        end

        function holo = compile(obj, coords, use_gpu)
            if nargin < 3, use_gpu = false; end
            S = obj.Setup;
            S.useGPU = double(logical(use_gpu));
            if size(coords, 2) == 3, coords(:, 4) = 1; end
            holo = function_Make_3D_SHOT_Holos(S, coords);
        end

        function H = compile_many(obj, coords, use_gpu, parallel)
            %COMPILE_MANY Many holograms, as a 1 x n cell of Nx x Ny uint8 frames.
            %   coords: cell of n x 4 target lists. parallel uses the pool (the
            %   single-target sets compile on CPU workers, as create_holograms did;
            %   multi-target sets compile serially on the GPU, as
            %   create_multiholograms did).
            n = numel(coords);
            H = cell(1, n);
            S = obj.Setup;
            S.useGPU = double(logical(use_gpu));
            if parallel
                parfor i = 1:n
                    c = coords{i};
                    if size(c, 2) == 3, c(:, 4) = 1; end
                    H{i} = function_Make_3D_SHOT_Holos(S, c);
                end
            else
                for i = 1:n
                    H{i} = obj.compile(coords{i}, use_gpu);
                end
            end
        end

        function feed(obj, holo)
            obj.slm.feed(holo);
        end

        function blank(obj)
            obj.slm.feed(obj.blank_frame);
        end

        function close(obj)
            if isempty(obj.slm), return; end
            try, obj.blank(); catch, end
            try
                obj.slm.stop();
                obj.slm.wait_for_trigger = obj.old_wait;
            catch
            end
            if isempty(obj.borrowed_from)
                % We opened it; stopping is the release (the old script's slm.stop()).
            else
                l = obj.borrowed_from;
                try, obj.slm.start(); catch, end
                if obj.listener_was_running
                    try, l.listen_async(); catch err
                        fprintf('Could not restart the holo listener: %s\n', err.message);
                    end
                end
            end
            obj.slm = [];
        end
    end
end

function l = local_find_listener()
    l = [];
    try
        f = findall(0, 'Type', 'figure', 'Name', 'Holo Listener');
        for k = 1:numel(f)
            % HoloListenerMonitor keeps itself in its figure's UserData, and the
            % listener it watches in .Listener (see start_holo_listener).
            ud = f(k).UserData;
            if isobject(ud) && isprop(ud, 'Listener') && isa(ud.Listener, 'HoloListener') ...
                    && isvalid(ud.Listener)
                l = ud.Listener;
                return
            end
        end
    catch
    end
end

function v = local_rig(path, fallback)
    try
        v = rig_remote_get(path, fallback);
    catch
        v = fallback;
    end
end
