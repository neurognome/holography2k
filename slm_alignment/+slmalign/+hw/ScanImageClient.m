classdef ScanImageClient < handle
    %SCANIMAGECLIENT ScanImage, via the SI listener's alignment service.
    %   Same interface as SimScanImage. The SI computer writes grabs to a shared
    %   folder (paths.scratch_si, as IT names the share) and this side reads them
    %   from the same folder under its own name for it (paths.scratch) -- the two
    %   only differ if the machines map the share to different drive letters.
    properties
        rpc
        timeout = 20
        info = []           % open_session's answer: zoom, frame size, ...
        dest_si = ''        % the run's shared folder, as the SI computer names it
        dest_here = ''      % ... and as this computer names it
        frame_size = []
    end
    methods
        function obj = ScanImageClient(timeout)
            if nargin >= 1 && ~isempty(timeout), obj.timeout = timeout; end
            obj.rpc = HoloRPCClient('align_si', 'Service', 'the ScanImage alignment service', ...
                'StartHint', 'start_si_listener on the ScanImage computer');
        end
        function [ok, info, why] = ping(obj)
            [ok, info, why] = obj.rpc.ping(3);
        end
        function r = open(obj, session, run, dest_si, dest_here)
            obj.dest_si = dest_si;
            obj.dest_here = dest_here;
            r = obj.rpc.call('open_session', struct('session', session, 'run', run, ...
                'dest', dest_si), obj.timeout);
            obj.info = r;
            obj.frame_size = [r.lines_per_frame r.pixels_per_line];
        end
        function focus_at(obj, z)
            obj.rpc.call('focus_at', struct('z', z), obj.timeout);
        end
        function stop_focus(obj)
            obj.rpc.call('stop_focus', struct(), obj.timeout);
        end
        function r = configure_stack(obj, zs, volumes, beam_power, stem)
            r = obj.rpc.call('configure_stack', struct('zs', zs(:)', 'volumes', volumes, ...
                'beam_power', beam_power, 'stem', stem), obj.timeout);
        end
        function f = grab(obj, tag, timeout_s)
            r = obj.rpc.call('grab', struct('tag', tag, 'timeout_s', timeout_s), ...
                timeout_s + obj.timeout);
            f = obj.local_path(r.file);
        end
        function r = close(obj)
            %CLOSE Hand ScanImage back. Errors (not swallowed): a restore that did
            %   not complete must reach the operator, with the SI side's remedy.
            r = obj.rpc.call('close_session', struct(), obj.timeout);
        end
        function p = local_path(obj, p)
            % The file as THIS computer reaches it.
            if ~isempty(obj.dest_si) && ~strcmp(obj.dest_si, obj.dest_here) && ...
                    startsWith(lower(p), lower(obj.dest_si))
                p = [obj.dest_here p(numel(obj.dest_si) + 1:end)];
            end
        end
    end
end
