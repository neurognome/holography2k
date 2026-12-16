classdef SimScanImage < handle
    %SIMSCANIMAGE ScanImage of a SimWorld. Same interface as ScanImageClient.
    %   grab writes a real ScanImage-ordered tiff into the run's folder, so the
    %   hole detection reads exactly what it would read on the rig.
    properties
        world
        frame_size
        info = []
        dest_here = ''
        zs = []
        volumes = 1
        channels_saved = 1
        n_grabs = 0
    end
    methods
        function obj = SimScanImage(world)
            obj.world = world;
            obj.frame_size = world.si_size;
        end
        function [ok, info, why] = ping(obj)
            ok = true; why = ''; info = struct('zoom', 1);
        end
        function r = open(obj, ~, ~, ~, dest_here)
            obj.dest_here = dest_here;
            r = struct('zoom', 1, 'lines_per_frame', obj.world.si_size(1), ...
                'pixels_per_line', obj.world.si_size(2), 'n_snapshot', 0);
            obj.info = r;
        end
        function focus_at(obj, z)
            obj.world.si_plane = z;
        end
        function stop_focus(obj)
            obj.world.si_plane = NaN;
        end
        function r = configure_stack(obj, zs, volumes, ~, ~)
            obj.zs = zs(:)';
            obj.volumes = volumes;
            r = struct('n_planes_held', numel(zs), 'volumes_held', volumes, ...
                'channels_saved', obj.channels_saved, 'stack_ok', true);
        end
        function f = grab(obj, tag, ~)
            if ~isfolder(obj.dest_here), mkdir(obj.dest_here); end
            f = fullfile(obj.dest_here, [tag '.tif']);
            slmalign.io.write_stack(f, obj.world.si_stack(obj.zs, obj.volumes), obj.channels_saved);
            obj.n_grabs = obj.n_grabs + 1;
        end
        function r = close(obj)
            obj.world.si_plane = NaN;
            r = struct('n_restored', 0);
        end
    end
end
