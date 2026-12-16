classdef SimSLM < handle
    %SIMSLM The SLM of a SimWorld. Same interface as SLMDevice.
    %   A "hologram" here is just its target list: compiling is instant and
    %   feeding one tells the world which spots to draw.
    properties
        world
        wavelength
        setup_note = 'simulated (no CGH)'
        n_compiled = 0
    end
    methods
        function obj = SimSLM(world, wavelength)
            obj.world = world;
            obj.wavelength = wavelength;
        end
        function holo = compile(obj, coords, ~)
            if size(coords, 2) == 3, coords(:, 4) = 1; end
            % Same rule as function_Make_3D_SHOT_Holos: targets off the SLM are dropped.
            on = coords(:, 1) >= 0 & coords(:, 1) <= 1 & coords(:, 2) >= 0 & coords(:, 2) <= 1;
            holo = struct('coords', coords(on, :));
            obj.n_compiled = obj.n_compiled + 1;
        end
        function H = compile_many(obj, coords, use_gpu, ~)
            H = cell(1, numel(coords));
            for i = 1:numel(coords)
                H{i} = obj.compile(coords{i}, use_gpu);
            end
        end
        function feed(obj, holo)
            obj.world.slm_coords = holo.coords;
        end
        function blank(obj)
            obj.world.slm_coords = zeros(0, 4);
        end
        function close(obj)
            obj.blank();
        end
    end
end
