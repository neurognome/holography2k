classdef SimCamera < handle
    %SIMCAMERA The camera of a SimWorld. Same interface as BaslerCamera.
    properties
        world
        frame_size
        max_value = 255
    end
    methods
        function obj = SimCamera(world)
            obj.world = world;
            obj.frame_size = world.cam_size;
        end
        function frames = grab(obj, n)
            frames = obj.world.camera_grab(n);
        end
        function close(~)
        end
    end
end
