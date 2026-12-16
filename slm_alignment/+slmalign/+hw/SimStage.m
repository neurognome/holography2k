classdef SimStage < handle
    %SIMSTAGE The Sutter of a SimWorld. Same interface as SutterStage.
    properties
        world
        z = NaN
        reference_set = false
        port = 'SIM'
    end
    methods
        function obj = SimStage(world)
            obj.world = world;
        end
        function set_reference(obj)
            obj.reference_set = true;
            obj.world.reference_set = true;
            obj.world.sutter_z = 0;
            obj.z = 0;
        end
        function move(obj, z_um)
            assert(obj.reference_set, 'slmalign:noReference', ...
                'Set the Sutter reference before moving relative to it.');
            obj.world.sutter_z = z_um;
            obj.z = z_um;
        end
        function to_reference(obj)
            if ~obj.reference_set, return; end
            obj.world.sutter_z = 0;
            obj.z = 0;
        end
        function close(~)
        end
    end
end
