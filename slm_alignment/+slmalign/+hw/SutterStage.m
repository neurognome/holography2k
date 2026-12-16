classdef SutterStage < handle
    %SUTTERSTAGE The alignment's Z stage over sutterController, on the rig's port.
    %   move(z) goes to reference + z um, as sutterController.moveZ does.
    %   Same interface as SimStage.
    %
    %   The port is rig.serial.sutter (it was a hardcoded COM3), and the port is
    %   actually closed on close(): the old script's cleanup called
    %   function_close_sutter(Sutter) on an undefined variable inside a try, so
    %   COM3 stayed held until MATLAB restarted.
    properties
        sutter
        z = NaN                 % last commanded z relative to the reference, um
        reference_set = false
        port
    end
    methods
        function obj = SutterStage(port, baud)
            obj.port = port;
            % Two arguments on purpose: sutterController(com) with ONE argument
            % assigns it to baud, not com.
            obj.sutter = sutterController(port, baud);
        end
        function set_reference(obj)
            obj.sutter.setRef();
            obj.reference_set = true;
            obj.z = 0;
        end
        function move(obj, z_um)
            assert(obj.reference_set, 'slmalign:noReference', ...
                'Set the Sutter reference before moving relative to it.');
            obj.sutter.moveZ(z_um);
            obj.z = z_um;
        end
        function to_reference(obj)
            if ~obj.reference_set, return; end
            obj.sutter.moveToRef();
            obj.z = 0;
        end
        function close(obj)
            try, delete(obj.sutter.sp); catch, end
            obj.sutter = [];
        end
    end
end
