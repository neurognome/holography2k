classdef SimPower < handle
    %SIMPOWER The DAQ power service of a SimWorld. Same interface as PowerClient,
    %   including AlignPowerService's rules: below range refused, above clamped.
    properties
        world
        wavelength = []
        range_mW = [0.1 2500]
        last = []
        n_on = 0
    end
    methods
        function obj = SimPower(world)
            obj.world = world;
        end
        function [ok, info, why] = ping(obj)
            ok = true; why = '';
            info = struct('wavelengths', [900 1100], 'min_mW', obj.range_mW([1 1]), ...
                'max_mW', obj.range_mW([2 2]));
        end
        function r = open(obj, wavelength, ~)
            obj.wavelength = wavelength;
            r = struct('min_mW', obj.range_mW(1), 'max_mW', obj.range_mW(2));
        end
        function r = beam_on(obj, mW, ~)
            got = obj.check(mW);
            obj.world.beam_mW = got;
            obj.world.beam_on = true;
            obj.n_on = obj.n_on + 1;
            r = struct('requested_mW', mW, 'delivered_mW', got, 'clamped', got ~= mW);
            obj.last = r;
        end
        function beam_off(obj)
            obj.world.beam_on = false;
        end
        function r = pulse(obj, mW, seconds)
            got = obj.check(mW);
            obj.world.pulse(got, seconds);
            r = struct('requested_mW', mW, 'delivered_mW', got, 'clamped', got ~= mW, ...
                'actual_s', seconds);
            obj.last = r;
        end
        function close(obj)
            obj.world.beam_on = false;
        end
    end
    methods (Access = private)
        function got = check(obj, mW)
            assert(mW >= obj.range_mW(1), 'slmalign:belowRange', ...
                '%.4g mW is below the simulated minimum of %.4g mW.', mW, obj.range_mW(1));
            got = min(mW, obj.range_mW(2));
        end
    end
end
