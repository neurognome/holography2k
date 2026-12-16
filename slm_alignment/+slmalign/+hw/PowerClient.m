classdef PowerClient < handle
    %POWERCLIENT Laser power from ScopeController on the DAQ (AlignPowerService).
    %   Same interface as SimPower. Every call blocks until the DAQ acks, so a
    %   frame grabbed after beam_on returns is taken with the beam open.
    properties
        rpc
        wavelength = []
        range_mW = []
        timeout = 10
        last = []           % last ack, for the GUI's status line
    end
    methods
        function obj = PowerClient(timeout)
            if nargin >= 1 && ~isempty(timeout), obj.timeout = timeout; end
            obj.rpc = HoloRPCClient('align_daq', 'Service', 'the DAQ power service', ...
                'StartHint', 'ScopeController on the DAQ computer');
        end
        function [ok, info, why] = ping(obj)
            [ok, info, why] = obj.rpc.ping(3);
        end
        function r = open(obj, wavelength, session)
            r = obj.rpc.call('open_session', struct('wavelength', wavelength, ...
                'session', session), obj.timeout);
            obj.wavelength = wavelength;
            obj.range_mW = [r.min_mW r.max_mW];
        end
        function r = beam_on(obj, mW, max_on_s)
            r = obj.rpc.call('beam_on', struct('mW', mW, 'max_on_s', max_on_s), obj.timeout);
            obj.last = r;
        end
        function beam_off(obj)
            obj.last = obj.rpc.call('beam_off', struct(), obj.timeout);
        end
        function r = pulse(obj, mW, seconds)
            r = obj.rpc.call('pulse', struct('mW', mW, 'seconds', seconds), obj.timeout + seconds);
            obj.last = r;
        end
        function close(obj)
            try, obj.rpc.call('close_session', struct(), obj.timeout); catch, end
        end
    end
end
