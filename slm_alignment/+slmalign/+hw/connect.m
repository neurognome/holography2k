function hw = connect(cfg, varargin)
%CONNECT Open the alignment's devices, real or simulated.
%   hw = slmalign.hw.connect(cfg)                          % everything, on the rig
%   hw = slmalign.hw.connect(cfg, 'Simulate', true)        % a SimWorld instead
%   hw = slmalign.hw.connect(cfg, 'Only', {'camera'}, 'Into', hw)   % one more device
%
%   hw has one field per device -- camera, stage, slm, power, si -- each with the
%   same interface real or simulated, plus .simulated and (simulated) .world.
%   A device that is already in 'Into' is left alone, so the GUI can connect
%   them one at a time and retry the one that failed.
%
%   On the rig: the Basler, the Sutter on rig.serial.sutter, the SLM for
%   cfg.wavelength (borrowed from a running holo listener if there is one), and
%   clients for the DAQ power and ScanImage services. The two services are not
%   contacted here; Session opens them when a stage first needs them.
    p = inputParser;
    p.addParameter('Simulate', false);
    p.addParameter('Only', {'camera', 'stage', 'slm', 'power', 'si'});
    p.addParameter('Into', struct());
    p.addParameter('World', []);
    p.parse(varargin{:});
    hw = p.Results.Into;
    sim = logical(p.Results.Simulate);
    hw.simulated = sim;
    if sim
        if ~isempty(p.Results.World)
            hw.world = p.Results.World;
        elseif ~isfield(hw, 'world') || isempty(hw.world)
            hw.world = slmalign.hw.SimWorld();
        end
    end
    for name = cellstr(p.Results.Only)
        n = name{1};
        if isfield(hw, n) && ~isempty(hw.(n)), continue; end
        if sim
            w = hw.world;
            switch n
                case 'camera', hw.camera = slmalign.hw.SimCamera(w);
                case 'stage',  hw.stage = slmalign.hw.SimStage(w);
                case 'slm',    hw.slm = slmalign.hw.SimSLM(w, cfg.wavelength);
                case 'power',  hw.power = slmalign.hw.SimPower(w);
                case 'si',     hw.si = slmalign.hw.SimScanImage(w);
            end
        else
            switch n
                case 'camera'
                    hw.camera = slmalign.hw.BaslerCamera();
                case 'stage'
                    hw.stage = slmalign.hw.SutterStage(local_rig('serial.sutter.port', 'COM3'), ...
                        local_rig('serial.sutter.baud', 9600));
                case 'slm'
                    hw.slm = slmalign.hw.SLMDevice(cfg.wavelength, cfg.compile.cgh_method);
                case 'power'
                    hw.power = slmalign.hw.PowerClient(cfg.timeout.daq);
                case 'si'
                    hw.si = slmalign.hw.ScanImageClient(cfg.timeout.si);
            end
        end
    end
end

function v = local_rig(path, fallback)
    try
        v = rig_remote_get(path, fallback);
    catch
        v = fallback;
    end
end
