classdef SimWorld < handle
    %SIMWORLD A fake rig with a known answer, shared by the Sim* devices.
    %   w = slmalign.hw.SimWorld()           % seed 1
    %   w = slmalign.hw.SimWorld('Seed', 4, 'CamSize', [480 640], 'SISize', [256 256])
    %
    %   It holds the ground truth the alignment is supposed to recover, and the
    %   state the devices change:
    %
    %     slm_to_cam(slm)        SLM (x,y,z) -> camera (row, col, depth um)
    %     efficiency(slm)        diffraction efficiency, 0..1
    %     si_to_cam(r, c, p)     ScanImage pixel on optotune plane p -> camera (row, col)
    %     plane_depth(row,col,p) camera depth (um) of optotune plane p
    %
    %   A thin fluorescent slide sits at the camera's focal plane when the Sutter is
    %   at its reference. A holographic spot focused at depth d excites it when the
    %   Sutter is at d; a ScanImage plane does the same at plane_depth. The camera
    %   sees both. A burn pulse leaves a hole in the slide where a spot was in
    %   focus, and ScanImage stacks show the slide with its holes, sharp on the
    %   plane focused on it.
    %
    %   Simple on purpose -- smooth maps, Gaussian spots, additive noise -- so a
    %   test can say exactly what the right calibration is.

    properties
        cam_size = [480 640]
        si_size = [256 256]
        rng
        % --- state, changed by the devices ---
        sutter_z = 0
        reference_set = false
        slm_coords = zeros(0, 4)
        beam_on = false
        beam_mW = 0
        si_plane = NaN
        holes = zeros(0, 3)       % [cam_row cam_col strength]
        n_pulses = 0
        % --- appearance ---
        bg_level = 4
        noise_sd = 1.5
        spot_gain = 60            % counts per mW per target at efficiency 1
        spot_sigma = 2.2          % px
        spot_z_sigma = 9          % um
        sheet_gain = 60
        sheet_z_sigma = 5         % um
        si_z_sigma = 6            % um, ScanImage depth of focus on the slide
        burn_z_sigma = 12         % um, how far from focus a burn still marks
        burn_energy = 0.5         % mW*s*efficiency for a full-strength hole
    end

    properties (Access = private)
        bank
        sheet_cache               % per-plane depth maps (built in the constructor: a
                                  % handle as a property default is shared by every
                                  % instance)
        slide
    end

    methods
        function obj = SimWorld(varargin)
            p = inputParser;
            p.addParameter('Seed', 1);
            p.addParameter('CamSize', [480 640]);
            p.addParameter('SISize', [256 256]);
            p.parse(varargin{:});
            obj.cam_size = p.Results.CamSize;
            obj.si_size = p.Results.SISize;
            obj.rng = RandStream('mt19937ar', 'Seed', p.Results.Seed);
            obj.sheet_cache = containers.Map('KeyType', 'double', 'ValueType', 'any');
            obj.bank = single(obj.noise_sd * randn(obj.rng, [obj.cam_size 16]));
            sl = imgaussfilt(randn(obj.rng, obj.si_size), 6);
            obj.slide = 1 + 0.4 * sl / max(abs(sl(:)));
        end

        % ---- ground truth ----------------------------------------------------
        function cam = slm_to_cam(~, s)
            x = s(:, 1); y = s(:, 2); z = s(:, 3);
            cam = [25 + 500 * (x - 0.1) + 25 * (x - 0.5) .* (y - 0.5) + 200 * z, ...
                   30 + 680 * (y - 0.1) - 30 * (y - 0.5).^2 + 120 * x .* z, ...
                   18 - 1300 * z + 8 * (x - 0.5) + 6 * (y - 0.5).^2];
        end

        function de = efficiency(~, s)
            de = 0.95 - 1.2 * ((s(:, 1) - 0.5).^2 + (s(:, 2) - 0.5).^2) - 20 * s(:, 3).^2;
            de = max(de, 0.05);
        end

        function [row, col] = si_to_cam(~, r, c, p)
            row = 80 + 1.25 * r + 0.05 * c + 0.04 * p;
            col = 110 - 0.04 * r + 1.6 * c - 0.03 * p;
        end

        function [r, c] = cam_to_si(~, row, col, p)
            A = [1.25 0.05; -0.04 1.6];
            if ~isscalar(p), p = p(:)'; end      % one plane per point, or one for all
            b = [row(:)' - 80 - 0.04 * p; col(:)' - 110 + 0.03 * p];
            rc = A \ b;
            r = reshape(rc(1, :), size(row));
            c = reshape(rc(2, :), size(col));
        end

        function D = plane_depth(~, row, col, p)
            D = -10 + 1.2 * p + 3e-5 * (row - 240).^2 + 0.01 * (col - 320);
        end

        % ---- the camera ---------------------------------------------------------
        function frames = camera_grab(obj, n)
            clean = obj.bg_level * ones(obj.cam_size);
            if obj.beam_on && ~isempty(obj.slm_coords)
                clean = obj.add_spots(clean);
            end
            if isfinite(obj.si_plane)
                clean = clean + obj.sheet(obj.si_plane);
            end
            frames = zeros([obj.cam_size n], 'uint8');
            k0 = randi(obj.rng, 16);
            for k = 1:n
                frames(:, :, k) = uint8(clean + double(obj.bank(:, :, mod(k0 + k, 16) + 1)));
            end
        end

        % ---- the laser ------------------------------------------------------------
        function pulse(obj, mW, seconds)
            %PULSE A burn: holes where the displayed spots are in focus on the slide.
            obj.n_pulses = obj.n_pulses + 1;
            s = obj.slm_coords;
            if isempty(s), return; end
            cam = obj.slm_to_cam(s(:, 1:3));
            de = obj.efficiency(s(:, 1:3));
            per = mW / size(s, 1);
            focus = exp(-(obj.sutter_z - cam(:, 3)).^2 / (2 * obj.burn_z_sigma^2));
            strength = min(1, per .* de * seconds / obj.burn_energy) .* focus;
            keep = strength > 0.05;
            obj.holes = [obj.holes; cam(keep, 1:2) strength(keep)];
        end

        % ---- ScanImage ------------------------------------------------------------
        function S = si_stack(obj, planes, volumes)
            %SI_STACK The slide, with its holes, through the given optotune planes.
            [C, R] = meshgrid(1:obj.si_size(2), 1:obj.si_size(1));
            S = zeros([obj.si_size numel(planes) volumes]);
            for k = 1:numel(planes)
                p = planes(k);
                [row, col] = obj.si_to_cam(R, C, p);
                focus = exp(-(obj.sutter_z - obj.plane_depth(row, col, p)).^2 / (2 * obj.si_z_sigma^2));
                dark = zeros(obj.si_size);
                if ~isempty(obj.holes)
                    [hr, hc] = obj.cam_to_si(obj.holes(:, 1), obj.holes(:, 2), p);
                    for h = 1:numel(hr)
                        dark = local_add_blob(dark, hr(h), hc(h), obj.holes(h, 3), 1.8);
                    end
                end
                img = 20 + 100 * focus .* obj.slide .* (1 - min(dark, 0.95));
                for v = 1:volumes
                    S(:, :, k, v) = img + 4 * randn(obj.rng, obj.si_size);
                end
            end
        end
    end

    methods (Access = private)
        function img = add_spots(obj, img)
            s = obj.slm_coords;
            cam = obj.slm_to_cam(s(:, 1:3));
            de = obj.efficiency(s(:, 1:3));
            per = obj.beam_mW / size(s, 1);
            for k = 1:size(s, 1)
                a = obj.spot_gain * per * de(k) * ...
                    exp(-(obj.sutter_z - cam(k, 3))^2 / (2 * obj.spot_z_sigma^2));
                img = local_add_blob(img, cam(k, 1), cam(k, 2), a, obj.spot_sigma);
            end
        end

        function s = sheet(obj, p)
            if ~isKey(obj.sheet_cache, p)
                [C, R] = meshgrid(1:obj.cam_size(2), 1:obj.cam_size(1));
                [r, c] = obj.cam_to_si(R, C, p);
                in = r >= 1 & r <= obj.si_size(1) & c >= 1 & c <= obj.si_size(2);
                obj.sheet_cache(p) = struct('D', obj.plane_depth(R, C, p), 'in', in);
            end
            q = obj.sheet_cache(p);
            s = obj.sheet_gain * exp(-(obj.sutter_z - q.D).^2 / (2 * obj.sheet_z_sigma^2)) .* q.in;
        end
    end
end

function img = local_add_blob(img, r0, c0, a, sig)
    w = ceil(4 * sig);
    rr = max(1, floor(r0) - w):min(size(img, 1), ceil(r0) + w);
    cc = max(1, floor(c0) - w):min(size(img, 2), ceil(c0) + w);
    if isempty(rr) || isempty(cc), return; end
    [C, R] = meshgrid(cc, rr);
    img(rr, cc) = img(rr, cc) + a * exp(-((R - r0).^2 + (C - c0).^2) / (2 * sig^2));
end
