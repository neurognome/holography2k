classdef BaslerCamera < handle
    %BASLERCAMERA The alignment's camera interface over bascam.
    %   cam.grab(n) -> H x W x n uint8, always 3-D (bascam returns H x W for n=1).
    %   Same interface as SimCamera.
    properties
        bas
        frame_size
        max_value = 255
    end
    methods
        function obj = BaslerCamera()
            obj.bas = bascam();
            obj.bas.start();
            f = obj.bas.grab(1);
            obj.frame_size = [size(f, 1) size(f, 2)];
            obj.max_value = double(obj.bas.camMax);
        end
        function frames = grab(obj, n)
            frames = obj.bas.grab(n);
            if ismatrix(frames)
                frames = reshape(frames, size(frames, 1), size(frames, 2), 1);
            end
        end
        function close(obj)
            try, obj.bas.stop(); catch, end
            try, delete(obj.bas); catch, end
        end
    end
end
