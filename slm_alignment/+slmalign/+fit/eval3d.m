function out = eval3d(coc, ask)
%EVAL3D Evaluate a CoC made by poly3d: n x 3 in, n x 3 out (function_Eval3DCoC).
    out = [polyvaln(coc.FitX, ask), polyvaln(coc.FitY, ask), polyvaln(coc.FitZ, ask)];
end
