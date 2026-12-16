function [value, depth, fwhm] = gauss_peak(z, v)
%GAUSS_PEAK Peak of a 1D profile by a single-Gaussian fit (old fit(...,'gauss1')).
%   [value, depth, fwhm] = slmalign.fit.gauss_peak(z, v)
%
%   gauss1 is a*exp(-((z-b)/c)^2), so sigma = c/sqrt(2) and FWHM =
%   2*sqrt(2*ln2)*sigma -- the old scripts' formula. NaN for all three when the
%   fit fails or there are too few finite points, which the callers exclude.
    value = NaN; depth = NaN; fwhm = NaN;
    z = double(z(:)); v = double(v(:));
    ok = isfinite(z) & isfinite(v);
    if sum(ok) < 4 || all(v(ok) == v(find(ok, 1)))
        return
    end
    try
        ff = fit(z(ok), v(ok), 'gauss1');
        value = ff.a1;
        depth = ff.b1;
        fwhm = 2 * sqrt(2 * log(2)) * ff.c1 / sqrt(2);
    catch
    end
end
