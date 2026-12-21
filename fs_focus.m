function Fz = fs_focus(D, C, lam, lam_show, span)
%% FS_FOCUS 
% Focal length, focal-plane profiles and Strehl-like ratio of a metalens.
%
%   Fz = fs_focus(D, C, lam, lam_show, span)
%
%   D        - layout (fs_design).
%   C        - ne x nl element amplitudes; lam - 1 x nl library wavelengths.
%   lam_show - wavelengths to evaluate (must be in lam).
%   span     - half width of the focal-plane profile [m].
%   The field behind the lens is the Rayleigh-Sommerfeld sum of the element
%   fields (no coupling between neighbouring elements). The focus is the
%   on-axis intensity peak (parabolic refinement) searched over 0.6F-1.4F;
%   profiles are taken along x in the focal plane of the first wavelength.
%
%   Fz: zf (focal lengths), shift (zf/F - 1), zp (profile plane), x, prof
%   (normalized), airy (Airy pattern of the same aperture), S (peak /
%   perfectly phased peak), fwhm, airy_fwhm, lam.

    il = arrayfun(@(l) find(abs(lam - l) < 1e-12, 1), lam_show);
    zs = linspace(0.6, 1.4, 161) * D.F;
    nq = numel(il);
    zf = zeros(1, nq);
    for q = 1:nq
        I = abs(rs_field(D, C(:, il(q)), lam(il(q)), 0 * zs, 0 * zs, zs)).^2;
        [~, j] = max(I);
        if j > 1 && j < numel(zs)
            dz = zs(2) - zs(1);
            zf(q) = zs(j) + 0.5 * dz * (I(j-1) - I(j+1)) / (I(j-1) - 2 * I(j) + I(j+1));
        else
            zf(q) = zs(j);
        end
    end
    zp = zf(1);
    x = linspace(-span, span, 241);
    prof = zeros(nq, numel(x)); 
    airy = prof; 
    S = zeros(1, nq); 
    fw = S; 
    afw = S;
    NAe = D.R / sqrt(D.R^2 + zp^2);
    for q = 1:nq
        I = abs(rs_field(D, C(:, il(q)), lam(il(q)), x, 0 * x, zp + 0 * x)).^2;
        a = abs(C(D.el, il(q))); Rr = sqrt(D.X.^2 + D.Y.^2 + zp^2);
        S(q) = I((numel(x) + 1) / 2) / sum(a .* zp ./ Rr.^2)^2;
        prof(q, :) = I / max(I);
        above = x(prof(q, :) >= 0.5); 
        fw(q) = max(above) - min(above);
        v = 2 * pi / lam(il(q)) * NAe * abs(x);
        A = ones(size(v)); nz = v > 0; 
        A(nz) = (2 * besselj(1, v(nz)) ./ v(nz)).^2;
        airy(q, :) = A; 
        afw(q) = 0.514 * lam(il(q)) / NAe;
    end
    Fz = struct('zf', zf, 'shift', zf / D.F - 1, 'zp', zp, 'x', x, 'prof', prof, 'airy', airy, ...
        'S', S, 'fwhm', fw, 'airy_fwhm', afw, 'lam', lam(il));
end

function E = rs_field(D, Clam, lam, xo, yo, zo)
    % Rayleigh-Sommerfeld sum over the lattice sites, in chunks to bound memory
    k = 2 * pi / lam;
    a = Clam(D.el) .* exp(1i * D.two_alpha);
    xo = xo(:); yo = yo(:); zo = zo(:);
    E = zeros(numel(xo), 1);
    ch = 4000;
    for s = 1:ch:numel(D.X)
        k2 = s:min(s + ch - 1, numel(D.X));
        R = sqrt((xo - D.X(k2).').^2 + (yo - D.Y(k2).').^2 + zo.^2);
        E = E + (exp(-1i * k * R) .* (zo ./ R) ./ R) * a(k2);
    end
end
