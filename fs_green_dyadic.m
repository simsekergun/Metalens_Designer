function G = fs_green_dyadic(dx, dy, dz, k, eps_b)
%% FS_GREEN_DYADIC 
% Field of a point dipole in a homogeneous medium.
%
%   G = fs_green_dyadic(dx, dy, dz, k, eps_b)
%
%   E(r) = G(r - r') * p for a dipole p at r', time dependence exp(+1i*w*t):
%
%     G = [ (k^2 phi + D) I + R R^T C ] / eps_b,
%     phi = exp(-1i k R) / (4 pi R),
%     D   = -(1 + 1i k R) exp(-1i k R) / (4 pi R^3),
%     C   = (-k^2 + 3 (1 + 1i k R) / R^2) exp(-1i k R) / (4 pi R^3).
%
%   dx, dy, dz - observation minus source coordinates [m], vectors of length M.
%   k          - wavenumber in the background; eps_b - its permittivity [F/m].
%   G          - 3 x 3 x M. R = 0 gives NaN.

    dx = dx(:).'; 
    dy = dy(:).'; 
    dz = dz(:).';
    M = numel(dx);
    R2 = dx.^2 + dy.^2 + dz.^2; 
    R = sqrt(R2);
    ex = exp(-1i * k * R);
    phi = ex ./ (4 * pi * R);
    D = -(1 + 1i * k * R) .* ex ./ (4 * pi * R2 .* R);
    C = (-k^2 + 3 * (1 + 1i * k * R) ./ R2) .* ex ./ (4 * pi * R2 .* R);
    diagv = (k^2 * phi + D) / eps_b;
    C = C / eps_b;
    G = zeros(3, 3, M);
    G(1, 1, :) = diagv + dx.^2 .* C;
    G(2, 2, :) = diagv + dy.^2 .* C;
    G(3, 3, :) = diagv + dz.^2 .* C;
    G(1, 2, :) = dx .* dy .* C; G(2, 1, :) = G(1, 2, :);
    G(1, 3, :) = dx .* dz .* C; G(3, 1, :) = G(1, 3, :);
    G(2, 3, :) = dy .* dz .* C; G(3, 2, :) = G(2, 3, :);
    G(:, :, R == 0) = NaN;
end
