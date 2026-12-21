function y = fs_dda_matvec(S, u)
%% FS_DDA_MATVEC 
% Apply the DDA operator (I - G*alpha) with FFT convolutions.
%
%   y = fs_dda_matvec(S, u)
%
%   u is the exciting field at the active voxels, stacked [ux; uy; uz]
%   (3*Na x 1). The dipoles are p = alpha .* u and
%       y_i = u_i - sum_{j ~= i} G(r_i - r_j) p_j.

    g = S.grid; 
    Nx = g.Nx; 
    Ny = g.Ny; 
    Nz = g.Nz;
    Na = numel(S.idx);
    u = u(:);
    p = [S.alpha; S.alpha; S.alpha] .* u;
    sz3 = [2 * Nx, 2 * Ny, 2 * Nz];
    Pf = zeros([sz3, 3]);
    for c = 1:3
        Pc = zeros(Nx, Ny, Nz);
        Pc(S.idx) = p((c - 1) * Na + (1:Na));
        Pf(:, :, :, c) = fftn(Pc, sz3);
    end
    map9 = [1 2 3; 4 5 6; 7 8 9];
    Ec = zeros(3 * Na, 1);
    for a = 1:3
        acc = zeros(sz3);
        for b = 1:3
            acc = acc + S.KD(:, :, :, map9(a, b)) .* Pf(:, :, :, b);
        end
        tmp = ifftn(acc);
        tmp = tmp(1:Nx, 1:Ny, 1:Nz);
        Ec((a - 1) * Na + (1:Na)) = tmp(S.idx);
    end
    y = u - Ec;
end
