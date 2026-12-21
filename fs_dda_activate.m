function S = fs_dda_activate(S, eps_vox)
%% FS_DDA_ACTIVATE 
% Set the scatterer (active voxels and polarizabilities) of a DDA operator.
%
%   S = fs_dda_activate(S, eps_vox)
%
%   Keeps the grid and coupling kernel of S (fs_dda_setup) and replaces the
%   scatterer by eps_vox (Nx x Ny x Nz relative permittivity). Voxels equal
%   to the background n_b^2 are not unknowns. Fields set: mask, idx, r
%   (Na x 3 positions), alpha (Na x 1 polarizabilities [C m^2/V]), n_unknowns.

    g = S.grid; 
    d = g.d; 
    n2b = S.n_b^2;
    mask = abs(eps_vox - n2b) > 1e-12 * n2b;
    idx = find(mask);
    m2 = eps_vox(idx) / n2b;                       % relative to the background
    aG = (3 * d^3 / (4 * pi)) * (m2 - 1) ./ (m2 + 2);
    kd = S.kb * d;
    switch S.polarizability
        case 'CMRR'
            corr = (2 / 3) * 1i * kd^3;
        case 'LDR'                                % Draine & Goodman 1993, normal incidence
            b1 = -1.8915316; 
            b2 = 0.1648469;
            corr = (b1 + m2 * b2) * kd^2 + (2 / 3) * 1i * kd^3;
        otherwise
            error('fs_dda_activate: unknown polarizability model %s.', S.polarizability);
    end
    aG = aG ./ (1 + (aG / d^3) .* corr);
    S.mask = mask; 
    S.idx = idx;
    S.alpha = 4 * pi * S.eps_b * aG(:);
    [I, J, K] = ind2sub([g.Nx, g.Ny, g.Nz], idx);
    S.r = [S.xs(I).', S.ys(J).', S.zs(K).'];
    S.n_unknowns = 3 * numel(idx);
end
