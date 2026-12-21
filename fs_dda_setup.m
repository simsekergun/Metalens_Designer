function S = fs_dda_setup(lam0, n_b, grid, eps_vox, pol_model)
%% FS_DDA_SETUP 
% Discrete-dipole operator on a voxel grid in a homogeneous medium.
%
%   S = fs_dda_setup(lam0, n_b, grid, eps_vox)
%   S = fs_dda_setup(lam0, n_b, grid, eps_vox, pol_model)
%
%   Point dipoles at the centers of a regular voxel grid, coupled by the
%   free-space dyadic Green's function (fs_green_dyadic). The coupling
%   kernel is Toeplitz in x, y and z, so it is stored once as its FFT on a
%   2Nx x 2Ny x 2Nz circulant embedding and applied by fs_dda_matvec in
%   O(N log N). The kernel depends only on the grid and wavelength, so one
%   setup serves every element of a library (fs_dda_activate picks the
%   voxels of each element).
%
%   lam0      - vacuum wavelength [m].
%   n_b       - background refractive index (1 = free space).
%   grid      - struct d, Nx, Ny, Nz, x0, y0, z0 (first voxel center).
%   eps_vox   - Nx x Ny x Nz relative permittivity; voxels equal to n_b^2
%               are background (not unknowns).
%   pol_model - 'LDR' (lattice dispersion relation, default) or 'CMRR'
%               (Clausius-Mossotti with radiative reaction).

    % Constants
    c0 = 2.99792458e8; 
    mu0 = 4e-7 * pi;
    eps0 = 1 / (c0^2 * mu0);

    if nargin < 5 || isempty(pol_model) 
        pol_model = 'LDR'; 
    end
    
    w = 2 * pi * c0 / lam0;
    eps_b = eps0 * n_b^2;
    kb = w * sqrt(mu0 * eps_b);
    d = grid.d; 
    Nx = grid.Nx; 
    Ny = grid.Ny; 
    Nz = grid.Nz;

    % coupling kernel: G at every grid offset, circulant embedding of size 2N
    sz3 = [2 * Nx, 2 * Ny, 2 * Nz];
    co = @(N) [0:N-1, NaN, -(N-1):-1].';
    [ix, iy, iz] = ndgrid(co(Nx), co(Ny), co(Nz));
    valid = isfinite(ix(:)) & isfinite(iy(:)) & isfinite(iz(:)) & ...
        ~(ix(:) == 0 & iy(:) == 0 & iz(:) == 0);
    G = zeros(3, 3, numel(ix));
    G(:, :, valid) = fs_green_dyadic(ix(valid) * d, iy(valid) * d, iz(valid) * d, kb, eps_b);
    comp9 = [1 1; 1 2; 1 3; 2 1; 2 2; 2 3; 3 1; 3 2; 3 3];
    KD = zeros([sz3, 9]);
    for c = 1:9
        KD(:, :, :, c) = fftn(reshape(squeeze(G(comp9(c, 1), comp9(c, 2), :)), sz3));
    end

    S.lam0 = lam0; 
    S.omega = w; 
    S.n_b = n_b; 
    S.eps_b = eps_b; 
    S.kb = kb;
    S.grid = grid; 
    S.polarizability = upper(pol_model);
    S.xs = grid.x0 + (0:Nx-1) * d;
    S.ys = grid.y0 + (0:Ny-1) * d;
    S.zs = grid.z0 + (0:Nz-1) * d;
    S.KD = KD;
    S = fs_dda_activate(S, eps_vox);
end
