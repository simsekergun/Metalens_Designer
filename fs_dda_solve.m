function [p, u, info] = fs_dda_solve(S, Einc, tol, restart, maxit)
%% FS_DDA_SOLVE 
% Solve the DDA system (I - G*alpha) u = Einc with GMRES.
%
%   [p, u, info] = fs_dda_solve(S, Einc)
%   [p, u, info] = fs_dda_solve(S, Einc, tol, restart, maxit)
%
%   Einc - incident field at the active voxels S.r, 3 x Na.
%   tol (1e-6), restart (60), maxit (20 outer cycles) - GMRES settings.
%   p    - 3 x Na dipole moments [C m];  u - 3 x Na exciting field [V/m].
%   info - flag, relres, iter.

    if nargin < 3 || isempty(tol), tol = 1e-6; end
    if nargin < 4 || isempty(restart), restart = 60; end
    if nargin < 5 || isempty(maxit), maxit = 20; end
    Na = numel(S.idx);
    b = reshape(Einc.', [], 1);
    [x, flag, relres, iter] = gmres(@(v) fs_dda_matvec(S, v), b, restart, tol, maxit, [], [], b);
    if flag ~= 0
        warning('fs_dda_solve:gmres', 'GMRES flag %d, relative residual %.2e', flag, relres);
    end
    info = struct('flag', flag, 'relres', relres, 'iter', iter);
    u = reshape(x, Na, 3).';
    p = u .* S.alpha(:).';
end
