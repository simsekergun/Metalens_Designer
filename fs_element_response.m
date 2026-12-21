function [jxx, jyy] = fs_element_response(S0, fins, eps_fin, cfg)
%% FS_ELEMENT_RESPONSE 
% Forward transmission of one nanofin element for x and y polarization.
%
%   [jxx, jyy] = fs_element_response(S0, fins, eps_fin, cfg)
%
%   S0      - DDA operator of the full cell at this wavelength (fs_dda_setup).
%   fins    - element [l1 w1 l2 w2 gap] (fs_element_list).
%   eps_fin - relative permittivity of TiO2 at this wavelength.
%   The element (rotation 0) is lit from below at normal incidence by a unit
%   plane wave E = e exp(-1i k z), e = x or y; jxx and jyy are the co-polarized
%   forward (+z) far-field amplitudes of the scattered field [V]. The element's
%   contribution to the circularly cross-polarized beam is (jyy - jxx)/2; the
%   geometric (Pancharatnam-Berry) phase 2*alpha of a rotated element is
%   applied later in fs_design.

    epsv = fs_fin_voxels(fins, 0, cfg.d, cfg.P, cfg.h, eps_fin, cfg.n_b^2);
    S = fs_dda_activate(S0, epsv);
    ph = exp(-1i * S.kb * S.r(:, 3)).';
    z = zeros(size(ph));
    px = fs_dda_solve(S, [ph; z; z], cfg.tol);
    py = fs_dda_solve(S, [z; ph; z], cfg.tol);
    Fx = fs_farfield(S, px, [0; 0; 1]);
    Fy = fs_farfield(S, py, [0; 0; 1]);
    jxx = Fx(1); 
    jyy = Fy(2);
end
