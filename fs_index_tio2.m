function n = fs_index_tio2(lam)
%% FS_INDEX_TIO2 
% Refractive index of ALD TiO2 in the visible (lossless below the gap).
%
%   n = fs_index_tio2(lam)      lam in metres (scalar or vector)
%
%   Tauc-Lorentz model of Devlin et al., PNAS 113, 10473 (2016), Table S1
%   (A = 422.4 eV, E0 = 3.819 eV, C = 1.434 eV, Eg = 3.456 eV). The paper gives
%   no eps_inf; eps_inf = 2.133 reproduces its n = 2.34 at 750 nm (and gives
%   n = 2.64 at 400 nm, paper 2.63). eps1 follows from a numerical
%   Kramers-Kronig integral (eps2 = 0 below the gap, so no principal value).

    A = 422.4; 
    E0 = 3.819; 
    C = 1.434; 
    Eg = 3.456; 
    einf = 2.133;
    xi = linspace(Eg, 80, 400001);
    e2 = A * E0 * C * (xi - Eg).^2 ./ ((xi.^2 - E0^2).^2 + C^2 * xi.^2) ./ xi;
    E = 1239.842 ./ (lam * 1e9);                 % photon energy [eV]
    n = zeros(size(lam));
    for k = 1:numel(lam)
        n(k) = sqrt(einf + 2 / pi * trapz(xi, xi .* e2 ./ (xi.^2 - E(k)^2)));
    end
end
