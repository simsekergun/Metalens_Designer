function K = fs_characterize(lam, C, lam_d, band)
%% FS_CHARACTERIZE 
% Phase, group delay and selection of the library elements.
%
%   K = fs_characterize(lam, C)
%   K = fs_characterize(lam, C, lam_d, band)
%
%   lam   - 1 x nl wavelengths [m];  C - ne x nl cross-polarized amplitudes.
%   lam_d - design wavelength (default 530 nm); band - [min max] fit band
%           (default [470 590] nm). The unwrapped phase of each element over
%           the band is fitted linearly in angular frequency:
%     K.gd    - group delay -d(phase)/d(omega) [s]
%     K.psi_d - fitted phase at lam_d [rad]
%     K.r2    - R^2 of the linear fit
%     K.eff   - relative conversion (mean |C| over the band)^2 / max
%     K.ok    - selection rule of Chen et al. 2018: R^2 > 0.99, eff > 0.05
%   Elements with non-finite C (failed solves) get ok = false.

    c0 = 2.99792458e8;

    if nargin < 3 || isempty(lam_d) 
        lam_d = 530e-9; 
    end
    if nargin < 4 || isempty(band) 
        band = [470e-9 590e-9]; 
    end
    
    lam = lam(:).';
    w = 2 * pi * c0 ./ lam; 
    w_d = 2 * pi * c0 / lam_d;
    ws = (w - w_d) * 1e-15;                          % scaled: keeps polyfit well conditioned
    sel = lam >= band(1) - 1e-12 & lam <= band(2) + 1e-12;
    ne = size(C, 1);
    pf = nan(ne, 2); 
    r2 = zeros(ne, 1);
    bad = any(~isfinite(C(:, sel)), 2);
    for e = find(~bad).'
        ph = unwrap(angle(C(e, sel)));
        pf(e, :) = polyfit(ws(sel), ph, 1);
        fit = polyval(pf(e, :), ws(sel));
        r2(e) = 1 - sum((ph - fit).^2) / max(sum((ph - mean(ph)).^2), eps);
    end
    amp = mean(abs(C(:, sel)), 2); amp(bad) = 0;
    K.gd = -pf(:, 1) * 1e-15;
    K.psi_d = pf(:, 2);
    K.r2 = r2;
    K.eff = (amp / max(amp)).^2;
    K.ok = ~bad & r2 > 0.99 & K.eff > 0.05;
    K.lam_d = lam_d;
end
