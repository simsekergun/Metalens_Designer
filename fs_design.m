function D = fs_design(R, F, K, kind, single, P)
%% FS_DESIGN 
% Metalens layout from a characterized element library.
%
%   D = fs_design(R, F, K, 'achromatic')
%   D = fs_design(R, F, K, 'diffractive', single)
%   D = fs_design(..., P)
%
%   R, F   - lens radius and focal length at the design wavelength K.lam_d [m].
%   K      - from fs_characterize.
%   kind   - 'achromatic': each lattice site gets the usable element whose
%            group delay best matches GD_top - L(r)/c, with
%            L(r) = sqrt(r^2 + F^2) - F and GD_top chosen to minimize the
%            mean mismatch. 'diffractive': element 'single' everywhere.
%   P      - lattice period (default 400 nm).
%   In both cases the geometric phase 2*alpha = k_d L(r) - psi_d(element)
%   completes the phase at the design wavelength.
%
%   D: X, Y (site positions), L, el (element index per site), two_alpha,
%      gd_top, mismatch (mean |group-delay error| [s]), R, F.

    
    c0 = 2.99792458e8;

    if nargin < 6 || isempty(P) 
        P = 400e-9; 
    end
    
    n = ceil(R / P); 
    [X, Y] = ndgrid((-n:n) * P);
    m = X.^2 + Y.^2 <= R^2; 
    X = X(m); 
    Y = Y(m);
    L = sqrt(X.^2 + Y.^2 + F^2) - F;
    if strcmp(kind, 'achromatic')
        cand = find(K.ok); 
        best = inf; 
        el = []; 
        gtop = NaN;
        for top = linspace(min(K.gd(cand)), max(K.gd(cand)), 120)
            req = top - L / c0;
            [dv, j] = min(abs(K.gd(cand).' - req), [], 2);
            if mean(dv) < best 
                best = mean(dv); 
                el = cand(j); 
                gtop = top; 
            end
        end
    else
        el = single * ones(size(X)); gtop = NaN; best = NaN;
    end
    el = el(:);
    D = struct('X', X, 'Y', Y, 'L', L, 'el', el, 'two_alpha', 2 * pi / K.lam_d * L - K.psi_d(el), ...
        'gd_top', gtop, 'mismatch', best, 'R', R, 'F', F);
end
