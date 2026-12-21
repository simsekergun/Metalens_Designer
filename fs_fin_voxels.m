function eps_vox = fs_fin_voxels(fins, alpha, d, P, h, eps_fin, eps_bg, nsub)
%% FS_FIN_VOXELS 
% Voxel permittivity of a one- or two-fin element in one lattice cell.
%
%   eps_vox = fs_fin_voxels(fins, alpha, d, P, h, eps_fin, eps_bg)
%   eps_vox = fs_fin_voxels(fins, alpha, d, P, h, eps_fin, eps_bg, nsub)
%
%   fins    - [l1 w1 l2 w2 gap] [m]; l2 = 0 for a single fin. The pair (total
%             width w1 + gap + w2) is centerd in the cell; lengths along y.
%   alpha   - rotation of the element about z [rad].
%   d       - voxel edge; P and h must be integer multiples of d.
%   eps_fin, eps_bg - relative permittivity of the fins and the background.
%   nsub    - sub-samples per voxel edge (default 4); a voxel is filled when
%             more than half of its sub-samples lie inside a fin.
%
%   eps_vox is Nc x Nc x Nz (Nc = P/d, Nz = h/d); the fins stand on z = 0.

    if nargin < 8 || isempty(nsub) 
        nsub = 4; 
    end
    Nc = round(P / d); 
    Nz = round(h / d);
    if abs(Nc * d - P) > 1e-3 * d || abs(Nz * d - h) > 1e-3 * d
        error('fs_fin_voxels: P and h must be integer multiples of d.');
    end
    l1 = fins(1); 
    w1 = fins(2); 
    l2 = fins(3); 
    w2 = fins(4); 
    g = fins(5);
    if l2 > 0
        wt = w1 + g + w2;
        xc = [-wt / 2 + w1 / 2, wt / 2 - w2 / 2];    % fin centers before rotation
        L = [l1, l2]; W = [w1, w2];
    else
        xc = 0; L = l1; W = w1;
    end
    c = ((1:Nc) - (Nc + 1) / 2) * d;
    s = ((1:nsub) - (nsub + 1) / 2) * d / nsub;
    [X, Y] = ndgrid(c, c);
    fill = zeros(Nc);
    ca = cos(alpha); 
    sa = sin(alpha);
    for a = 1:nsub
        for b = 1:nsub
            xs = X + s(a); 
            ys = Y + s(b);
            xr = ca * xs + sa * ys;  
            yr = -sa * xs + ca * ys;   % back into the fin frame
            in = false(Nc);
            for f = 1:numel(L)
                in = in | (abs(xr - xc(f)) <= W(f) / 2 & abs(yr) <= L(f) / 2);
            end
            fill = fill + in;
        end
    end
    fill = fill / nsub^2;
    e2 = eps_bg * ones(Nc); e2(fill > 0.5) = eps_fin;
    eps_vox = repmat(e2, [1, 1, Nz]);
end
