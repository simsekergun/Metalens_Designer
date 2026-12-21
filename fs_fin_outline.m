function [bx, by] = fs_fin_outline(fins, alpha, xc0, yc0)
%% FS_FIN_OUTLINE 
% Exact outlines of the fins of an element (for plotting).
%
%   [bx, by] = fs_fin_outline(fins, alpha)
%   [bx, by] = fs_fin_outline(fins, alpha, xc0, yc0)
%
%   fins  - [l1 w1 l2 w2 gap] [m] (as in fs_fin_voxels); alpha - rotation [rad];
%   xc0, yc0 - cell center (default 0).
%   bx, by - cells of closed 1 x 5 polygons, one per fin [m].

    if nargin < 3, xc0 = 0; end
    if nargin < 4, yc0 = 0; end
    l1 = fins(1); 
    w1 = fins(2); 
    l2 = fins(3); 
    w2 = fins(4); 
    g = fins(5);
    if l2 > 0
        wt = w1 + g + w2; 
        xc = [-wt / 2 + w1 / 2, wt / 2 - w2 / 2]; 
        Lf = [l1 l2]; Wf = [w1 w2];
    else
        xc = 0; 
        Lf = l1; 
        Wf = w1;
    end
    ca = cos(alpha); 
    sa = sin(alpha);
    bx = cell(1, numel(Lf)); 
    by = bx;
    for f = 1:numel(Lf)
        xr = xc(f) + Wf(f) / 2 * [-1 1 1 -1 -1]; 
        yr = Lf(f) / 2 * [-1 -1 1 1 -1];
        bx{f} = xc0 + ca * xr - sa * yr; 
        by{f} = yc0 + sa * xr + ca * yr;
    end
end
