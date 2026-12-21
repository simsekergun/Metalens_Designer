function elems = fs_element_list(cfg)
%FS_ELEMENT_LIST Nanofin elements of the library, one row [l1 w1 l2 w2 gap] in metres.
%
%   elems = fs_element_list(cfg)
%
%   l = fin length (along y before rotation), w = width (along x); l2 = 0 is a
%   single fin. Every element fits in the circle inscribed in the cell, so it
%   can be rotated to any angle without leaving the cell, and every fin edge
%   lies on the voxel grid (the voxel model holds the exact shape).
%
%   'quick' (d = 20 nm): widths 40-160 nm, lengths 120-360 nm in 40 nm steps,
%                        28 single + 72 double elements.
%   'full'  (d = 10 nm): widths 40-170 nm, lengths 100-260 nm in 10-20 nm steps
%                        (the sizes of Chen et al. 2018); a random subset of
%                        cfg.nmax elements is kept with rng(1). 

g = cfg.gap * 1e9;
E = [];
D = [];
switch cfg.preset
    case 'quick'
        for w = [40 80 120 160]
            for l = 120:40:360
                if hypot(w / 2, l / 2) <= 200
                    E(end+1, :) = [l w 0 0 0];
                end
            end
        end
        ws = 60:20:160;
        ls = 120:40:360;
        for w1 = ws
            for w2 = ws
                if mod(w1 + w2, 40) ~= 20
                    continue
                end
                Wt = w1 + w2 + g;
                for l1 = ls
                    for l2 = ls
                        if hypot(Wt / 2, max(l1, l2) / 2) > 200
                            continue
                        end
                        if w1 > w2 || (w1 == w2 && l1 > l2)
                            continue
                        end   % mirror duplicates
                        D(end+1, :) = [l1 w1 l2 w2 g];
                    end
                end
            end
        end
        nd_keep = 72;
        if size(D, 1) > nd_keep
            D = D(round(linspace(1, size(D, 1), nd_keep)), :);
        end
    case 'full'
        for w = 40:20:160
            for l = 100:20:260
                if hypot(w / 2, l / 2) <= 200, E(end+1, :) = [l w 0 0 0]; end
            end
        end
        for w1 = 40:10:170
            for w2 = 40:10:170
                Wt = w1 + w2 + g;
                if mod(Wt, 20) ~= 0
                    continue;
                end            % outer edges on the grid
                for l1 = 100:20:260, for l2 = 100:20:260
                        if hypot(Wt / 2, max(l1, l2) / 2) > 200
                            continue;
                        end
                        if w1 > w2 || (w1 == w2 && l1 > l2)
                            continue;
                        end
                        D(end+1, :) = [l1 w1 l2 w2 g];
                end
                end
            end
        end
        rng(1);
        if size(D, 1) + size(E, 1) > cfg.nmax
            D = D(sort(randperm(size(D, 1), cfg.nmax - size(E, 1))), :);
        end
end
elems = [E; D] * 1e-9;
end
