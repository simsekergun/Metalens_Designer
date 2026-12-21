function L = fs_build_library(cfg)
%% FS_BUILD_LIBRARY 
% Compute the nanofin element library in free space.
%
%   L = fs_build_library(cfg)
%
%   For every element of fs_element_list(cfg) and every wavelength cfg.lam,
%   solves the DDA problem of the isolated element (fs_element_response) and
%   stores the forward co-polarized amplitudes Jxx, Jyy and the
%   cross-polarized (circular conversion) amplitude C = (Jyy - Jxx)/2.
%   The coupling kernel is built once per wavelength and reused for all
%   elements.
%
%   With cfg.cache = true the library is saved to cfg.cachefile every
%   cfg.checkpoint elements and the run resumes from that file if it exists
%   (and was made with the same settings). Nothing else is read from disk.
%
%   L: lam, elems, C, Jxx, Jyy, n_tio2, done, cfg.

    elems = fs_element_list(cfg);
    ne = size(elems, 1); 
    nl = numel(cfg.lam);
    fprintf('free-space library (%s): %d elements, %d wavelengths, d = %.0f nm, n_b = %.2f\n', ...
        cfg.preset, ne, nl, cfg.d * 1e9, cfg.n_b);
    sig = [cfg.d, cfg.P, cfg.h, cfg.n_b, cfg.tol, cfg.lam];

    L = struct('lam', cfg.lam, 'elems', elems, 'C', zeros(ne, nl), 'Jxx', zeros(ne, nl), ...
        'Jyy', zeros(ne, nl), 'n_tio2', fs_index_tio2(cfg.lam), 'done', false(1, nl), ...
        'part', [], 'sig', sig);
    if cfg.cache
        if ~exist(cfg.outdir, 'dir'), mkdir(cfg.outdir); end
        if exist(cfg.cachefile, 'file')
            R = load(cfg.cachefile); R = R.L;
            if isequal(size(R.elems), size(elems)) && max(abs(R.elems(:) - elems(:))) < 1e-12 ...
                    && isequal(size(R.sig), size(sig)) && max(abs(R.sig - sig) ./ max(abs(sig), eps)) < 1e-12
                L = R;
                fprintf('resuming from %s: %d of %d wavelengths done\n', cfg.cachefile, nnz(L.done), nl);
            else
                error('%s was made with other settings; delete it to start over.', cfg.cachefile);
            end
        end
    end
    if cfg.single_thread && exist('maxNumCompThreads', 'builtin') + exist('maxNumCompThreads', 'file') > 0
        nthr_old = maxNumCompThreads(1);
        restore = onCleanup(@() maxNumCompThreads(nthr_old));
    end

    Nc = round(cfg.P / cfg.d); 
    Nz = round(cfg.h / cfg.d);
    c = ((1:Nc) - (Nc + 1) / 2) * cfg.d;
    grid = struct('d', cfg.d, 'Nx', Nc, 'Ny', Nc, 'Nz', Nz, 'x0', c(1), 'y0', c(1), 'z0', cfg.d / 2);

    for il = find(~L.done)
        t0 = tic;
        lam = cfg.lam(il); 
        eps_fin = L.n_tio2(il)^2;
        S0 = fs_dda_setup(lam, cfg.n_b, grid, eps_fin * ones(Nc, Nc, Nz), cfg.polarizability);
        cx = zeros(ne, 1); 
        cy = cx; 
        ie0 = 1;
        if ~isempty(L.part) && L.part.il == il          % continue a wavelength cut short
            cx = L.part.cx; 
            cy = L.part.cy; 
            ie0 = L.part.n + 1;
        end
        if cfg.use_parfor
            parfor ie = ie0:ne
                [cx(ie), cy(ie)] = safe_response(S0, elems(ie, :), eps_fin, cfg);
            end
        else
            for ie = ie0:ne
                [cx(ie), cy(ie)] = safe_response(S0, elems(ie, :), eps_fin, cfg);
                if cfg.cache && (mod(ie, cfg.checkpoint) == 0 || ie == ne)
                    L.part = struct('il', il, 'n', ie, 'cx', cx, 'cy', cy);
                    save(cfg.cachefile, 'L');
                end
                if mod(ie, cfg.checkpoint) == 0 || ie == ne
                    fprintf('  %3.0f nm: %d/%d elements (%.0f s)\n', lam * 1e9, ie, ne, toc(t0));
                end
            end
        end
        L.Jxx(:, il) = cx; 
        L.Jyy(:, il) = cy; 
        L.C(:, il) = (cy - cx) / 2;
        L.done(il) = true; 
        L.part = [];
        if cfg.cache 
            save(cfg.cachefile, 'L'); 
        end
        fprintf('lambda %3.0f nm done: n_TiO2 = %.4f, %.0f s\n', lam * 1e9, L.n_tio2(il), toc(t0));
        clear S0
    end
    L.cfg = cfg;
end

function [jxx, jyy] = safe_response(S0, fins, eps_fin, cfg)
    % a failed element is stored as NaN and excluded later by fs_characterize
    try
        [jxx, jyy] = fs_element_response(S0, fins, eps_fin, cfg);
    catch err
        jxx = NaN; jyy = NaN;
        fprintf(2, '  element [%s] nm failed: %s\n', num2str(round(fins * 1e9)), err.message);
    end
end
