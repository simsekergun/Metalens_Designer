%COMPARE_FREE_SPACE_VS_EXPERIMENT Computed (free space) vs measured focal spots, 18 panels.
%
%   Same figure as the manuscript's Figure 3 (generate_figure3.m), but with
%   the lenses designed from the free-space library of this package.
%   Writes results/compare_focal_spots_vs_experiment_<preset>.png
%   (7.2 x 5.8 in, 400 dpi) and .csv (FWHM and rms difference per panel).
%
%   Rows: (a) diffractive metalens, NA 0.2 (Chen et al. 2018, Fig. 3e);
%         (b) achromatic metalens, NA 0.2 (Fig. 3f);
%         (c) achromatic metalens, D = 220 um, NA 0.02 (Fig. 4a);
%   columns: 470, 510, 550, 590, 630, 670 nm.
%   Simulation: lenses designed from results/library_free_<preset>.mat
%   (fs_design), field by the Rayleigh-Sommerfeld sum of uncoupled elements
%   (fs_focus), all profiles in the focal plane of 470 nm light as in the
%   measurement, each normalized to its maximum.
%   Measurement: experimental_focal_spots.mat (digitized from the paper):
%   structs diffractive_NA02, achromatic_NA02, achromatic_D220um_NA002, each
%   with x_um_<nm> and I_<nm> for the six wavelengths. Set EXPFILE to its path.
%   Number in each panel: rms difference of the normalized profiles over the
%   measured x range.
%
%   The measured lenses stand on glass; here the fins are in a homogeneous
%   medium (cfg.n_b), so the difference includes the effect of the substrate.
%
%   Needs: run_metalens_free_space run first (for the library), fs_config,
%          fs_characterize, fs_design, fs_focus.

clear; close all;
PRESET = 'full';
if ~isempty(getenv('FS_PRESET')) 
    PRESET = getenv('FS_PRESET'); 
end
EXPFILE = 'experimental_focal_spots.mat';     % path to the measured profiles

cfg = fs_config(PRESET);
if ~exist(cfg.cachefile, 'file')
    error('%s not found: run run_metalens_free_space first (preset %s).', cfg.cachefile, PRESET);
end
if ~exist(EXPFILE, 'file'), error('%s not found: copy it here or set EXPFILE.', EXPFILE); end

%% simulation
S = load(cfg.cachefile); 
Lb = S.L;
lam = Lb.lam(Lb.done); 
C = Lb.C(:, Lb.done);
K = fs_characterize(lam, C, cfg.lam_d, cfg.band);
single = find(abs(Lb.elems(:, 1) - 240e-9) < 1e-12 & abs(Lb.elems(:, 2) - 80e-9) < 1e-12 & Lb.elems(:, 3) == 0, 1);
if isempty(single) || ~K.ok(single) 
    [~, single] = max(K.eff .* (Lb.elems(:, 3) == 0)); 
end
lam_show = [470 510 550 590 630 670] * 1e-9; 
lam_nm = round(lam_show * 1e9);
F3 = 63e-6; 
R3 = F3 * tan(asin(0.2));
R4 = 110e-6; 
F4 = R4 / tan(asin(0.02));
D = {fs_design(R3, F3, K, 'diffractive', single, cfg.P), ...
     fs_design(R3, F3, K, 'achromatic', [], cfg.P), ...
     fs_design(R4, F4, K, 'achromatic', [], cfg.P)};
span = [4 4 40] * 1e-6;
sim = cell(3, 6);
for r = 1:3
    Fz = fs_focus(D{r}, C, lam, lam_show, span(r));                % 470 nm focal plane
    for q = 1:6
        sim{r, q} = struct('x', Fz.x(:) * 1e6, 'I', Fz.prof(q, :).', 'z', Fz.zp * 1e6);
    end
    fprintf('row %d simulated\n', r);
end

%% measurement and agreement
E = load(EXPFILE);
fields = {'diffractive_NA02', 'achromatic_NA02', 'achromatic_D220um_NA002'};
for r = 1:3
    if ~isfield(E, fields{r}), error('%s has no field %s.', EXPFILE, fields{r}); end
end
if ~exist(cfg.outdir, 'dir') 
    mkdir(cfg.outdir); 
end
base = fullfile(cfg.outdir, sprintf('compare_focal_spots_vs_experiment_%s', cfg.preset));
fid = fopen([base '.csv'], 'w');
fprintf(fid, 'lens,wavelength_nm,fwhm_sim_um,fwhm_meas_um,rms_difference\n');
for r = 1:3
    for q = 1:6
        s = E.(fields{r});
        xe = s.(sprintf('x_um_%d', 
        lam_nm(q))); 
        Ie = s.(sprintf('I_%d', lam_nm(q)));
        xe = xe(:); 
        Ie = Ie(:) / max(Ie);
        Is = interp1(sim{r, q}.x, sim{r, q}.I, xe, 'linear', NaN); ok = isfinite(Is);
        sim{r, q}.xe = xe; 
        sim{r, q}.Ie = Ie; 
        sim{r, q}.rms = sqrt(mean((Is(ok) - Ie(ok)).^2));
        % FWHM of simulated and measured profiles (linear interpolation at half maximum)
        fw = zeros(1, 2); 
        xx = {sim{r, q}.x, xe}; 
        II = {sim{r, q}.I, Ie};
        for k = 1:2
            x = xx{k}(:); 
            I = II{k}(:); 
            [m, i0] = max(I); 
            h = m / 2;
            il = find(I(1:i0) < h, 1, 'last'); 
            ir = i0 - 1 + find(I(i0:end) < h, 1, 'first');
            if isempty(il) || isempty(ir) 
                fw(k) = NaN; 
                continue; 
            end
            fw(k) = interp1(I([ir - 1 ir]), x([ir - 1 ir]), h) - interp1(I([il il + 1]), x([il il + 1]), h);
        end
        fws = fw(1); fwe = fw(2);
        fprintf(fid, '%s,%d,%.3f,%.3f,%.4f\n', fields{r}, lam_nm(q), fws, fwe, sim{r, q}.rms);
        fprintf('%-24s %d nm: FWHM sim %.2f um, meas %.2f um, rms %.3f\n', fields{r}, lam_nm(q), fws, fwe, sim{r, q}.rms);
    end
end
fclose(fid);

%% figure (positions in inches)
W = 7.2; H = 5.8;
rows = {'Diffractive metalens, NA 0.2', 'Achromatic metalens, NA 0.2', ...
        'Achromatic metalens, diameter 220 \mum, NA 0.02'};
col = [59 46 192; 0 114 178; 0 158 115; 154 122 0; 213 94 0; 165 0 38] / 255;
grey = [0.54 0.54 0.54];
fig = figure('Color', 'w', 'Units', 'inches', 'Position', [0.5 0.5 W H], ...
    'PaperUnits', 'inches', 'PaperPosition', [0 0 W H], 'PaperSize', [W H]);
set(fig, 'DefaultAxesFontSize', 7, 'DefaultTextFontSize', 7, 'DefaultAxesTickDir', 'out', ...
    'DefaultAxesBox', 'off', 'DefaultAxesLineWidth', 0.6);
row_y = [3.86 2.07 0.34]; 
aw = 0.98; 
ah = 0.98; 
x0 = 0.72; 
dx = 1.06;
for r = 1:3
    for q = 1:6
        ax = axes('Parent', fig, 'Units', 'inches', 'Position', [x0 + (q - 1) * dx, row_y(r), aw, ah]);
        hold(ax, 'on');
        hm = plot(ax, sim{r, q}.xe, sim{r, q}.Ie, '.', 'Color', grey, 'MarkerSize', 4);
        hs = plot(ax, sim{r, q}.x, sim{r, q}.I, '-', 'Color', col(q, :), 'LineWidth', 1.3);
        xlim(ax, span(r) * 1e6 * [-1 1]); 
        ylim(ax, [-0.03 1.1]); 
        set(ax, 'YTick', [0 0.5 1]);
        if r < 3 
            set(ax, 'XTick', [-3 0 3]); 
        else 
            set(ax, 'XTick', [-30 0 30]); 
        end
        title(ax, sprintf('%d nm', lam_nm(q)), 'FontWeight', 'normal', 'FontSize', 8);
        text(0.04, 0.97, sprintf('%.2f', sim{r, q}.rms), 'Parent', ax, 'Units', 'normalized', ...
            'VerticalAlignment', 'top', 'Color', [0.33 0.33 0.33]);
        xlabel(ax, 'x (\mum)');
        if q == 1
            ylabel(ax, 'Intensity', 'FontSize', 9);
            text(-0.45, 1.25, rows{r}, 'Parent', ax, 'Units', 'normalized', 'FontSize', 9, 'VerticalAlignment', 'bottom');
            text(-0.62, 1.25, char('a' + r - 1), 'Parent', ax, 'Units', 'normalized', 'FontSize', 10, ...
                'FontWeight', 'bold', 'VerticalAlignment', 'bottom');
        else
            set(ax, 'YTickLabel', []);
        end
        if r == 1 && q == 6, h_leg = [hm hs]; end
    end
end
lg = legend(h_leg, {'measured (Chen et al. 2018)', 'simulated, free space'}, 'Orientation', 'horizontal', ...
    'FontSize', 8);
set(lg, 'Box', 'off');
set(lg, 'Units', 'inches', 'Position', [3.4 H - 0.3 3.4 0.18]);
print(fig, [base '.png'], '-dpng', '-r400');
fprintf('saved %s.png and .csv\n', base);