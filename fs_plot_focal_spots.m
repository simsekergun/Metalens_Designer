function fig = fs_plot_focal_spots(K, lens, Fz, lam_show, outfile)
%FS_PLOT_FOCAL_SPOTS Figure of focal shift, group delay and focal-plane profiles.
%
%   fig = fs_plot_focal_spots(K, lens, Fz, lam_show)
%   fig = fs_plot_focal_spots(K, lens, Fz, lam_show, outfile)
%
%   K        - from fs_characterize.
%   lens     - 1 x 3 struct array with fields D (fs_design), span, name, title.
%   Fz       - 1 x 3 results of fs_focus for those lenses.
%   (a) focal length shift vs. wavelength; (b) group delay required (grey)
%   and chosen (black) vs. radius for lenses 1 and 3; (c)-(e) normalized
%   intensity along x in the focal plane of the first wavelength, Airy
%   pattern dashed, S = peak / perfectly phased peak.
%   The layout is fixed in inches (7.2 x 7.8 in). Saves a 300 dpi PNG if
%   outfile is given.

    c0 = 2.99792458e8;
    col = [31 63 191; 0 128 143; 42 138 42; 168 116 0; 208 72 12; 163 0 16] / 255;
    grey = [0.42 0.42 0.42];
    fig = figure('Color', 'w', 'Units', 'inches', 'Position', [0.5 0.5 7.2 7.8], ...
        'PaperUnits', 'inches', 'PaperPosition', [0 0 7.2 7.8], 'PaperSize', [7.2 7.8]);
    set(fig, 'DefaultAxesFontSize', 7, 'DefaultTextFontSize', 7, 'DefaultAxesTickDir', 'out', ...
        'DefaultAxesBox', 'off', 'DefaultAxesLineWidth', 0.6);
    ax_in = @(pos) axes('Parent', fig, 'Units', 'inches', 'Position', pos);
    letter = @(ax, s, dx, dy) text(dx, dy, s, 'Parent', ax, 'Units', 'normalized', ...
        'FontWeight', 'bold', 'FontSize', 9);

    % (a) focal shift
    ax = ax_in([0.62 6.0 3.15 1.45]); 
    hold(ax, 'on');
    st = {'-o', '--s', ':^'}; 
    cc = [0 0 0; 0.48 0.48 0.48; 0 0 0];
    for s = 1:numel(lens)
        plot(ax, lam_show * 1e9, Fz(s).shift * 100, st{s}, 'Color', cc(s, :), ...
            'MarkerFaceColor', cc(s, :), 'MarkerSize', 4, 'LineWidth', 1.1, 'DisplayName', lens(s).name);
    end
    plot(ax, [450 690], [0 0], '-', 'Color', [0.75 0.75 0.75], 'HandleVisibility', 'off');
    xlim(ax, [455 685]);
    xlabel(ax, 'Wavelength (nm)', 'FontSize', 8); ylabel(ax, 'Focal length shift (%)', 'FontSize', 8);
    title(ax, sprintf('Focal shift vs. design (%.0f nm), free space', K.lam_d * 1e9), ...
        'FontWeight', 'normal', 'FontSize', 8);
    lg = legend(ax, {lens.name}, 'Location', 'northeast'); legend(ax, 'boxoff'); set(lg, 'FontSize', 7);
    letter(ax, 'a', -0.2, 1.12);

    % (b) group delay
    ax = ax_in([4.75 6.0 2.2 1.45]); 
    hold(ax, 'on');
    gl = [min(K.gd(K.ok)) max(K.gd(K.ok))] * 1e15;
    patch([-0.02 1.02 1.02 -0.02], gl([1 1 2 2]), [0.91 0.91 0.91], 'Parent', ax, 'EdgeColor', 'none');
    mk = {'o', '', '^'};
    for s = [1 3]
        D = lens(s).D; 
        r = hypot(D.X, D.Y) / D.R; [~, o] = sort(r);
        k = o(round(linspace(1, numel(o), min(400, numel(o)))));
        plot(ax, hypot(D.X(k), D.Y(k)) / D.R, (D.gd_top - D.L(k) / c0) * 1e15, '.', ...
            'Color', [0.5 0.5 0.5], 'MarkerSize', 3);
        plot(ax, hypot(D.X(k), D.Y(k)) / D.R, K.gd(D.el(k)) * 1e15, mk{s}, 'Color', 'k', ...
            'MarkerSize', 2, 'LineWidth', 0.4, 'LineStyle', 'none');
    end
    xlim(ax, [-0.04 1.04]);
    xlabel(ax, 'Radius / lens radius', 'FontSize', 8); 
    ylabel(ax, 'Group delay (fs)', 'FontSize', 8);
    title(ax, 'Required (grey) vs. chosen', 'FontWeight', 'normal', 'FontSize', 8);
    text(0.03, 0.06, 'shaded: library range', 'Parent', ax, 'Units', 'normalized', 'Color', grey);
    letter(ax, 'b', -0.3, 1.12);

    % (c)-(e) focal-plane profiles
    row_y = [4.15 2.35 0.55]; 
    letters = 'cde';
    for s = 1:numel(lens)
        for q = 1:numel(lam_show)
            ax = ax_in([0.62 + (q - 1) * 1.08, row_y(s), 0.95, 1.0]); hold(ax, 'on');
            x = Fz(s).x * 1e6;
            plot(ax, x, Fz(s).airy(q, :), '--', 'Color', [0.6 0.6 0.6], 'LineWidth', 0.8);
            plot(ax, x, Fz(s).prof(q, :), '-', 'Color', col(q, :), 'LineWidth', 1.2);
            xlim(ax, [x(1) x(end)]); ylim(ax, [-0.03 1.08]); 
            set(ax, 'YTick', [0 0.5 1]);
            if lens(s).span > 10e-6 
                set(ax, 'XTick', [-30 0 30]); 
            else 
                set(ax, 'XTick', [-3 0 3]); 
            end
            title(ax, sprintf('%d nm', round(lam_show(q) * 1e9)), 'Color', col(q, :), ...
                'FontWeight', 'normal', 'FontSize', 7);
            text(0.04, 0.97, sprintf('S %.2f', Fz(s).S(q)), 'Parent', ax, 'Units', 'normalized', ...
                'VerticalAlignment', 'top', 'Color', grey);
            xlabel(ax, 'x (\mum)', 'FontSize', 7);
            if q == 1
                ylabel(ax, 'Intensity (a.u.)', 'FontSize', 8);
                text(0, 1.38, lens(s).title, 'Parent', ax, 'Units', 'normalized', 'FontSize', 8);
                letter(ax, letters(s), -0.55, 1.38);
            else
                set(ax, 'YTickLabel', []);
            end
        end
    end
    if nargin >= 5 && ~isempty(outfile)
        print(fig, outfile, '-dpng', '-r300');
        fprintf('saved %s\n', outfile);
    end
end
