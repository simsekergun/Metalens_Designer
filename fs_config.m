function cfg = fs_config(preset)
%% FS_CONFIG 
% Parameters of the free-space achromatic metalens design.
%
%   cfg = fs_config('quick')   20 nm voxels, 100 elements   (~0.5-1 h on one core)
%   cfg = fs_config('full')    10 nm voxels, 300 elements   (~10-15 h on one core)
%
%   Both presets model the coupled TiO2 nanofins of Chen et al., Nat.
%   Nanotechnol. 13, 220 (2018): fins 600 nm tall on a 400 nm square lattice,
%   standing in a homogeneous background of index n_b (1 = air, no substrate),
%   illuminated at normal incidence from below. Edit any field after calling.

    if nargin < 1 || isempty(preset) 
        preset = 'quick'; 
    end
    cfg.preset = lower(preset);
    cfg.lam = [470 490 510 530 550 570 590 630 670] * 1e-9;   % library wavelengths [m]
    cfg.P = 400e-9;            % lattice period [m]
    cfg.h = 600e-9;            % fin height [m]
    cfg.gap = 60e-9;           % gap between the two fins of a double element [m]
    cfg.n_b = 1;               % background index (free space)
    cfg.tol = 1e-6;            % GMRES relative tolerance
    cfg.polarizability = 'LDR';
    cfg.lam_d = 530e-9;        % design wavelength
    cfg.band = [470e-9 590e-9];% band used for the group-delay fit
    cfg.use_parfor = false;    % true: elements in parallel (Parallel Computing Toolbox)
    cfg.single_thread = false; % true: maxNumCompThreads(1) (works around an FFT
                               % crash seen with MATLAB R2024b on Apple silicon)
    cfg.cache = true;          % save/resume the library in results/
    cfg.checkpoint = 10;       % save progress every this many elements
    switch cfg.preset
        case 'quick'
            cfg.d = 20e-9;     % voxel edge
            cfg.nmax = Inf;    % all 100 elements of the 20 nm list
        case 'full'
            cfg.d = 10e-9;
            cfg.nmax = 300;    % random subset (fixed seed) of the 10 nm list
        otherwise
            error('fs_config: preset must be ''quick'' or ''full''.');
    end
    cfg.outdir = 'results';
    cfg.cachefile = fullfile(cfg.outdir, sprintf('library_free_%s.mat', cfg.preset));
end
