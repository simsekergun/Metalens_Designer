# Free-space achromatic metalens designer (MATLAB)

![System Layout](./figures/viz_5_layout_full.png)

Designs and evaluates TiO2 nanofin metalenses — achromatic and diffractive —
from first principles: every meta-atom is solved with the discrete dipole
approximation (DDA), the elements are characterized by their phase and group
delay, lenses are laid out from that library, and their foci are computed
across the visible.

This is the **free-space** version: the nanofins sit in a homogeneous
background (air by default, `cfg.n_b = 1`) with no substrate. Everything runs
from scratch; no precomputed data files are needed.

The element geometry and lens specifications follow
W. T. Chen et al., "A broadband achromatic metalens for focusing and imaging
in the visible," *Nat. Nanotechnol.* **13**, 220 (2018).

![Focus vs. wavelength](./figures/viz_6_xz_full.png)

![Numerical vs. experimental results](./figures/compare_focal_spots_vs_experiment_full.png)

## Quick start

```matlab
test_fs_dda                 % solver self-checks, a few seconds
run_metalens_free_space     % library -> design -> focus -> figure
```

## do this if matlab crashes
chmod +x run_metalens_free_space.sh

FS_PRESET=full ./run_metalens_free_space.sh     # or leave out FS_PRESET for 'quick'


Results are written to `results/`:

| file | contents |
|---|---|
| `focal_spots_free_<preset>.png` | focal shift vs. wavelength, group delay vs. radius, focal-plane profiles |
| `lens_summary_free_<preset>.csv` | focal length, focal shift, Strehl-like ratio and FWHM per lens and wavelength |
| `library_free_<preset>.mat` | the computed element library (cache; delete it to recompute) |

The library step is the expensive one. It is saved as it goes and resumes
after an interruption. Choose the preset at the top of
`run_metalens_free_space.m`:

| preset | voxel | elements | time (one core) |
|---|---|---|---|
| `'quick'` | 20 nm | 100 | ~45 min |
| `'full'` | 10 nm | 300 | ~10–15 h |

Set `cfg.use_parfor = true` to run elements in parallel with the Parallel
Computing Toolbox. Requires MATLAB R2019b or later (no toolboxes); also runs
in GNU Octave 8.

## Method

1. **Element library** (`fs_build_library`). Each element (one fin, or two
   fins with a 60 nm gap; 600 nm tall, 400 nm cell) is discretized into
   cubic voxels (`fs_fin_voxels`). Dipoles at the voxel centres have
   lattice-dispersion-relation polarizabilities and couple through the
   free-space dyadic Green's function (`fs_green_dyadic`). The coupling is
   Toeplitz on the grid, so the matrix-vector product uses 3-D FFTs
   (`fs_dda_setup`, `fs_dda_matvec`) and the system is solved with GMRES
   (`fs_dda_solve`). The kernel is built once per wavelength and reused for
   every element. The element is lit at normal incidence for x and y
   polarization, and the forward far fields (`fs_farfield`) give the
   cross-polarized (circular conversion) amplitude C = (J_yy − J_xx)/2.
   TiO2 dispersion: Tauc–Lorentz model of Devlin et al., *PNAS* **113**,
   10473 (2016) (`fs_index_tio2`).
2. **Characterization** (`fs_characterize`). The phase of C is fitted
   linearly in frequency over 470–590 nm: group delay, phase at 530 nm, fit
   quality; elements with R² > 0.99 and relative efficiency > 0.05 are kept.
3. **Design** (`fs_design`). Achromatic lens: at each lattice site the
   element whose group delay best matches the required delay; the geometric
   (Pancharatnam–Berry) rotation sets the phase at 530 nm. Diffractive lens:
   one element everywhere, phase from rotation only.
4. **Evaluation** (`fs_focus`). Rayleigh–Sommerfeld sum of the element fields:
   on-axis focus vs. wavelength, focal-plane profiles compared with the Airy
   pattern, and S = peak / perfectly phased peak.

Three lenses are designed: achromatic NA 0.2 (F = 63 µm), diffractive NA 0.2,
and achromatic NA 0.02 with D = 220 µm.

## Files

| file | role |
|---|---|
| `run_metalens_free_space.m` | main script |
| `test_fs_dda.m` | checks: FFT vs. direct sum, energy conservation for a sphere, voxel shapes |
| `fs_config.m` | all parameters and the two presets |
| `fs_element_list.m` | nanofin elements of the library |
| `fs_index_tio2.m` | TiO2 refractive index |
| `fs_fin_voxels.m` | voxel model of an element |
| `fs_green_dyadic.m` | free-space dyadic Green's function |
| `fs_dda_setup.m`, `fs_dda_activate.m` | DDA grid, FFT kernel, polarizabilities |
| `fs_dda_matvec.m`, `fs_dda_solve.m` | operator and GMRES solve |
| `fs_farfield.m` | far-field amplitude of the dipoles |
| `fs_element_response.m` | forward Jones amplitudes of one element |
| `fs_build_library.m` | library over elements and wavelengths, with resume |
| `fs_characterize.m`, `fs_design.m`, `fs_focus.m` | characterization, layout, focusing |
| `fs_plot_focal_spots.m` | figure |

## Notes

- Conventions: time dependence exp(+i\omega t), SI units, lengths in meters.
- The `'full'` preset draws a random subset of the 10 nm element list with
  `rng(1)`; 
- Neighbouring elements are not coupled in the lens evaluation (the usual
  locally periodic / isolated-element approximation).
- The fins here are in a homogeneous medium. A real lens on a glass substrate
  differs; modelling the substrate needs a layered-medium Green's function,
  which this package does not include.
