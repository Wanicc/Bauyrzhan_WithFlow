# MBnew: unstrobed walker model

Walking-droplet model of Primkulov et al. (2025) in Faraday units (lengths in
λ_F, times in T_F), with two wave models and a background flow.

## Entry points
| File | Use |
|---|---|
| `main.m` | One run. Set the fluid, drop, flow and wave model here. |
| `main_function.m` | The same run as a function, returning `[tcont, xcont]`. |
| `main_ode.m` | Time loop shared by all runs: one bounce per ode45 call, wave update after each lift-off. |

## Folders
| Folder | Contents |
|---|---|
| `core/` | Drop model used by both wave models: `funct_coupled` (equations of motion, with flow), `funct_wave` (picks the wave model), `eval_Fn`, `myEvent`, `faraday_params` and its helpers. |
| `waves_old/` | `wave_model = 'old'`: the Primkulov kernel (`funct_wave_old`). |
| `waves_bandpass/` | `wave_model = 'bandpass'`: the Faraday band-pass envelope on a grid (`wave_init`, `wave_step`, `wave_add_impact`, `wave_eval`), its coupling to the drop (`wave_active`, `funct_wave_bp`), its coefficients (`bandpass_params`) and tests (`test_wave`). |
| `analysis/` | Plots and post-processing of a run: `plot_stuff`, `plot_wavefield`, `find_mode`, `calc_M`, `calc_wave_pot`, colour helpers. |
| `figures/` | Scripts for paper figures. Most load `data_*.mat` or `.png` files that are not in the repository; put them in `figures/` or anywhere on the MATLAB path. |
| `tests/` | Validation runs of the coupled model (PDF section 8): `test1_old_vs_bandpass` (no flow, old kernel against band-pass), `test2_flow_alpha1` and `test3_flow_alpha026` (uniform and parabolic flow). Each folder has a README with the set-up and results, its run scripts, figures and `results.csv`; `common/` holds the shared run and analysis functions. Run data (`data/`) is git-ignored. |

`main.m`, `main_function.m` and every script in `figures/` add these folders to the MATLAB path themselves.

## Channel walls (band-pass waves, `flow_profile = 'channel'`)
The drop feels the walls only through its wave field, as in the strobed FBP model
(`monochromatic-decay-diffusion-model`); there is no wall force, and a run stops at
`y_stop` (`run_case`: w − 0.5 λ_F). Set in `main.m` (or `cfg.wall_bc`, `cfg.sponge` in the tests). `main.m` takes the half-width in mm
(`w_ch_mm = 5`, the experiment) and converts it with the computed λ_F (5 mm = 1.0523 λ_F at 80 Hz).

| Setting | Walls for the waves |
|---|---|
| `wall_bc = 'neumann'` (default) | reflecting, dH/dy = 0 (even mirror image) |
| `wall_bc = 'dirichlet'` | reflecting, H = 0 (odd mirror image) |
| `sponge = struct('d_mm',6,'sigma',10,'p',3)` (default) | absorbing layers (the experiment's beaches) of thickness `d_mm` [mm] (or `d` [λ_F]) beside the channel, damping σ(y) = s·(dist/d)^p [1/T_F], no flow in them; the reflecting wall (`wall_bc`) moves to w + d |
| `sponge = []` | bare reflecting walls at y = ±w |

Hard walls quantise k_y = nπ/(2w). When a transverse mode lands near k_C it barely decays and
the drop's own wave grows: with Neumann walls at the experimental w = 5 mm = 1.0523 λ_F the
self-wave is 1.7× the free-bath value and the walker bounces chaotically. Dirichlet walls move
these resonances by λ_C/4 (to w ≈ 0.8 and 1.3 λ_F). The sponge removes them (the outer wall
condition then makes no difference) but absorbs much of the long-memory wave, so the
walker is slower (8.6 against 10.3 mm/s at Γ/Γ_F = 0.99, 6 mm beaches, s = 10/T_F).

The channel grid uses dy = w_d/max(16, ⌈8 w_d⌉) ≤ λ_F/8 by default (w_d = w, or w + d with a sponge);
`wave_init` stops with an error if the grid cannot hold the annulus up to 1.5 k_F.

## Sloped bath (`depth` in `main.m`)

The bath is deep enough that the waves and the drop do not feel the bottom directly
(deep-water waves). The depth acts only through the background flow, as in the strobed
model (`monochromatic-decay-diffusion-model/docs/depth_channel_flow.md`):

- The channel walls fix the shape across y (parabolic, or uniform).
- The flux Q is the same in every cross-section, so the centreline speed follows the local
  depth: U_c(x) = 3Q/(4 w d*(x)), with d* = h − 0.63 w and w the half-width. Shallow
  sections carry the same flux faster.
- The flow is S(x)·U(y), with U(y) the usual profile at U_c,ref (the mean of U_c over x)
  and S(x) = U_c(x)/U_c,ref.

`core/sloped_bath.m` builds the geometry of the strobed model's depth study: a periodic bump
of deep plateau | linear ramp | shallow plateau | linear ramp, with x = 0 in the middle of
the deep plateau. Its period sets the wave-grid length `bp_grid.Lx`, and Q replaces `Uc_mms`.
`depth = []` is the flat bath. It requires h_min/w ≥ 2.

| Where | What changes |
|---|---|
| `waves_bandpass/wave_step.m` | Advection split as U(y)∂x (exact per row, as before) plus (S(x) − 1)U(y)∂x (RK4, pseudo-spectral), in the symmetric order A B D B A. With S = 1 the solver is unchanged. |
| `wave_add_impact`, `wave_eval`, `funct_wave_bp` | the local flow S(x)U(y) for the drift of a new impact and for propagating the snapshot within a bounce |
| `core/funct_coupled.m` | the drag acts relative to S(x)U(y), passed as `param{24}` |
| `analysis/plot_stuff.m` | panel 4 shows the speed per bounce, the flow at the drop and the depth along the bump |

`waves_bandpass/test_wave.m` T7 checks the scheme: constant S through the RK4 path matches
the exact translation, the error falls at second order in dt, and a wave packet drifts along
the characteristic dx/dt = S(x)U.

## Background documents
- `../FaradayBandpass_Model.pdf`: the band-pass wave model.
- `../Walker_Flow_Model_Derivation.pdf`: the coupling to the drop and the flow terms (eqs. 6 and 7 are implemented in `core/funct_coupled.m`).
