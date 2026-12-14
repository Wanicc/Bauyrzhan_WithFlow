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

## Background documents
- `../FaradayBandpass_Model.pdf`: the band-pass wave model.
- `../Walker_Flow_Model_Derivation.pdf`: the coupling to the drop and the flow terms (eqs. 6 and 7 are implemented in `core/funct_coupled.m`).
