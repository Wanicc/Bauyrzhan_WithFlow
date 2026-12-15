# Test 2: band-pass waves with uniform and parabolic flow, α = 1

Validation plan point 2 of `Walker_Flow_Model_Derivation.pdf` (section 8), extended to a
parabolic channel. The drop equations are eqs. 6–7 (contact drag on ẋ − U, air drag
on ẋ − αU, dh/dτ along the drop), and the waves are the band-pass PDE, eq. 20, advected by
U(y). With α = 1, uniform flow is an exact Galilean boost (PDF section 2): the
speed relative to the flow must equal the free walking speed U₀ at every U_c.

## Set-up

| | |
|---|---|
| Fluid, drop, forcing | as in `main.m`: 20 cSt, 80 Hz, R = 0.38 mm, Γ/Γ_F = 0.99, band-pass with ν_e = 0.8ν (Me = 73.5) |
| Free walking speed | U₀ = 10.306 mm/s (test 1, `bandpass_mem99`) |
| Flow speeds | U_c/U₀ = −1, −0.75, …, +1 (9 values, ±10.3 mm/s) |
| Air | α = 1 (air moves with the surface flow) |
| Uniform flow | free periodic bath 40 × 40 λ_F, no walls |
| Channel (`shear_*`) | U = U_c(1 − y²/w²), Neumann walls at y = ±w, w = 4 λ_F (19 mm); grid dx = λ_F/8, dy = w/16 (see caveats) |
| Wide channel | the same with w = 6 λ_F (28.5 mm), in `wide_channel/` |
| Starts | `shear_centre`: y₀ = 0; `shear_offcentre`: y₀ = w/2 |
| Start velocity | **pushed** (main folder, `wide_channel/`): local flow speed + 11 mm/s in +x, so U_c < 0 is an upstream walker and U_c > 0 a downstream walker. **From rest** (`from_rest/`): at rest in the lab with a tiny random kick, so the flow and waves pick the direction |
| Length | 600 T_F, averages over the last 200 T_F; a run stops if the drop reaches \|y\| = w − 0.5 λ_F (no wall force on the drop yet) |

Sign convention in the plots and tables: u_x is the lab velocity, U(y_drop) the surface
flow at the drop, and u_rel = u_x − U(y_drop). u_rel > 0 means the drop walks in +x relative to the water.

## Results

### Uniform flow: Galilean check passes

| U_c/U₀ | −1 | −0.75 | −0.5 | −0.25 | 0 | 0.25 | 0.5 | 0.75 | 1 |
|---|---|---|---|---|---|---|---|---|---|
| u_rel pushed (mm/s) | 10.306 | 10.307 | 10.306 | 10.306 | 10.306 | 10.307 | 10.306 | 10.306 | 10.306 |

Every run walks steadily (one impact per T_F) at the free speed relative to the water, with the
same impact phase (Φ mod π = 1.404). The lab velocity is U_c + U₀, so at U_c = −U₀ the drop stands
still in the lab.

**Second walking state.** From rest, the runs at U_c = ±0.5 U₀ settle at 10.250 mm/s instead
of 10.306 (Φ mod π = 1.408). `galilean_check/` shows that this is not an error in the flow
coupling:

- The same fluid-frame start, run once with flow and once without, gives trajectories that agree to
  1e-10–4e-8 λ_F over the first 10 T_F (solver accuracy). The difference then grows during the
  irregular start-up bouncing and ends in different states (`galilean_check/figures/separation.png`).
- Without any flow, starts at 2.5, 5.0 and 5.2 mm/s end at 10.306 and starts at 4.9, 5.05, 5.3 and
  7.7 mm/s at 10.250 (`galilean_check/results.txt`).

So the band-pass walker has two steady states, 0.5% apart in speed. Which one a run reaches
depends sensitively on its start, with or without flow.

### Channel, w = 6 λ_F (`wide_channel/`): the cleanest shear result

| U_c/U₀ | −1 | −0.75 | −0.5 | −0.25 | 0 | 0.25 | 0.5 | 0.75 | 1 |
|---|---|---|---|---|---|---|---|---|---|
| u_rel, centreline (mm/s) | 10.374 | 10.359 | 10.283* | 10.323 | 10.300 | 10.275 | 10.248 | 10.221 | 10.192 |

- Centreline walkers stay exactly on the centreline (|y| < 1e-3 λ_F), walk steadily with one impact per T_F, and
  walk in the direction they were pushed at every flow speed.
- **Upstream walkers are faster and downstream walkers slower relative to the water**: +0.07 mm/s
  at U_c = −U₀ and −0.11 mm/s at U_c = +U₀ (about ±1%), close to linear in U_c. Uniform flow shows no such change, so it is an effect of the
  non-uniform flow on the wave field: the parts of the wave pattern away from the centreline sit in slower water
  and fall behind (downstream walker) or move ahead of (upstream walker) the drop's streamline. The sign agrees with
  the strobed prescribed-path results in the PDF (Table 3: less propulsion downstream, more upstream), but the
  size is much smaller here because the channel is wider (w = 28.5 mm against 5 mm) and the comparison
  is of speeds, not forces.
- *U_c = −0.5 U₀ lies about 0.06 mm/s below the trend: the same offset as the second walking
  state above.
- Off-centre starts (y₀ = 3 λ_F) reach the wall within 144–198 T_F **at every flow speed, including
  U_c = 0**. This is attraction to the Neumann wall (the walker interacts with its mirror image), not a shear effect.
  While walking, the speed relative to the water is 8.9–9.8 mm/s with large fluctuations.

### Channel, w = 4 λ_F (main folder)

- Downstream centreline walkers (U_c > 0): u_rel = 10.10–10.20 mm/s, falling with U_c. They drift
  0.7–0.85 λ_F off the centreline with ±0.3 mm/s speed fluctuations. They do the same at U_c = 0, so in this
  narrow channel the centreline is weakly unstable because of the walls.
- Upstream centreline walkers (U_c < 0) drift further towards a wall as the counter-flow grows (1.8 λ_F at
  −0.25 U₀ up to 3.5 λ_F at −U₀, where the run touches the stop line at 599 T_F), into slower water. Their
  speed relative to the local water falls to 9.46–9.64 mm/s at −0.75 to −1 U₀. The heatmaps
  (`figures/heatmaps_shear_centre_negflow.png`) show the wake bent around the drop by the shear.
- Off-centre starts (y₀ = 2 λ_F) reach the wall within 79–131 T_F, as at U_c = 0.
- `from_rest/`: the drop walks either way. Runs that end in the same configuration as a pushed run (mirror images included) agree with it to
  within 0.06 mm/s; for example, upstream at 0.5 U₀ gives 9.961 and 9.971 mm/s.

### Caveats

- No wall force acts on the drop (it is stopped near the wall), and the walls reflect perfectly
  (Neumann). With wall half-widths of 9.75–10.25 λ_F and no flow, the band-pass walker never settled
  into walking (irregular bouncing at ~1.24 impacts/T_F over 600 T_F), while 6 and 8 λ_F walk normally
  (10.30 and 9.78 mm/s). That is why 6 λ_F is the "wide" channel.
- Cause found later: `channel_dy = 1/8` in `run_case.m` was inside a comment, so these channel runs used
  dy = w/16 (0.25 λ_F at w = 4, 0.375 at 6, 0.625 at 10). The y-grid then holds k_y only up to 16π/w,
  below the annulus edge 1.5 k_F for w > 5.3 λ_F and below k_F for w > 8 λ_F. The w = 4 runs are
  resolved; the 6 λ_F runs miss the top of the annulus; the 10 λ_F failure is this artefact. The default is
  now dy ≤ λ_F/8, and `wave_init` stops on a grid that is too coarse. Rerun before relying on 6 λ_F.
- The wavefield evaluation between wave steps propagates the whole field with the flow speed at the
  evaluation point, which is exact for uniform flow and approximate in shear over one wave step (T_F/20).
- Results before the fix of the channel flow profile in `waves_bandpass/wave_init.m` (the profile
  was shifted by w on the wave grid: no flow on the centreline, full flow at the walls) were
  deleted. Uniform-flow results were not affected by that bug.

## Files

- `run_test2.m` (pushed), `run_test2_from_rest.m`, `run_test2_wide_channel.m`: run the sweeps (finished
  runs are skipped), then `common/analyse_flow.m`.
- `galilean_check.m`: the Galilean and two-state check described above → `galilean_check/`.
- `results.csv` (per folder): one row per run. `u_lab`, `U_at_drop`, `u_rel`, `u_y` [mm/s]; `u_std` is the spread of u_x
  between 20 T_F windows; `speed_rel` = |(u_rel, u_y)|; `y_end_lambdaF`, `t_end_TF`, and `stopped_at_wall`.
- `figures/speed_vs_flow.png`: top, lab velocity against U_c with the lines U_c ± U₀; bottom, speed
  relative to the flow (red crosses: run stopped at the wall, so the average is over the second half of the run).
- `figures/heatmaps_<case>_negflow.png` / `_posflow.png`: wavefield around the drop at the
  end of each run, at carrier phase cos(Ωτ/2) = 1, for U_c/U₀ = −1…0 and 0…+1. Uniform flow: 10 × 10 λ_F
  window around the drop; channel: full channel width.
- `figures/runs/*.png`: the standard `plot_stuff` figure of each run (the dashed line in the speed panel is the flow
  speed at the drop).
- `data/*.mat`: reduced results per run (git-ignored).
