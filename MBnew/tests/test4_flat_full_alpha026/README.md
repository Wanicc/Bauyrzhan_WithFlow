# Test 4: flat bath, full model (α = 0.26), against the strobed model

Copy of the strobed model's `FullModel_FlatTest_alpha026_Sponge`
(`Research/Experimental results/Numerics/`) in the unstrobed model with all `main.m` defaults:
band-pass waves, 10 mm channel (w = 5 mm) with 6 mm sponges (σ_max T_F = 10, cubic), Neumann
outer walls, compression rate along the drop, α = 0.26.

## Set-up
- Γ/Γ_F = 0.92, 0.95, 0.99. Per memory a burn-in of 1000 T_F without flow (drop pushed to
  5 mm/s in +x), then from that end state 1000 T_F with parabolic flow, U_c/U_0 = −1 … 1 in steps
  of 0.25 (U_c < 0 is upstream). Speed u = mean lab x-velocity over the last 500 T_F.
- U_0 is this model's own free speed (the last 500 T_F of the burn-in): 7.82 / 8.22 / 8.67 mm/s.
  The strobed model was set to the experimental speeds 5.1 / 5.75 / 9.0 mm/s by its phase; this
  model has no such knob, so both are normalised by their own U_0.
- Differences from the strobed runs: the drop is free in y (it stays on the centreline,
  |y| < 1e-3 λ_F), x-period 40 λ_F (strobed 12), one wave step dt = T_F/20 without a dt
  extrapolation, and only the band-pass (nonlocal) decay.

## Results (deviation u/U_0 − 1 − U_c/U_0, in points of U_0)

| Γ/Γ_F | model | U_c/U_0 = −1 | −0.25 | +0.25 | +1 |
|---|---|---|---|---|---|
| 0.92 | unstrobed | +10.7 | +2.6 | −3.4 | −11.2 |
| | strobed | −2.3 | +0.3 | −0.6 | −3.9 |
| 0.95 | unstrobed | +11.9 | +2.8 | −2.8 | −10.9 |
| | strobed | +4.1 | +1.4 | −1.6 | −7.0 |
| 0.99 | unstrobed | +12.7 | +2.9 | −1.7 | −9.1 |
| | strobed | +9.2 | +2.4 | −2.3 | −9.2 |

- Same sign as the strobed model: faster than Galilean against the flow, slower with it. The
  walker is partly tied to the lab frame, because the waves in the beaches are not advected.
- At 0.99 the two models agree to within about 3 points. At lower memory they part: the strobed
  deviation shrinks (and changes sign at 0.92), this model's stays at about ±11 points and is
  nearly linear in U_c. One reason may be the free speed: here U_0 hardly changes with memory
  (7.8–8.7 mm/s), in the strobed runs it was set to 5.1–9.0 mm/s.
- All runs walk steadily with one impact per T_F. At 0.99 the speed wobbles by ±0.1–0.15 mm/s
  (the column `late_speed_std_mm_s`).

## Files
- `run_test4.m`: the runs (`run_test4` does all; stages can be run separately). Uses
  `../common/run_stage.m`, which continues a run from a saved end state (`resume` in `main_ode.m`).
- `results_table.csv`, `burn_in.csv`: the results; `data/`: the runs (end states, per-T_F series).
- `plot_test4.py` → `speed_vs_flow.png`, `deviation_vs_flow.png`, `burn_in_speed.png`
  (strobed results dashed; it reads the reference table from the Numerics folder).
