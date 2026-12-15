# Test 5: sloped bath, full model (α = 0.26), against the strobed model

Copy of the strobed model's `FullModel_SlopedTest_alpha026_Sponge_*`
(`Research/Experimental results/Numerics/`) in the unstrobed model with all `main.m` defaults
(band-pass waves, 10 mm channel with 6 mm sponges, σ_max T_F = 10) and the default depth profile
(`core/sloped_bath.m`: deep plateau 47.5 mm at 30 mm, 99 mm ramps, shallow plateau 20 mm at 10 mm).

## Set-up
- Γ/Γ_F = 0.95, α = 0.26. Burn-in 300 T_F without flow (drop pushed upstream, −x), then the
  drop and its waves are moved back to x = 0 (middle of the deep plateau) and each flux
  Q = 471, 566, 662, 757 mm³/s runs 4000 T_F (100 s) from that state, as in the strobed study.
- U_0 = 8.22 mm/s (this model's free speed); the strobed walker was set to 5.9 mm/s.
- Reference: the strobed run with σ_max T_F = 3, the strongest sponge run for this test (its
  README shows the result hardly depends on σ).

## Results

| Q (mm³/s) | stopping depth, unstrobed | strobed (σ = 3) | flow at the stop, unstrobed | strobed |
|---|---|---|---|---|
| 471 | 10.72 | 14.71 | 9.33 | 6.11 |
| 566 | 12.30 | 17.04 | 9.28 | 6.11 |
| 662 | 13.84 | 19.39 | 9.29 | 6.11 |
| 757 | 15.37 | 21.73 | 9.30 | 6.11 |

Depths in mm, flow (centreline, at the drop) in mm/s.

- Qualitatively the same: the walker slows on the ramp and stops where the opposing flow matches
  what it can withstand; a larger flux stops it in deeper water. The stop is the same flow speed
  for every flux, as in the strobed model.
- It stops in shallower water because it is faster (U_0 = 8.22 against 5.9 mm/s), and it
  withstands more relative to U_0: 9.3 mm/s = 1.13 U_0, against 1.035 U_0 in the strobed model.
  That matches the flat bath at 0.95 (test 4), where u/U_0 = 0.12 at U_c = −U_0, so the walker
  stalls at about 1.13 U_0.
- Small bumps in the speed curves (at 14.8, 16.0, 17.7 and 21.3 mm) are not explained yet.

## Files
- `run_test5.m`: the runs (`run_test5` does all). `summary.csv`, `trajectories.csv` (one row per
  T_F, same columns as the strobed folders; walker speed positive upstream); `data/`: the runs.
- `plot_test5.py` → `speed_vs_depth.png` (strobed dashed).
