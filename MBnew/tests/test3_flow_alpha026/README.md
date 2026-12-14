# Test 3: band-pass waves with uniform and parabolic flow, α = 0.26

The same as test 2 (see `../test2_flow_alpha1/README.md` for the set-up, folders, file formats and
caveats), but the air moves at only α = 0.26 of the surface flow. With α < 1 uniform flow is no
longer a Galilean boost. In the fluid frame the air drag adds a constant body force
−(9/2)Oh_a(1 − α)U_c (PDF section 2, "A useful reformulation"), which pushes the walker back
relative to the water in a co-flow and forward in a counter-flow.

Everything else is the same as test 2: Γ/Γ_F = 0.99, U₀ = 10.306 mm/s, U_c/U₀ = −1…+1, pushed runs
(main folder and `wide_channel/`, the drop starts at the local flow speed + 11 mm/s in +x, so U_c < 0 is
upstream), and from-rest runs (`from_rest/`).

## Results

### Uniform flow

| U_c/U₀ | −1 | −0.75 | −0.5 | −0.25 | 0 | 0.25 | 0.5 | 0.75 | 1 |
|---|---|---|---|---|---|---|---|---|---|
| u_rel pushed (mm/s) | 10.498 | 10.432 | 10.371 | 10.368 | 10.306 | 10.248 | 10.188 | 10.128 | 10.070 |

- The speed relative to the water changes linearly with the flow, about −0.059 mm/s per 0.25 U₀:
  **+2.3% against a counter-flow of U₀ and −2.3% in a co-flow of U₀**. Every run walks steadily
  (one impact per T_F, impact phase Φ mod π = 1.401–1.411).
- The runs at −0.5 to −1 U₀ lie 0.044–0.053 mm/s below that line (the line predicts 10.42, 10.48 and 10.54).
  That is the offset of the second walking state found in test 2 (`../test2_flow_alpha1/galilean_check/`).
  So the points fall on two parallel lines, one per walking state.
- From rest (`from_rest/`) the drop walks either way, and each run matches a pushed run in the same configuration
  to within the same two-state offset. For example, downstream at 0.5 U₀ gives 10.188 mm/s in both, and
  upstream at U₀ gives 10.498 mm/s in both.

### Channel, w = 6 λ_F (`wide_channel/`)

| U_c/U₀ | −1 | −0.75 | −0.5 | −0.25 | 0 | 0.25 | 0.5 | 0.75 | 1 |
|---|---|---|---|---|---|---|---|---|---|
| u_rel, centreline (mm/s) | 10.567 | 10.486 | 10.467 | 10.383 | 10.300 | 10.213 | 10.125 | 10.036 | 9.946 |

- Centreline walkers stay on the centreline (|y| < 1e-3 λ_F) and walk steadily in their pushed direction at
  every flow speed.
- The slope is steeper than in uniform flow: −0.088 mm/s per 0.25 U₀, so −3.4% at U_c = +U₀. The two
  effects add up. The air drag alone (uniform flow above) gives −0.236 mm/s at +U₀, and the channel
  alone (test 2, α = 1) gives −0.108 mm/s. The sum, −0.344, is close to the −0.354 mm/s found here.
- The runs at −0.75 and −1 U₀ lie 0.08–0.09 mm/s below the line. That is probably the second walking state again (its offset without
  flow is 0.056 mm/s), but it has not been checked separately here.
- Off-centre starts (y₀ = 3 λ_F) reach the wall within 132–221 T_F, as they do with α = 1 and with no flow
  (wall attraction, see test 2).

### Channel, w = 4 λ_F (main folder)

- Downstream centreline walkers: u_rel = 10.14, 10.02, 9.91, 9.79 mm/s at U_c/U₀ = 0.25–1, slightly
  below the wide-channel values. They drift 0.7–0.9 λ_F off the centreline (as at U_c = 0), with
  ±0.3 mm/s fluctuations.
- Upstream centreline walkers: u_rel = 10.39–10.48 mm/s. They drift 1.1–2.0 λ_F towards a wall, less than with
  α = 1 (up to 3.5 λ_F): the air drag pushes them forward relative to the water.
- Off-centre starts (y₀ = 2 λ_F) reach the wall within 77–131 T_F at every flow speed.
- `from_rest/`: centreline runs mostly end as upstream walkers at 10.44–10.50 mm/s. One run (−0.75 U₀) ends as a
  downstream walker at 10.02 mm/s.

## Files

As in test 2: `run_test3.m`, `run_test3_from_rest.m`, `run_test3_wide_channel.m`; `results.csv`,
`figures/speed_vs_flow.png`, `figures/heatmaps_*`, `figures/runs/` per folder; `data/` git-ignored.
