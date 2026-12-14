# Test 1: old kernel vs band-pass waves, no flow, wide bath

Validation plan point 1 of `Walker_Flow_Model_Derivation.pdf` (section 8): with no
flow, the band-pass wave PDE (eq. 20) should reproduce a free walker of the old
Primkulov kernel (eq. 4), up to the heuristic far-field bracket of eq. 4.

## Set-up

| | |
|---|---|
| Fluid, drop | 20 cSt oil, 80 Hz, R = 0.38 mm, D = 0.48, C = 0.59, C_h = 0.17 (as in `main.m`) |
| Forcing | Γ/Γ_F = 0.92, 0.95, 0.97, 0.99 (drop: Γ_F = 4.26 g; band-pass: same fraction of its own Γ_F,bp = 4.28 g) |
| Flow | none, α = 1 |
| Bath | free, periodic 40 × 40 λ_F (band-pass grid λ_F/8, wave step T_F/20) |
| Compression rate | dh/dτ along the drop (eq. 7) in both models |
| Start | x = y = 0 at rest on the bath height, then pushed: u₀ = 11 mm/s in +x (same as tests 2–3) |
| Length | 600 T_F; speeds and impact statistics over the last 200 T_F |

One extra run at Γ/Γ_F = 0.99, `oldfixedpoint_mem99`, uses the old kernel with
the fixed-point ∂h/∂τ of the original code (no ẋ·∇h term), to show the effect
of the compression rate (eq. 7) on its own.

All old-kernel runs use `waves_old/funct_wave_old.m` with the corrected ∂h/∂τ
(see "Note on the old kernel" below).

## Results (`results.csv`)

| Γ/Γ_F | Me old / band-pass | old speed (mm/s) | band-pass speed (mm/s) | difference |
|---|---|---|---|---|
| 0.92 | 9.6 / 9.2 | 10.92 | 9.55 | −12.5% |
| 0.95 | 15.3 / 14.7 | 11.00 | 9.91 | −9.8% |
| 0.97 | 25.6 / 24.5 | 10.97 | 10.14 | −7.6% |
| 0.99 | 76.7 / 73.5 | 10.97 | 10.31 | −6.0% |

- Every walking run in both models has one impact per Faraday period (a (2,1) walker), with the same mean impact phase to within 0.01 rad (Φ mod π = 1.35–1.40, rising with memory).
- The speed fluctuation between 20 T_F windows is below 0.001 mm/s: all runs are steady.
- Compression rate in the old model at 0.99: 10.97 mm/s with dh/dτ along the drop (eq. 7), 11.07 mm/s with the fixed-point ∂h/∂τ. The ẋ·∇h term changes the speed by 1%, much less than the difference between the wave models.

### Observations

1. **Band-pass walkers are 6–13% slower**, and slow down further as the memory drops; the old-kernel speed is almost flat in memory.
2. **The near field agrees, the far field does not** (`figures/wave_linecut.png`, `figures/heatmaps.png`). At all four memories the depression under the drop and the first crest ahead agree to within about 10% (old slightly deeper). Further from the drop the old kernel has larger ripples, most clearly behind the drop at 0.97–0.99, where the two wakes also look different. The old wake is a checkerboard of crossing rings; the band-pass wake has straight crests parallel to the path. This is the expected difference: the old kernel's bracket `1 + (ξ r K₁(ξ r) − 1) e^{−1/(k_F r)²}` is a history-averaged bouncer profile (Couchman et al. 2019, App. B), fitted for walkers below about 5 mm/s, applied to every impact. The band-pass field is the true per-impact sum (eq. 10), whose spreading Gaussian `e^{−r²/(2μ''t)}` makes old impacts broad and smooth.
3. **Likely cause of the speed gap (not verified)**: the propelling slope comes from the field just behind the drop, where the old kernel is somewhat steeper (line cuts at x ≈ −0.5 to −1.5 λ_F). The gap growing at low memory would fit the bracket over-weighting young impacts, but this has not been isolated.
4. **Bistability of the old model at 0.92**: started from rest (`from_rest/`), the old model stays an irregular bouncer (mean u ≈ 0, 1.56 impacts/T_F), while with the push it walks at 10.9 mm/s. The band-pass model walks from rest at all memories.

## Note on the old kernel's ∂h/∂τ (fixed during this test)

`waves_old/funct_wave_old.m` used to compute ∂h/∂τ as
`-h.*(Ω/2 tan(Ωτ/2) - 1/(τ_F Me) + 1/2/(τ-τ_n))'`. Three things were wrong:

- the memory term had the wrong sign;
- `1/2/(τ-τ_n)` was a matrix division of a scalar by a vector (`/` instead of `./`);
- a transpose `'` was combined with the sum.

Together these mixed the terms of different impacts. The fixed line is
`-h.*(Ω/2 tan(Ωτ/2) + 1/(τ_F Me) + 1/2./(τ−τ_n))`, the exact derivative of
`cos(Ωτ/2) e^{−(τ−τ_n)/(τ_F Me)} (τ−τ_n)^{−1/2}` for each impact. Checked against a central finite difference of h: the new value agrees to 1e-10, while the old one was off by 16–380% depending on the bounce phase.

Effect on the old model at 0.99: 11.10 → 10.97 mm/s (−1.2%). At 0.92 the pushed walker goes from 11.12 to 10.92 mm/s, and it is still a bouncer from rest. Results before the fix are not kept.

## Files

- `run_test1.m`: runs all cases in both variants (skips finished ones), then `analyse_test1('')` and `analyse_test1('from_rest')`.
- `results.csv`: one row per run.
- `figures/speed_vs_memory.png`: steady speed against Γ/Γ_F (there is no flow sweep in this test).
- `figures/heatmaps.png`: drop-centred wavefield at carrier phase cos(Ωτ/2) = 1, rows = model, columns = memory, shared colour scale.
- `figures/wave_linecut.png`: the same fields along y = y_drop.
- `figures/runs/*.png`: the standard `plot_stuff` figure of each run. Subplot 5 uses each model's own memory decay.
- `from_rest/`: the same runs started at rest without the push (tiny random kick only), with their own `results.csv` and figures. The walking direction there is random (±x).
- `data/*.mat`: reduced results per run (git-ignored; rerun to regenerate).
