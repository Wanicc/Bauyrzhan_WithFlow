"""Test 5 figure: upstream walker over the depth ramp, full model (alpha = 0.26),
against the strobed model.

Reads trajectories.csv and summary.csv in this folder (run_test5.m; one row per T_F per
flux) and the strobed reference with 6 mm sponges, sigma_max T_F = 3 (the strongest
sponge run for the sloped test; its README shows the result hardly depends on sigma),
../FullModel_SlopedTest_alpha026_Sponge_sigma3/trajectories.csv in the Numerics folder.
Writes speed_vs_depth.png. Needs only matplotlib:  python plot_test5.py

Columns used: flux_mm3_s, depth_mm, walker_speed_mm_s (positive = upstream).
The strobed walker was set to U_0 = 5.9 mm/s (its phase); here U_0 is this model's
own free speed at Gamma/Gamma_F = 0.95 (summary.csv).
"""
import csv
from collections import defaultdict
from pathlib import Path

import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
REF = Path(r"C:/Users/20223540/OneDrive - TU Eindhoven/Research/Experimental results/Numerics"
           r"/FullModel_SlopedTest_alpha026_Sponge_sigma3/trajectories.csv")
FLUX_COLORS = ["#86b6ef", "#5598e7", "#256abf", "#104281"]
INK, MUTED, GRID = "#0b0b0b", "#898781", "#e6e5e1"
H_DEEP, H_SHALLOW = 30.0, 10.0


def tracks(path):
    out = defaultdict(lambda: ([], []))
    with path.open(encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            depth, speed = out[float(row["flux_mm3_s"])]
            depth.append(float(row["depth_mm"]))
            speed.append(float(row["walker_speed_mm_s"]))
    return out


ours = tracks(HERE / "trajectories.csv")
ref = tracks(REF) if REF.exists() else {}
with (HERE / "summary.csv").open(encoding="utf-8") as handle:
    U0 = float(next(csv.DictReader(handle))["U_0_mm_s"])

figure, axis = plt.subplots(figsize=(8, 4.8), constrained_layout=True)
axis.grid(True, color=GRID, linewidth=0.8)
axis.set_axisbelow(True)
for side in ("top", "right"):
    axis.spines[side].set_visible(False)
for side in ("left", "bottom"):
    axis.spines[side].set_color(MUTED)
axis.tick_params(colors=MUTED, labelcolor=INK)
axis.axhline(0, color=MUTED, linewidth=1, linestyle=":")
for color, Q in zip(FLUX_COLORS, sorted(ours)):
    if Q in ref:
        axis.plot(*ref[Q], color=color, linewidth=1.2, linestyle="--")
    axis.plot(*ours[Q], color=color, linewidth=2, label=f"Q = {Q:g} mm$^3$/s")
axis.plot([], [], color=MUTED, linewidth=2, label=f"unstrobed model ($U_0$ = {U0:.2f} mm/s)")
if ref:
    axis.plot([], [], color=MUTED, linewidth=1.2, linestyle="--",
              label="strobed model ($U_0$ = 5.9 mm/s, $\\sigma_{max}T_F$ = 3)")
axis.set_xlim(H_DEEP + 1, H_SHALLOW - 1)  # deep (start) on the left
axis.set_xlabel("local depth  $h$  (mm)", color=INK)
axis.set_ylabel("walker speed, upstream positive  (mm/s)", color=INK)
axis.set_title("Upstream walker over a depth ramp ($\\Gamma/\\Gamma_F$ = 0.95, $\\alpha$ = 0.26)\n"
               "10 mm channel + 6 mm sponges", color=INK, fontsize=11)
axis.legend(frameon=False, loc="upper right", fontsize=9)
figure.savefig(HERE / "speed_vs_depth.png", dpi=200)
print("wrote", HERE / "speed_vs_depth.png")
