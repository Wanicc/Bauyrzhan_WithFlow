"""Test 4 figures: flat bath, full model (alpha = 0.26), against the strobed model.

Reads results_table.csv and burn_in.csv in this folder (run_test4.m) and the strobed
reference ../FullModel_FlatTest_alpha026_Sponge/results_table.csv in the Numerics folder
(6 mm sponge, sigma_max T_F = 10, nonlocal decay, Neumann outer edge: the same walls as
here). Writes speed_vs_flow.png, deviation_vs_flow.png and burn_in_speed.png.
Needs only matplotlib:  python plot_test4.py

Both models are normalised by their own free speed U_0 (strobed: the experimental speeds,
set by its phase; here: the burn-in speed at that memory).
"""
import csv
from collections import defaultdict
from pathlib import Path

import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
REF = Path(r"C:/Users/20223540/OneDrive - TU Eindhoven/Research/Experimental results/Numerics"
           r"/FullModel_FlatTest_alpha026_Sponge/results_table.csv")
MEMORY_COLORS = ["#6da7ec", "#2a78d6", "#104281"]
INK, MUTED, GRID = "#0b0b0b", "#898781", "#e6e5e1"


def style(axis):
    axis.grid(True, color=GRID, linewidth=0.8)
    axis.set_axisbelow(True)
    for side in ("top", "right"):
        axis.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        axis.spines[side].set_color(MUTED)
    axis.tick_params(colors=MUTED, labelcolor=INK)


def read(path):
    with path.open(encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


ours = defaultdict(list)
for r in read(HERE / "results_table.csv"):
    ours[float(r["Gamma_over_Gamma_F"])].append(r)
ref = defaultdict(list)
if REF.exists():
    for r in read(REF):
        if r["model"] == "nonlocal" and r["boundary"] == "neumann":
            ref[float(r["Gamma_over_Gamma_F"])].append(r)
memories = sorted(ours)
U0 = {m: float(ours[m][0]["U_0_mm_s"]) for m in memories}
U0_ref = {m: float(ref[m][0]["U_0_mm_s"]) for m in ref}


def series(rows):
    rows = sorted(rows, key=lambda r: float(r["U_c_over_U_0"]))
    x = [float(r["U_c_over_U_0"]) for r in rows]
    u = [float(r["mean_late_velocity_x_over_U_0"]) for r in rows]
    err = [float(r.get("error_over_U_0", 0) or 0) for r in rows]
    return x, u, err


def label(m):
    s = f"$\\Gamma/\\Gamma_F$ = {m:.2f}  ($U_0$ = {U0[m]:.2f} mm/s"
    if m in U0_ref:
        s += f"; strobed {U0_ref[m]:g}"
    return s + ")"


# ---- speed against flow ---------------------------------------------------
figure, axis = plt.subplots(figsize=(7, 5.2), constrained_layout=True)
style(axis)
axis.plot([-1, 1], [0, 2], color=MUTED, linestyle=":", linewidth=1.5)
axis.axvline(0, color=MUTED, linewidth=0.8)
for color, m in zip(MEMORY_COLORS, memories):
    x, u, _ = series(ours[m])
    axis.plot(x, u, "-o", color=color, linewidth=2, markersize=5, label=label(m))
    if m in ref:
        x, u, _ = series(ref[m])
        axis.plot(x, u, "--", color=color, linewidth=1.3, marker="s", markersize=6,
                  markerfacecolor="none")
axis.plot([], [], "-o", color=MUTED, label="unstrobed model (this test)")
axis.plot([], [], "--s", color=MUTED, markerfacecolor="none", label="strobed model (sponge, nonlocal)")
axis.plot([], [], ":", color=MUTED, label="$u = U_0 + U_c$")
axis.set_xlabel("flow speed  $U_c / U_0$  (< 0: upstream)", color=INK)
axis.set_ylabel("drop speed  $u/U_0$  (late mean)", color=INK)
axis.legend(frameon=False, fontsize=8.5, loc="upper left")
figure.suptitle("Drop on the centreline: walking speed vs. channel flow\n"
                "(10 mm channel + 6 mm sponges, $\\alpha$ = 0.26)", color=INK, fontsize=12)
figure.savefig(HERE / "speed_vs_flow.png", dpi=200)

# ---- deviation from Galilean, one panel per memory ------------------------
figure, axes = plt.subplots(1, len(memories), figsize=(4.3 * len(memories), 4.6),
                            sharey=True, constrained_layout=True)
for axis, color, m in zip(axes, MEMORY_COLORS, memories):
    style(axis)
    axis.axhline(0, color=MUTED, linewidth=0.8)
    axis.axvline(0, color=MUTED, linewidth=0.8)
    x, u, _ = series(ours[m])
    axis.plot(x, [a - 1 - b for a, b in zip(u, x)], "-o", color=color, linewidth=2,
              markersize=5, label="unstrobed model (this test)")
    if m in ref:
        x, u, err = series(ref[m])
        axis.errorbar(x, [a - 1 - b for a, b in zip(u, x)], yerr=err, linestyle="--",
                      color=color, linewidth=1.3, marker="s", markersize=6,
                      markerfacecolor="none", capsize=2, label="strobed model (sponge, nonlocal)")
    axis.set_title(label(m), color=INK, fontsize=10)
    axis.set_xlabel("flow speed  $U_c / U_0$  (< 0: upstream)", color=INK)
axes[0].set_ylabel("deviation from Galilean  $u/U_0 - 1 - U_c/U_0$", color=INK)
axes[0].legend(frameon=False, fontsize=8.5, loc="best")
figure.suptitle("Deviation from Galilean (10 mm channel + 6 mm sponges, $\\alpha$ = 0.26)",
                color=INK, fontsize=12)
figure.savefig(HERE / "deviation_vs_flow.png", dpi=200)

# ---- burn-in -----------------------------------------------------------------
burn = defaultdict(lambda: ([], []))
for r in read(HERE / "burn_in.csv"):
    t, u = burn[float(r["Gamma_over_Gamma_F"])]
    t.append(float(r["time_T_F"]))
    u.append(float(r["speed_mm_s"]) / float(r["U_0_mm_s"]))
figure, axis = plt.subplots(figsize=(10, 5), constrained_layout=True)
style(axis)
axis.axhline(1, color=MUTED, linestyle=":")
for color, m in zip(MEMORY_COLORS, memories):
    axis.plot(*burn[m], color=color, linewidth=1.8, label=label(m))
axis.set_xlabel("time  $t/T_F$", color=INK)
axis.set_ylabel("drop speed  $u/U_0$  (mean over each $T_F$)", color=INK)
axis.set_title("Burn-in without flow (unstrobed model, sponge): convergence to $U_0$",
               color=INK, fontsize=11)
axis.legend(frameon=False)
figure.savefig(HERE / "burn_in_speed.png", dpi=200)
print("wrote speed_vs_flow.png, deviation_vs_flow.png, burn_in_speed.png")
