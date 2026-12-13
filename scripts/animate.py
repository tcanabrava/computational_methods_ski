"""Animated jump: the same jump over three real hills, side by side.

Run next to hills.py and make_plots.py:  python animate.py
Writes figures/jump_three_hills.gif
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter

import make_plots as mp
from hills import make_hill, fis_params, along_slope

HILLS = {
    "Okurayama (Sapporo)  K123 / HS137": dict(K=123, HS=137, beta=34.0, v0_kmh=95),
    "Olympiaschanze (Garmisch)  K125 / HS142": dict(K=125, HS=142, beta=34.7, v0_kmh=94.3),
    "Letalnica (Planica)  K200 / HS240": dict(K=200, HS=240, beta=33.2, v0_kmh=108),
}
STEPS_PER_FRAME = 5            # 5 solver steps of 0.01 s = 0.05 s per frame
FPS = 20                       # 20 frames/s x 0.05 s = real time
SCALE = 5.0                    # skis and body drawn 5x bigger so you can see them

# 1. fly the same jump over each hill (the solver, unchanged)
runs = []
for name, public in HILLS.items():
    hill = make_hill(**fis_params(**public))
    ts, path = mp.simulate(mp.make_f(), mp.start_state(0.0), 0.01, hill)
    runs.append(dict(name=name, hill=hill, ts=ts, path=path,
                     dist=along_slope(hill, path[-1, 0])))

# 2. draw the three hills, one panel each, same scale
fig, axes = plt.subplots(3, 1, figsize=(8, 12), sharex=True)
xs = np.linspace(0, 260, 800)
for ax, run in zip(axes, runs):
    ground = run["hill"](xs)
    ax.fill_between(xs, ground, -175, color="0.9")
    ax.plot(xs, ground, color="0.45", lw=1.5)
    ax.set_xlim(0, 260); ax.set_ylim(-175, 12); ax.set_aspect("equal")
    ax.set_title(run["name"], loc="left", fontsize=10)
    ax.grid(alpha=0.25)
    run["trail"], = ax.plot([], [], color="#378ADD", lw=1.5)
    run["ski"], = ax.plot([], [], color="#1D9E75", lw=2.5, solid_capstyle="round")
    run["body"], = ax.plot([], [], color="#534AB7", lw=3, solid_capstyle="round")
    run["dot"], = ax.plot([], [], "o", color="#D85A30", ms=7)
    run["label"] = ax.text(0.99, 0.85, "", transform=ax.transAxes, ha="right", fontsize=10)
axes[-1].set_xlabel("X: forward from take-off (m)")
fig.suptitle("Same jump, three real hills", fontsize=12)
fig.tight_layout()

# 3. one frame = move every jumper forward in time
longest = max(len(r["path"]) for r in runs)
n_frames = longest // STEPS_PER_FRAME + 2 * FPS          # + 2 s pause at the end

def update(k):
    artists = []
    for run in runs:
        path, ts = run["path"], run["ts"]
        i = min(k * STEPS_PER_FRAME, len(path) - 1)
        X, Y, U, beta, phi, omega = path[i]
        ski_angle = phi - mp.THETA
        run["trail"].set_data(path[:i + 1, 0], path[:i + 1, 1])
        run["ski"].set_data([X - 1.3 * SCALE * np.cos(ski_angle), X + 1.3 * SCALE * np.cos(ski_angle)],
                            [Y - 1.3 * SCALE * np.sin(ski_angle), Y + 1.3 * SCALE * np.sin(ski_angle)])
        run["body"].set_data([X, X + 0.9 * SCALE * np.cos(phi)], [Y, Y + 0.9 * SCALE * np.sin(phi)])
        if i == len(path) - 1:                               # landed
            run["dot"].set_data([X], [Y])
            run["label"].set_text(f"landed: {run['dist']:.1f} m")
        else:
            run["dot"].set_data([], [])
            run["label"].set_text(f"t = {ts[i] + mp.T0:.1f} s,  {U * 3.6:.0f} km/h")
        artists += [run["trail"], run["ski"], run["body"], run["dot"], run["label"]]
    return artists

anim = FuncAnimation(fig, update, frames=n_frames, blit=True)
anim.save("figures/jump_three_hills.gif", writer=PillowWriter(fps=FPS))
print("saved figures/jump_three_hills.gif,", n_frames, "frames")
