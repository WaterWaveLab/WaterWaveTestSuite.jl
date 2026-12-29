# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
"""Sampling, refinement and two-field tangents from the worked Julia examples."""
from pathlib import Path
import sys

from anim_helper import draw_sequence
from style import hs, np, plt, save


def read(key):
    return np.loadtxt(Path(sys.argv[1]) / (key + ".csv"), delimiter=",", skiprows=2)


def drawing(fig, key, description):
    if problems := hs.check_overlaps(fig):
        raise ValueError((key, problems))
    save(fig, key, description)


def phase():
    data = read("phase")
    t, eta, _, trial, _ = data.T
    fig, ax = plt.subplots(figsize=(hs.WIDTH, 2.55))
    ax.axhline(0, color=hs.MIST, lw=.7)
    ax.plot(t, eta, color=hs.NAVY, label="Reference")
    ax.plot(t, trial, color=hs.WINE, ls=hs.DASHES[1], label="Extra turn")
    ax.plot(t[::240], eta[::240], "D", color=hs.TEAL, mfc="white", ms=6, label="Saved states")
    ax.set(xlabel="Time", ylabel="Scaled elevation", xlim=(-.035, 2.035),
           xticks=np.arange(0, 2.1, .25), ylim=(-1.12, 1.12))
    hs.legend_outside(fig)
    drawing(fig, "mode_samples", "The two elevations agree at the three saved times but separate between them.")

    def state(ax, frame):
        _, x, y, u, v = frame
        angle = np.linspace(0, 2*np.pi, 241)
        ax.plot(np.cos(angle), np.sin(angle), color=hs.MIST, lw=1.1)
        ax.plot([x, u], [y, v], color=hs.TEAL, ls=hs.DASHES[2], lw=1.4)
        for i, (a, b, label) in enumerate(((x, y, "Reference"), (u, v, "Extra turn"))):
            ax.plot([0, a], [0, b], **hs.series(i), markevery=[1], ms=6-i*2, label=label)
        ax.set(xlim=(-1.16, 1.16), ylim=(-1.16, 1.16), xticks=[-1, 0, 1],
               yticks=[-1, 0, 1], aspect="equal")

    draw_sequence("phase_turn", "The chord between the two rotating unit states becomes a diameter at half time.",
                  data[:241:5], (0, 12, 24), state, lambda r: f"t = {r[0]:.2f}",
                  "Scaled elevation", "Scaled velocity", height=2.6)


def refinement():
    data = read("steps")
    paths = [data[data[:, 0] == n] for n in np.unique(data[:, 0])]
    fig, ax = plt.subplots(figsize=(hs.WIDTH, 2.5))
    for i in (0, 1):
        ax.plot(paths[0][:, 1], paths[0][:, i+2]*1e6, **hs.series(i),
                label=["Elevation", "Velocity"][i])
    ax.set(xlabel="Time", ylabel="Signed error (millionths)", xlim=(-.02, 1.02),
           xticks=np.arange(0, 1.01, .125))
    hs.legend_outside(fig)
    drawing(fig, "midpoint_components", "The two errors are positive for the sixteen-step rotation at unit time.")

    def path(ax, rows):
        ax.set_yscale("asinh", linear_width=.2)
        ax.axhspan(0, 1, color=hs.SAND)
        ax.axhline(1, color=hs.WINE, ls=hs.DASHES[1], lw=1.1)
        ax.plot(rows[:, 1], rows[:, 4], **hs.series(0), markevery=[-1], ms=5)
        ax.set(xlim=(0, 1.04), ylim=(0, 56), xticks=[0, .5, 1])
        ax.set_yticks([0, .2, 1, 10, 40], ["0", "0.2", "1", "10", "40"])
        ax.minorticks_off()

    draw_sequence("midpoint_floor", "The mode error enters the shaded band below the single precision floor as the step count rises.",
                  paths, (0, 24, 48), path, lambda p: f"n = {int(p[0, 0])}",
                  "Time", "Error / floor")


def operators():
    depth, velocity = read("parts").T
    fig, ax = plt.subplots(figsize=(hs.WIDTH, 2.12))
    ax.barh([1, 0], depth, height=.48, color=hs.NAVY, label="From depth")
    ax.barh([1, 0], velocity, height=.48, left=depth, color=hs.TEAL,
            hatch="///", edgecolor="white", lw=.4, label="From velocity")
    ax.set_yticks([1, 0], ["Mass flux", "Velocity flux"])
    ax.set(xlim=(0, 7.2), ylim=(-.48, 1.48), xlabel="Directional derivative")
    hs.legend_outside(fig)
    drawing(fig, "flux_parts", "Depth and velocity contribute three and four to the first component and one and six to the second.")

    data = read("actions")
    exact = data[-1, 1:3]

    def response(ax, frame):
        # Compare flux increments along v, retaining their common signed scale.
        s, a, b, _, _ = frame
        for i, (value, label) in enumerate(((exact, "Flux derivative"), ((a, b), "Trial action"))):
            ax.plot([0, value[0]], [0, value[1]], **hs.series(i),
                    markevery=[1], ms=6-i*2, label=label)
        ax.plot([a, exact[0]], [b, exact[1]], color=hs.TEAL, ls=hs.DASHES[2], lw=1.4)
        ax.set(xlim=(0, 7.6), ylim=(0, 7.6), xticks=[0, 3, 7], yticks=[0, 4, 7], aspect="equal")

    draw_sequence("flux_recovery", "The trial action moves from (3, 4) to the flux derivative (7, 7) while its transpose passes every pairing.",
                  data, (0, 20, 40), response, lambda r: f"s = {r[0]:.2f}",
                  "Mass flux response", "Velocity flux response", height=2.65)


if __name__ == "__main__":
    phase()
    refinement()
    operators()
