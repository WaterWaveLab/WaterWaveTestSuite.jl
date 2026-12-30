# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
"""Sampling, refinement, tangents and solver reports from the worked Julia examples."""
from pathlib import Path
import sys

from anim_helper import draw_sequence, fig_to_rgb, save_gif
from style import docs, hs, np, plt, rows, save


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


def report_matrix():
    cells = np.loadtxt(Path(sys.argv[1]) / "reports.csv", dtype=str,
                       delimiter=",", skiprows=2)
    records = {name: row for name, *row in cells}
    names = {"state": "State", "solution": "Solution", "conservation.energy": "Energy",
             "reversal": "Reversal", "precision": "Precision", "well_balanced": "Rest",
             "differentiable": "Tangent", "symmetry": "Shift", "order": "Order"}
    verdicts = {"pass": ("Pass", hs.NAVY), "fail": ("Fail", hs.WINE),
                "omitted": ("Absent", hs.SLATE), "unresolved": ("Missing", hs.OCHRE)}
    fig, (table, ax) = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.8), width_ratios=[1.1, 1])
    table.set(xlim=(-.55, 2.55), ylim=(len(names)-.5, -.5))
    table.set_xticks(range(3), ["Minimal", "Damped", "Full"])
    table.xaxis.tick_top()
    table.set_yticks(range(len(names)), names.values())
    table.tick_params(length=0)
    table.spines[:].set_visible(False)
    for y, name in enumerate(names):
        if y % 2 == 0:
            table.axhspan(y-.5, y+.5, color=hs.SAND, lw=0, gid=f"background-row-{y}")
        for x, verdict in enumerate(records[name][:3]):
            label, color = verdicts[verdict]
            table.text(x, y, label, ha="center", va="center", fontsize=9, color=color)

    tests = ["solution", "conservation.energy", "reversal"]
    ax.set(yscale="log", ylim=(.09, 2e15), xlim=(-.5, 2.5))
    ax.set_xticks(range(3), [names[k] for k in tests])
    ax.set_yticks([1, 1e4, 1e8, 1e12])
    ax.minorticks_off()
    ax.axhline(1, color=hs.SLATE, ls=hs.DASHES[2], lw=1)
    ax.set_title("Damped error / bound", loc="center", fontsize=10)
    for x, name in enumerate(tests):
        measured, bound = map(float, records[name][-2:])
        ratio = measured / bound
        sty = hs.series(int(ratio > 1))
        ax.plot([x, x], [1, ratio], **sty, markevery=[1], ms=5)
        label = f"{ratio:.2f}"
        if ratio >= 100:
            power = int(np.floor(np.log10(ratio)))
            label = rf"${ratio/10**power:.2f} \times 10^{{{power}}}$"
        ax.annotate(label, (x, ratio), xytext=(0, 6), textcoords="offset points",
                    ha="center", color=sty["color"], fontsize=9)
    drawing(fig, "report_matrix", "The minimal report passes with seven of these nine rows absent. "
            "Damping leaves the solution inside its bound but fails energy, reversal "
            "and precision. All nine comparisons pass with full evidence after repair.")


def report_precision(trip):
    fig, (gauge, ax) = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.85))
    gauge.axvspan(3, 6, color=hs.SAND, lw=0)
    gauge.axvline(3, color=hs.SLATE, ls=hs.DASHES[2], lw=1)
    for i, name in enumerate(("Clean", "Damped")):
        gauge.plot(trip[:, 0], trip[:, 2+3*i], **hs.series(i), label=name,
                   markevery=[-1], ms=6-i*3)
    gauge.set(xlabel="Elapsed time", ylabel="Elevation at the origin",
              xlim=(0, 6.2), xticks=range(7), ylim=(-1.15, 1.15))
    gauge.set_yticks([-1, -.5, 0, .5, 1], ["−1", "−0.5", "0", "0.5", "1"])
    hs.legend_outside(gauge)
    data = rows("tut_solver_report")
    types = [r[0] for r in data]
    errors = np.array([r[1:] for r in data], dtype=float)
    for i, name in enumerate(("Generic", "Rounded")):
        ax.plot(types, errors[:, i], **hs.series(i), label=name, ms=7-i*3)
    ax.set(yscale="log", ylabel="Final field error", xlabel="Scalar type",
           xlim=(-.25, 2.25), ylim=(1e-81, 1e-2))
    ax.set_yticks([1e-8, 1e-16, 1e-32, 1e-48, 1e-64, 1e-80])
    ax.minorticks_off()
    hs.grid(ax)
    hs.legend_outside(ax)
    drawing(fig, "report_precision_reversal", "The shaded return trip ends at unit "
            "elevation only without damping. Rounding the frequency to double precision "
            "leaves a visible error floor even with BigFloat.")


def report_reversal(trip):
    # Both editions use the same two panels at each of the selected instants.
    x = np.linspace(0, 1, 257)
    basis = np.array([np.cos(2*np.pi*x), np.sin(2*np.pi*x)])
    frames = trip[::8]
    assert len(frames) == 49

    def draw(wave, loss, i):
        s, t = frames[i, :2]
        wave.plot(x, basis[0], color=hs.SLATE, ls=hs.DASHES[2], lw=1.2, label="Initial")
        wave.axhline(0, color=hs.MIST, lw=.6)
        loss.axvline(3, color=hs.MIST, ls=hs.DASHES[2], lw=1)
        path = trip[:8*i+1]
        for j, name in enumerate(("Clean", "Damped")):
            k = 2 + 3*j
            profile = frames[i, k:k+2] @ basis
            wave.plot(x, profile, color=hs.SERIES[j], ls=hs.DASHES[j], label=name)
            loss.plot(path[:, 0], 100*path[:, k+2], **hs.series(j), markevery=[-1], ms=4)
        wave.set(xlim=(0, 1), ylim=(-1.18, 1.18), xticks=[0, .25, .5, .75, 1])
        wave.set_yticks([-1, 0, 1], ["−1", "0", "1"])
        loss.set(xlim=(-.22, 6.22), ylim=(-1, 12.4), xticks=[0, 3, 6], yticks=[0, 6, 12])
        stage = "Out" if s < 3 else "Reverse" if s == 3 else "Back"
        return stage, t

    fig, axes = plt.subplots(4, 2, figsize=(hs.WIDTH, 4.35), sharex="col", width_ratios=[2, 1])
    for (wave, loss), i in zip(axes, (0, 24, 36, 48)):
        stage, t = draw(wave, loss, i)
        wave.set_ylabel(f"{stage}\nt = {t:g}", rotation=0, labelpad=24, va="center")
    axes[0, 0].set_title("Scaled elevation", loc="center", fontsize=10)
    axes[0, 1].set_title("Energy lost (%)", loc="center", fontsize=10)
    axes[-1, 0].set_xlabel("Position / wavelength")
    axes[-1, 1].set_xlabel("Elapsed time")
    hs.legend_outside(fig)
    drawing(fig, "report_reversal", "A velocity flip at time three sends both waves back "
            "to the origin. Only the clean crest regains its height and retains all its energy.")

    images = []
    fig, (wave, loss) = plt.subplots(1, 2, figsize=(hs.WIDTH, 3.05), dpi=150,
                                    layout="none", width_ratios=[2, 1])
    fig.patch.set_facecolor(hs.PAPER)
    fig.subplots_adjust(left=.105, right=.97, bottom=.2, top=.79, wspace=.47)
    for i in range(len(frames)):
        for ax in (wave, loss):
            ax.clear()
            ax.set_facecolor(hs.PAPER)
        stage, t = draw(wave, loss, i)
        wave.set(xlabel="Position / wavelength", ylabel="Scaled elevation")
        loss.set(xlabel="Elapsed time", ylabel="Energy lost (%)")
        wave.legend(loc="center left", bbox_to_anchor=(.03, .9), ncol=3,
                    bbox_transform=fig.transFigure, borderaxespad=0)
        wave.text(.965, .9, f"{stage}   t = {t:.3f}", transform=fig.transFigure,
                  ha="right", va="center", color=hs.INK, fontsize=10)
        if problems := hs.check_overlaps(fig):
            raise ValueError(("report_reversal", i, problems))
        for ax in (wave, loss):
            box = ax.get_tightbbox(fig.canvas.get_renderer())
            if not fig.bbox.contains(*box.min) or not fig.bbox.contains(*box.max):
                raise ValueError(f"Frame {i} exceeds the canvas")
        images.append(fig_to_rgb(fig))
    plt.close(fig)
    path = save_gif(images, docs / "figures" / "report_reversal.gif",
                    fps=1000/60, end_hold_ms=500, keep_background=True)
    if path.stat().st_size >= 650_000:
        raise ValueError(f"{path} exceeds the size limit")
    print(f"report_reversal: {len(images)} frames, {path.stat().st_size:,} bytes")


def solver_report():
    trip = read("trip")
    report_matrix()
    report_precision(trip)
    report_reversal(trip)


if __name__ == "__main__":
    phase()
    refinement()
    operators()
    solver_report()
