"""The six plots of the README."""

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib import font_manager
from matplotlib.collections import LineCollection
from matplotlib.colors import LinearSegmentedColormap

import coastlines
import params

DEG = 180 / np.pi
T = params.T
INK, GREY, GRID = "#191919", "#666666", "#e6e6e6"
BLUE, ORANGE, GREEN, YELLOW = "#257de0", "#f47230", "#00b894", "#f2a600"
FONT = "Inter" if "Inter" in font_manager.get_font_names() else "DejaVu Sans"

mpl.rcParams.update({
    "font.family": FONT, "font.size": 10, "text.color": INK,
    "mathtext.fontset": "custom", "mathtext.rm": FONT, "mathtext.it": FONT + ":italic", "axes.unicode_minus": False,
    "axes.edgecolor": GRID, "axes.labelcolor": GREY, "axes.linewidth": 0.8, "xtick.color": GREY, "ytick.color": GREY,
    "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8,
    "xtick.major.size": 0, "xtick.minor.size": 0, "ytick.major.size": 0, "ytick.minor.size": 0,
    "lines.solid_capstyle": "round", "lines.solid_joinstyle": "round", "legend.frameon": False,
})  # fmt: skip


def new_figure(height, title, subtitle, rows=1, **margins):
    fig, axes = plt.subplots(rows, 1, figsize=(8.8, height), dpi=200, sharex=True)
    fig.subplots_adjust(**{"left": 0.085, "right": 0.985, "top": 0.75, "bottom": 0.13, **margins})
    add_title(fig, title, subtitle)
    return fig, axes


def add_title(fig, title, subtitle):
    height = fig.get_size_inches()[1]
    fig.text(0.012, 1 - 0.12 / height, title, fontsize=13.5, fontweight="semibold", va="top")
    fig.text(0.012, 1 - 0.40 / height, subtitle, fontsize=10, color=GREY, va="top")


def legend_above(ax, handles=None, labels=None):
    if handles is None:
        handles, labels = ax.get_legend_handles_labels()
    leg = ax.legend(handles, labels, ncol=4, loc="lower right", bbox_to_anchor=(1, 0.99), handlelength=1.4,
                    columnspacing=1.6, borderaxespad=0)  # fmt: skip
    for line in leg.get_lines():
        line.set_linewidth(2.4)


def limit(ax, y, text):
    ax.axhline(y, color=GREY, lw=1.5, ls=(0, (4, 2.7)), zorder=1)
    ax.annotate(text, (1, y), xycoords=("axes fraction", "data"), xytext=(0, 3), textcoords="offset points",
                ha="right", va="bottom", color=GREY, fontsize=9)  # fmt: skip


def mission_overview(sim, path):
    fig, (top, bottom) = new_figure(
        5.0, "The satellite stops tumbling, turns to the Earth and stays there",
        "One continuous run of 10 orbits (rate error: highest value in each minute)",
        rows=2, top=0.82, bottom=0.095, hspace=0.16)  # fmt: skip
    det, p3 = sim["t_det"] / T, sim["t_p3"] / T
    for ax in (top, bottom):
        ax.axvspan(0, det, color="#f1f1f1", lw=0, zorder=0)
        ax.axvspan(det, p3, color="#dcdcdc", lw=0, zorder=0)
        ax.set(yscale="log", xlim=(0, 10), xticks=range(11))

    minutes = len(sim["t"]) // 300
    per_minute = sim["rate_err"][: minutes * 300].reshape(minutes, 300).max(axis=1) * DEG
    top.plot((np.arange(minutes) + 0.5) * 60 / T, per_minute, color=BLUE, lw=1.6)
    top.set(ylim=(5e-3, 40), ylabel="Rate error [°/s]")
    top.set_yticks([0.01, 0.1, 1, 10], ["0.01", "0.1", "1", "10"])
    limit(top, params.RATE_REQ * DEG, f"limit {params.RATE_REQ * DEG:.3f} °/s")

    bottom.plot(sim["t"][::5] / T, sim["err"][::5], color=BLUE, lw=1.2)
    bottom.set(ylim=(0.3, 300), ylabel="Pointing error [°]", xlabel="Time [orbits, 1 orbit = 95.6 min]")
    bottom.set_yticks([1, 10, 100], ["1", "10", "100"])
    limit(bottom, params.ERR_REQ, f"limit {params.ERR_REQ}°")

    minutes_pointing = round((sim["t_p3"] - sim["t_det"]) / 60)
    for x, text, ha in [(det / 2, "Detumbling", "center"), (det, f"Pointing ({minutes_pointing} min)", "left"),
                        (5.8, "Targeting", "center")]:  # fmt: skip
        top.text(x, 1.03, text, transform=top.get_xaxis_transform(), ha=ha, va="bottom", fontweight="medium")
    fig.savefig(path)


def detumbling(sim, path):
    k = sim["t"] <= sim["t_det"]
    t, w = sim["t"][k] / 60, sim["w"][k] * DEG
    total = np.linalg.norm(w, axis=1)
    fig, ax = new_figure(3.7, f"Detumbling brings the spin from {total[0]:.1f} °/s to 0.5 °/s in {t[-1]:.0f} minutes",
                         "True body rates with the B-dot law on the three magnetic coils")  # fmt: skip
    for i, (color, label) in enumerate([(BLUE, "x (roll)"), (ORANGE, "y (pitch)"), (GREEN, "z (yaw)")]):
        ax.plot(t, w[:, i], color=color, lw=1.1, label=label, zorder=3 - i * 0.1)
    ax.plot(t, total, color=INK, lw=2, label="total rate", zorder=4)
    ax.set(xlim=(0, t[-1]), ylim=(-15, 20), xlabel="Time [min]", ylabel="Body rate [°/s]")
    legend_above(ax)
    fig.savefig(path)


def disturbance_torques(sim, path):
    fig, ax = new_figure(3.7, "The magnetic torque is about 1,000 times larger than the others",
                         "Disturbance torques in the last two phases", right=0.80, top=0.80)  # fmt: skip
    k = np.flatnonzero(sim["t"] >= sim["t_det"])
    x = sim["t"][k] / T
    for name, color, label, y_label in [("M_mag", BLUE, "magnetic\n(residual dipole)", None),
                                        ("M_drag", ORANGE, "air drag", 7.6e-9),
                                        ("M_srp", GREEN, "solar pressure", 3.0e-9),
                                        ("M_gg", YELLOW, "gravity gradient", 1.05e-9)]:  # fmt: skip
        M = np.linalg.norm(sim[name][k], axis=1)
        ax.plot(x[::10], M[::10], color=color, lw=1.8)
        ax.annotate(label, (10, M[-1]), xytext=(1.035, y_label or M[-1]), textcoords=("axes fraction", "data"),
                    fontsize=9.5, va="center",
                    arrowprops=dict(arrowstyle="-", color=color, lw=1.6, shrinkA=2, shrinkB=0))  # fmt: skip
    ax.set(yscale="log", xlim=(x[0], 10), ylim=(5e-10, 2e-5), xticks=range(2, 11))
    ax.set(xlabel="Time [orbits]", ylabel="Torque [N·m]")
    fig.savefig(path)


def magnetic_field_map(sim, field, path):
    fig = plt.figure(figsize=(8.8, 5.15), dpi=200)
    add_title(
        fig,
        "The magnetic field seen by the satellite",
        "IGRF-14 model up to degree 13, at 550 km altitude, with the ground track of the first 3 orbits",
    )
    ax = fig.add_axes([0.06, 0.17, 0.91, 0.685])
    lat, lon = -89.9 + np.arange(181) * 179.8 / 180, np.arange(361) - 180.0
    blues = LinearSegmentedColormap.from_list(
        "blues", ["#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0e3d7e"]
    )
    filled = ax.contourf(lon, lat, field, levels=np.arange(17.5, 52.6, 2.5), cmap=blues)
    ax.contour(lon, lat, field, levels=np.arange(20, 51, 5), colors="white", linewidths=0.6, alpha=0.7)

    for ring in coastlines.rings():
        seg = np.stack([ring[:-1], ring[1:]], axis=1)
        wraps = abs(seg[:, 0, 0] - seg[:, 1, 0]) > 90
        map_edge = (abs(seg[:, :, 0]) > 179.5).all(axis=1) | (seg[:, :, 1] < -84.5).all(axis=1)
        ax.add_collection(LineCollection(seg[~wraps & ~map_edge], colors="white", linewidths=0.9, capstyle="round"))

    k = np.flatnonzero(sim["t"] <= 3 * T)[::50]
    r, t = sim["r_N"][k], sim["t"][k]
    track_lon = (np.degrees(np.arctan2(r[:, 1], r[:, 0]) - params.theta_G0 - params.wE * t) + 180) % 360 - 180
    track_lat = np.degrees(np.arcsin(r[:, 2] / np.linalg.norm(r, axis=1)))
    jumps = np.flatnonzero(abs(np.diff(track_lon)) > 180) + 1
    x, y = np.insert(track_lon, jumps, np.nan), np.insert(track_lat, jumps, np.nan)
    ax.plot(x, y, color="white", lw=3.6)
    ax.plot(x, y, color=ORANGE, lw=1.8)
    ax.plot(x[0], y[0], "o", ms=9, mfc=ORANGE, mec="white", mew=1.6)
    ax.annotate("start", (x[0], y[0]), xytext=(9, -2), textcoords="offset points", color="white", fontsize=9.5,
                fontweight="semibold", va="center")  # fmt: skip

    ax.set(xlim=(-180, 180), ylim=(-90, 90))
    ax.set_xticks(range(-180, 181, 60), ["180°", "120° W", "60° W", "0°", "60° E", "120° E", "180°"])
    ax.set_yticks(range(-60, 61, 30), ["60° S", "30° S", "0°", "30° N", "60° N"])
    ax.grid(False)
    ax.spines[:].set_visible(False)
    scale = fig.add_axes([0.36, 0.075, 0.33, 0.02])
    bar = fig.colorbar(filled, cax=scale, orientation="horizontal", ticks=[20, 30, 40, 50])
    bar.outline.set_visible(False)
    scale.tick_params(labelsize=9)
    scale.grid(False)
    fig.text(0.35, 0.085, "Field strength [µT]", ha="right", va="center", fontsize=9.5, color=GREY)
    fig.savefig(path)


def attitude_determination(sim, path):
    fig, ax = new_figure(3.7, "The rate estimate survives when the Sun sensor sees nothing",
                         "Yaw rate during the first 2 minutes, when the satellite tumbles at 17 °/s")  # fmt: skip
    k = sim["t"] <= 120
    each_second = np.flatnonzero(k)[::5]
    t, valid = sim["t"][each_second], sim["valid"][each_second] > 0.5
    edges = np.r_[0, np.flatnonzero(np.diff(valid)) + 1, len(valid)]
    ax.plot(sim["t"][k], sim["w"][k, 2] * DEG, color=BLUE, lw=2, label="true rate")
    ax.step(t, sim["w_est"][each_second, 2] * DEG, where="post", color=ORANGE, lw=1.8, label="on-board estimate")
    measured = [(t[i], t[min(j, len(t) - 1)]) for i, j in zip(edges[:-1], edges[1:]) if valid[i]]
    for i, (start, end) in enumerate(measured):
        ax.axvspan(start, end, color="#dcdcdc", lw=0, zorder=0, label=None if i else "Sun and field measured")
    ax.set(xlim=(0, 120), ylim=(-16, 16), yticks=range(-15, 16, 5), xlabel="Time [s]", ylabel="Yaw rate [°/s]")
    legend_above(ax)
    fig.savefig(path)


def pitch_error_budget(sim, path):
    def pitch(A):
        return 0.5 * (A[:, 2, 0] - A[:, 0, 2]) * DEG

    t_wheel = sim["t_p3"] + abs(params.h_bias) / 1e-5  # the wheel has reached its speed
    k = np.flatnonzero(sim["t"] >= t_wheel)
    k = k[k % 5 == 0]
    D = sim["A_est"][k] @ sim["A_BN"][k].transpose(0, 2, 1)
    seen, estimation = pitch(D @ sim["A_BL"][k]), pitch(D)
    x = sim["t"][k] / T
    fig, ax = new_figure(3.7, "The sensors limit the accuracy, not the controller",
                         "Pitch angle during targeting, once the wheel has reached its speed")  # fmt: skip
    ax.plot(x, seen - estimation, color=BLUE, lw=1.8, label="real pointing error")
    ax.plot(x, estimation, color=ORANGE, lw=1.2, label="attitude determination error")
    ax.plot(x, seen, color=GREEN, lw=1.0, label="error seen by the controller")
    ax.set(xlim=(x[0], 10), xticks=range(2, 11), ylim=(-1.75, 1.75), yticks=np.arange(-1.5, 1.6, 0.5))
    ax.set(xlabel="Time [orbits]", ylabel="Pitch error [°]")
    legend_above(ax)
    fig.savefig(path)


def draw_all(sim, field, folder):
    mission_overview(sim, folder / "mission_overview.png")
    detumbling(sim, folder / "detumbling.png")
    disturbance_torques(sim, folder / "disturbance_torques.png")
    magnetic_field_map(sim, field, folder / "magnetic_field_map.png")
    attitude_determination(sim, folder / "attitude_determination.png")
    pitch_error_budget(sim, folder / "pitch_error_budget.png")
    plt.close("all")
