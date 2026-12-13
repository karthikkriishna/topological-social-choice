"""Figures for the README.   python experiments/figures.py"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.patches import Polygon  # noqa: E402

from topochoice.nerves import preference_complex  # noqa: E402
from topochoice.preferences import label, orders, relations  # noqa: E402

FIG = Path(__file__).resolve().parents[1] / "figures"
FIG.mkdir(exist_ok=True)
BLUE, ORANGE, INK, INK_2 = "#257de0", "#f47230", "#191919", "#666666"
plt.rcParams.update({
    "figure.facecolor": "white", "savefig.facecolor": "white", "savefig.dpi": 170, "font.size": 10,
    "axes.titlesize": 10.5, "axes.titleweight": "bold", "axes.titlelocation": "left",
})

# Vertex positions for the 3-alternative complex.
# Outer triangle = one Condorcet cycle (1>2, 2>3, 3>1); inner = the other.
POS = {}
for rel, ang, rad in [((0, 1), 90, 1.0), ((1, 2), 210, 1.0), ((2, 0), 330, 1.0),
                      ((0, 2), 150, 0.24), ((2, 1), 30, 0.24), ((1, 0), 270, 0.24)]:
    POS[rel] = (rad * np.cos(np.radians(ang)), rad * np.sin(np.radians(ang)))


def preference_complex_figure():
    C = preference_complex(3)
    assert C.f_vector() == [6, 12, 6]
    fig, ax = plt.subplots(figsize=(6.2, 5.6))
    for o in orders(3):
        tri = [POS[r] for r in relations(o)]
        ax.add_patch(Polygon(tri, closed=True, facecolor="#dbe8f8", edgecolor=INK_2, lw=0.9))
        # label at the incentre, which sits well inside even thin triangles
        A, B, Cc = (np.array(p) for p in tri)
        a, b, c = np.linalg.norm(B - Cc), np.linalg.norm(A - Cc), np.linalg.norm(A - B)
        cx, cy = (a * A + b * B + c * Cc) / (a + b + c)
        ax.text(cx, cy, " > ".join(label(o)), ha="center", va="center", fontsize=8, color=INK)
    for cyc, name in [([(0, 1), (1, 2), (2, 0)], "1 > 2 > 3 > 1"), ([(0, 2), (2, 1), (1, 0)], "1 > 3 > 2 > 1")]:
        xs = [POS[r][0] for r in cyc + cyc[:1]]
        ys = [POS[r][1] for r in cyc + cyc[:1]]
        ax.plot(xs, ys, color=ORANGE, lw=2.6, zorder=3)
    for rel, (x, y) in POS.items():
        ax.plot(x, y, "o", color=INK, ms=5, zorder=4)
        dx, dy = (x * 0.13, y * 0.13) if abs(x) + abs(y) > 0.8 else (-x * 0.62, -y * 0.62)
        ax.text(x + dx, y + dy, f"{rel[0] + 1}{rel[1] + 1}", ha="center", va="center", fontsize=11, fontweight="bold")
    ax.text(0, -0.84, "outer and inner orange triangles: the two Condorcet cycles\n"
            "(not filled in: no ranking contains them)", ha="center", fontsize=8.5, color=INK_2)
    ax.set_xlim(-1.2, 1.2)
    ax.set_ylim(-1.0, 1.22)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title("The preference complex for 3 alternatives: an annulus")
    fig.savefig(FIG / "preference_complex.png", bbox_inches="tight")
    plt.close(fig)


def averaging_rule_figure():
    """Two voters with linear preferences on R^2, i.e. unit vectors on a circle.

    'Average the two directions' is anonymous and unanimous but cannot be
    continuous: it breaks exactly where the voters are opposed.
    """
    n = 400
    th = np.linspace(0, 2 * np.pi, n, endpoint=False)
    T1, T2 = np.meshgrid(th, th, indexing="xy")
    out = np.arctan2(np.sin(T1) + np.sin(T2), np.cos(T1) + np.cos(T2)) % (2 * np.pi)
    opposed = np.abs(np.cos(T1) + np.cos(T2)) + np.abs(np.sin(T1) + np.sin(T2)) < 2e-2
    out[opposed] = np.nan

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.4), gridspec_kw={"width_ratios": [1, 1.25]})
    ax = axes[0]
    im = ax.imshow(out, origin="lower", extent=[0, 2 * np.pi, 0, 2 * np.pi], cmap="twilight", interpolation="nearest")
    ax.plot([0, np.pi], [np.pi, 2 * np.pi], color=INK, lw=1.4, ls="--")
    ax.plot([np.pi, 2 * np.pi], [0, np.pi], color=INK, lw=1.4, ls="--")
    ticks = [0, np.pi, 2 * np.pi]
    ax.set_xticks(ticks, ["0", "π", "2π"])
    ax.set_yticks(ticks, ["0", "π", "2π"])
    ax.set_xlabel("voter 1's direction θ₁")
    ax.set_ylabel("voter 2's direction θ₂")
    ax.set_title("(a) average direction of the two voters")
    cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04, ticks=ticks)
    cb.ax.set_yticklabels(["0", "π", "2π"])
    ax.text(np.pi * 0.42, np.pi * 1.72, "undefined on the\ndashed line θ₂ = θ₁ ± π", fontsize=8.5, ha="center",
            bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="none", alpha=0.85))

    ax = axes[1]
    t = np.linspace(0, 2 * np.pi, 2001)
    y = np.arctan2(np.sin(t), np.cos(t) + 1.0)  # voter 2 fixed at θ₂ = 0
    y[np.abs(t - np.pi) < 4e-3] = np.nan
    ax.plot(t, y, color=BLUE, lw=2)
    ax.axvline(np.pi, color=INK_2, lw=0.8, ls=":")
    ax.set_xticks([0, np.pi / 2, np.pi, 1.5 * np.pi, 2 * np.pi], ["0", "π/2", "π", "3π/2", "2π"])
    ax.set_yticks([-np.pi / 2, 0, np.pi / 2], ["−π/2", "0", "π/2"])
    ax.set_xlabel("voter 1's direction θ₁  (voter 2 fixed at θ₂ = 0)")
    ax.set_ylabel("social direction")
    ax.set_title("(b) one slice: a jump of π where the voters are opposed")
    ax.grid(color="#e6e6e6", lw=0.6)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    fig.tight_layout()
    fig.savefig(FIG / "averaging_rule.png", bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    preference_complex_figure()
    averaging_rule_figure()
    print("figures written to", FIG)
