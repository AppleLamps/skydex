"""Second diagnostic figure (APF + Gaia); called by `apf_gaia_test.py --plot` (plain Matplotlib)."""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from audit import kepler_rv, P_FENG, K_FENG, E_FENG, W_FENG, TP_FENG

BLUE, ORANGE, GREEN, DARK = "#1f5fa8", "#c8580a", "#2e7d4f", "#222222"


def draw(path, d):
    plt.rcParams.update({"font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9, "legend.fontsize": 8,
                         "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.spines.top": False,
                         "axes.spines.right": False, "legend.frameon": False, "axes.titlelocation": "left",
                         "savefig.dpi": 200})
    out = d["out"]
    fig, (a, b, c) = plt.subplots(1, 3, figsize=(7.2, 2.9))

    # a: Gaia G folded at its own period
    P = d["plg"]
    ph = ((d["tg"] - d["t0"]) / P) % 1.0
    mm = 1000 * (d["mg"] - np.median(d["mg"]))
    a.plot(ph, mm, "o", ms=2.6, color=GREEN, alpha=0.75)
    X = np.column_stack([np.ones_like(ph), np.cos(2 * np.pi * ph), np.sin(2 * np.pi * ph)])
    co = np.linalg.lstsq(X, mm, rcond=None)[0]
    g = np.linspace(0, 1, 200)
    a.plot(g, co[0] + co[1] * np.cos(2 * np.pi * g) + co[2] * np.sin(2 * np.pi * g), color=DARK, lw=1.2)
    a.invert_yaxis()
    a.set_xlabel(f"Phase at {P:.2f} d"); a.set_ylabel("Gaia G − median (mmag)")
    a.set_title("Gaia photometry: 17.76 d")
    a.text(0.03, 0.04, f"n = {len(ph)} transits", transform=a.transAxes, fontsize=8, color="#6B6B6B")

    # b: season phases over CARMENES + APF
    for key, col, mk, off in (("carmenes_best", BLUE, "o", -12), ("joint_best", ORANGE, "s", 12)):
        rows = [r for r in out["seasons"][key]["rows"] if r]
        x = np.array([r["mean_bjd"] for r in rows]) - 2457000 + off
        y = np.array([r["phase"] for r in rows]); e = np.array([r["e_phase"] for r in rows])
        y = y[0] + (y - y[0] + 180) % 360 - 180
        isapf = np.array([r["label"].startswith("APF") for r in rows])
        b.errorbar(x[~isapf], y[~isapf], e[~isapf], fmt=mk, color=col, ms=4.5, lw=1, capsize=2,
                   label=f"folded at {out['seasons'][key]['period']:.3f} d")
        b.errorbar(x[isapf], y[isapf], e[isapf], fmt=mk, color=col, mfc="white", ms=4.5, lw=1, capsize=2)
    b.set_xlabel("Season mean BJD − 2 457 000"); b.set_ylabel("Phase of RV sine (deg)")
    b.set_ylim(130, 470)
    b.legend(loc="upper left", handletextpad=0.2, borderaxespad=0.1)
    b.text(0.04, 0.04, "filled: CARMENES\nopen: APF", transform=b.transAxes, ha="left", fontsize=8, color="#6B6B6B")
    b.set_title("No single period keeps phase")

    # c: APF nights on the published orbit
    pha = ((d["ta"] - TP_FENG) / P_FENG) % 1.0
    mod = kepler_rv(TP_FENG + g * P_FENG, P_FENG, K_FENG, E_FENG, W_FENG, TP_FENG)
    off = np.mean(d["va"] - kepler_rv(d["ta"], P_FENG, K_FENG, E_FENG, W_FENG, TP_FENG))
    c.errorbar(pha, d["va"] - off, d["ea"], fmt="o", ms=3, color=ORANGE, lw=0.7)
    c.plot(g, mod, color=DARK, lw=1.2)
    c.set_ylim(-26, 30)
    c.set_xlabel("Phase on the Feng et al. orbit"); c.set_ylabel("APF nightly RV (m/s)")
    c.set_title("APF: the discovery data")
    c.text(0.97, 0.95, f"n = {len(pha)} nights", transform=c.transAxes, ha="right", va="top", fontsize=8, color="#6B6B6B")
    for ax, L in zip((a, b, c), "abc"):
        ax.text(-0.2, 1.06, L, transform=ax.transAxes, fontsize=10, fontweight="bold")
    fig.tight_layout(w_pad=1.2)
    fig.savefig(path)
    return fig
