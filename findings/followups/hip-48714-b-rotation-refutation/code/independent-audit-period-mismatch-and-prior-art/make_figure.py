"""Diagnostic figure for the GJ 373 audit; called by `audit.py --plot` (plain Matplotlib)."""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BLUE, ORANGE, GREY, DARK = "#1f5fa8", "#c8580a", "#8a8a8a", "#222222"


def draw(path, d):
    plt.rcParams.update({"font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9, "legend.fontsize": 8,
                         "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.spines.top": False,
                         "axes.spines.right": False, "xtick.direction": "out", "ytick.direction": "out",
                         "legend.frameon": False, "axes.titlelocation": "left", "savefig.dpi": 200})
    P, K, e, w, tp = d["feng"]
    out = d["out"]
    p_avc = out["period"]["p_avc"]
    fig, axs = plt.subplots(2, 2, figsize=(7.2, 5.4))
    (a, b), (c, e_ax) = axs

    # a: periodograms near the claimed period
    per = 1 / d["freqs"]
    m = (per > 15.5) & (per < 21)
    a.plot(per[m], d["pgs"]["RVC"][m], color=GREY, lw=1, ls="--", label="RV, uncorrected (RVC)")
    a.plot(per[m], d["pgs"]["HALPHA"][m], color=ORANGE, lw=1.3, ls="-.", label="Hα index")
    a.plot(per[m], d["pgs"]["AVC"][m], color=BLUE, lw=1.6, label="RV, zero-point corrected (AVC)")
    a.plot([P, P], [0, 0.78], color=DARK, lw=0.8, ls=":")
    a.text(P + 0.08, 0.70, "claimed planet, 17.818 d", fontsize=8, color=DARK, va="center")
    a.legend(loc="upper left", handlelength=2.2, borderaxespad=0.1)
    a.set_xlabel("Period (d)"); a.set_ylabel("GLS power")
    a.set_ylim(0, 1.3); a.set_xlim(15.5, 21)
    a.set_title("RV and Hα both peak at 17.76 d")

    # b: season phases at the two folding periods
    tm = np.array(out["seasons"]["mean_bjd"]) - 2457000
    for key, col, mk, lab in (("feng", ORANGE, "s", "folded at 17.818 d"), ("avc_best", BLUE, "o", f"folded at {p_avc:.3f} d")):
        ph = np.array(out["phase"][key]["phase_deg"]); er = np.array(out["phase"][key]["e_phase_deg"])
        ph = ph[0] + (ph - ph[0] + 180) % 360 - 180
        b.errorbar(tm, ph, er, color=col, marker=mk, ms=5, lw=1.2, capsize=2, label=lab)
    exp = out["phase"]["expected_drift_from_period_mismatch_deg"]["using_avc_period"]
    p0 = out["phase"]["feng"]["phase_deg"][0]
    b.plot([tm[0], tm[-1]], [p0, p0 + exp], color=DARK, lw=0.9, ls=":", label="expected from the\nperiod mismatch alone")
    b.set_xlabel("Season mean BJD − 2 457 000"); b.set_ylabel("Phase of RV sine (deg)")
    b.set_ylim(220, 400); b.margins(x=0.08)
    b.legend(loc="upper right", handlelength=1.8)
    b.set_title("The phase drift is a period mismatch")

    # c: CARMENES on the published ephemeris
    grid = np.linspace(0, 1, 400)
    mod = d["kepler"](tp + grid * P, P, K, e, w, tp)
    phc = ((d["t"] - tp) / P) % 1.0
    off = np.mean(d["avc"] - d["kepler"](d["t"], P, K, e, w, tp))
    c.errorbar(phc, d["avc"] - off, d["eavc"], fmt="o", ms=3.2, color=BLUE, lw=0.7, alpha=0.9)
    c.plot(grid, mod, color=DARK, lw=1.2)
    c.set_xlabel("Phase on the Feng et al. (2020) ephemeris"); c.set_ylabel("CARMENES RV (m/s)")
    c.set_xlim(-0.03, 1.03)
    c.set_title("Published orbit, not refitted, on CARMENES")
    c.set_ylim(-18, 24)
    c.text(0.98, 0.97, f"n = {len(phc)} spectra; rms {out['carmenes_vs_feng']['rms_offset_only']:.1f} → {out['carmenes_vs_feng']['rms_feng_fixed']:.1f} m/s",
           transform=c.transAxes, ha="right", va="top", fontsize=8, color="#6B6B6B")

    # d: HIRES on the same ephemeris
    phh = ((d["th"] - tp) / P) % 1.0
    k = d["tel"] == "k"
    vv = d["vh"] - np.where(k, d["off"][0], d["off"][1])
    e_ax.errorbar(phh[k], vv[k], d["eh"][k], fmt="s", ms=4, mfc="white", color=ORANGE, lw=0.8, label="pre-2004 CCD (n = %d)" % k.sum())
    e_ax.errorbar(phh[~k], vv[~k], d["eh"][~k], fmt="o", ms=4, color=ORANGE, lw=0.8, label="post-2004 CCD (n = %d)" % (~k).sum())
    e_ax.plot(grid, mod, color=DARK, lw=1.2)
    e_ax.set_xlabel("Phase on the Feng et al. (2020) ephemeris"); e_ax.set_ylabel("Keck/HIRES RV (m/s)")
    e_ax.set_xlim(-0.03, 1.03)
    e_ax.set_ylim(-23, 42)
    e_ax.legend(loc="upper left", handletextpad=0.3)
    e_ax.set_title("Keck/HIRES is compatible with the same orbit")
    for ax, L in zip((a, b, c, e_ax), "abcd"):
        ax.text(-0.16, 1.05, L, transform=ax.transAxes, fontsize=10, fontweight="bold")
    fig.tight_layout(w_pad=2.0, h_pad=1.6)
    fig.savefig(path)
    return fig
