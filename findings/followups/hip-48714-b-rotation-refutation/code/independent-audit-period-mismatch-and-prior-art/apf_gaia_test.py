#!/usr/bin/env python3
"""Second-stage audit for hip-48714-b-rotation-refutation: the Feng et al. (2020) discovery
velocities (APF, Keck, SOPHIE; VizieR J/ApJS/250/29 table2) and Gaia DR4 G epoch photometry.

Inputs in this folder:
  feng2020_table2_hip48714.csv   164 published velocities of HIP48714 (VizieR mirror download)
  gaia_dr4_g_epoch_phot.csv      158 Gaia DR4 G-band transits of source 1051547052218220160
  carmenes_dr1_j09561_627.csv    CARMENES DR1 table (same file as the first-stage audit)
Needs NumPy; --plot needs Matplotlib. Prints every number and writes apf_gaia_results.json.
"""
import csv, json, math, pathlib, sys
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from audit import gls, best_period, phase_amp, wls, sine_design, kepler_rv, wrap, f_sf, baluev_fap, \
    P_FENG, EP_FENG, K_FENG, E_FENG, W_FENG, TP_FENG

RNG = np.random.default_rng(373)
GAIA_T0 = 2455197.5  # Gaia time origin (J2010.0, BJD)


def load(name):
    with open(HERE / name) as f:
        return list(csv.DictReader(f))


def nightly(t, v, e):
    """Inverse-variance nightly means; error = max(propagated, scatter/sqrt(n))."""
    key = np.floor(t).astype(int)
    T, V, E, N = [], [], [], []
    for k in np.unique(key):
        m = key == k
        w = 1 / e[m] ** 2
        mu = (w * v[m]).sum() / w.sum()
        err = 1 / math.sqrt(w.sum())
        if m.sum() > 1:
            err = max(err, float(np.std(v[m], ddof=1)) / math.sqrt(m.sum()))
        T.append((w * t[m]).sum() / w.sum()); V.append(mu); E.append(err); N.append(int(m.sum()))
    return np.array(T), np.array(V), np.array(E), np.array(N)


def seasons_of(t, gap=60.0):
    s = np.zeros(len(t), int)
    s[1:] = np.cumsum(np.diff(t) > gap)
    return s


def main():
    out = {}
    R = load("feng2020_table2_hip48714.csv")
    inst = np.array([r["instrument"] for r in R])
    tb, vb, eb = (np.array([float(r[k]) for r in R]) for k in ("bjd", "rv", "err"))
    out["counts"] = {k: int((inst == k).sum()) for k in ("APF", "KECK", "SOPHIE")}
    print("Feng+2020 table2 rows for HIP48714:", out["counts"], "(paper text: 119 APF, 22 Keck, 12 SOPHIE)")
    a = inst == "APF"
    ta, va, ea, na = nightly(tb[a], vb[a], eb[a])
    n = len(ta)
    out["apf"] = {"n_raw": int(a.sum()), "n_nights": n, "bjd_min": float(ta.min()), "bjd_max": float(ta.max())}
    print(f"APF: {a.sum()} exposures on {n} nights, BJD {ta.min():.1f} to {ta.max():.1f}")

    # jitter that makes a constant+sine fit have chi2_red = 1 is close to 5 m/s; use the same floor as stage 1
    JIT = 5.0
    wa = 1 / (ea ** 2 + JIT ** 2)
    one = np.ones(n)

    # --- fixed published orbit on APF nights
    mod = kepler_rv(ta, P_FENG, K_FENG, E_FENG, W_FENG, TP_FENG)
    r0 = va - np.average(va, weights=wa)
    r1 = (va - mod) - np.average(va - mod, weights=wa)
    b, r, chi, cov = wls(np.column_stack([one, mod / K_FENG]), va, wa)
    out["apf"].update({"rms_const": float(r0.std()), "rms_feng_fixed": float(r1.std()),
                       "K_free": float(b[1]), "e_K_free": float(math.sqrt(cov[1, 1] * chi / (n - 2)))})
    print(f"  rms: constant {r0.std():.2f}, published orbit fixed {r1.std():.2f} m/s; K free = {b[1]:.2f} +/- {out['apf']['e_K_free']:.2f} m/s")

    # --- blind period in APF nights
    T = ta.max() - ta.min()
    fr = np.arange(1 / 80.0, 1 / 2.0, 1 / (20 * T))
    p = gls(ta, va, one, fr)
    i = int(p.argmax())
    mx = np.concatenate([gls(ta, RNG.permuted(np.tile(va, (250, 1)), axis=1), one, fr).max(axis=1) for _ in range(8)])
    pl, epl, _ = best_period(ta, va, wa, 17.3, 18.3)
    bs = [best_period(ta[ix], va[ix], wa[ix], 17.3, 18.3, n=801)[0] for ix in (RNG.integers(0, n, n) for _ in range(500))]
    out["apf"].update({"gls_peak_d": 1 / fr[i], "gls_power": float(p[i]), "fap_perm_2_80d": float((mx >= p[i]).mean()),
                       "p_local": pl, "e_p_local_profile": epl, "e_p_local_boot": float(np.std(bs))})
    print(f"  blind GLS 2-80 d: peak {1/fr[i]:.3f} d, power {p[i]:.2f}, permutation FAP {out['apf']['fap_perm_2_80d']:.3f}")
    print(f"  best sine period in 17.3-18.3 d: {pl:.3f} +/- {epl:.3f} (profile) / {np.std(bs):.3f} (bootstrap)")

    # --- joint CARMENES AVC + APF nights: one sine, separate zero points
    C = load("carmenes_dr1_j09561_627.csv")
    tc = np.array([float(r["BJD"]) for r in C]); vc = np.array([float(r["AVC"]) for r in C]); ec = np.array([float(r["E_AVC"]) for r in C])
    ha = np.array([float(r["HALPHA"]) for r in C])
    tj = np.concatenate([tc, ta]); vj = np.concatenate([vc, va]); wj = np.concatenate([1 / (ec ** 2 + JIT ** 2), wa])
    isc = np.concatenate([np.ones(len(tc)), np.zeros(n)]).astype(bool)
    nj = len(tj)
    t0 = tc[0]
    def design(P, groups=None):
        ang = 2 * np.pi * (tj - t0) / P
        cols = [isc.astype(float), (~isc).astype(float)]
        if groups is None:
            cols += [np.cos(ang), np.sin(ang)]
        else:
            for g in np.unique(groups):
                m = groups == g
                cols += [np.where(m, np.cos(ang), 0.0), np.where(m, np.sin(ang), 0.0)]
        return np.column_stack(cols)
    ps = np.linspace(17.3, 18.3, 4001)
    chi_one = np.array([wls(design(P), vj, wj)[2] for P in ps])
    k = int(chi_one.argmin()); pj = ps[k]
    sc = chi_one[k] / (nj - 5)
    ok = chi_one <= chi_one[k] + sc
    lo = k
    while lo > 0 and ok[lo - 1]: lo -= 1
    hi = k
    while hi < len(ps) - 1 and ok[hi + 1]: hi += 1
    epj = 0.5 * (ps[hi] - ps[lo])
    # secondary minima (cycle-count aliases between the data sets)
    order = np.argsort(chi_one)
    out["joint"] = {"n": nj, "p_best": float(pj), "e_p": float(epj), "chi2_best": float(chi_one[k]),
                    "chi2_at_feng": float(wls(design(P_FENG), vj, wj)[2]),
                    "dchi2_feng_scaled": float((wls(design(P_FENG), vj, wj)[2] - chi_one[k]) / sc),
                    "p_minus_feng_sigma": float((pj - P_FENG) / math.hypot(epj, EP_FENG))}
    b, r, chi, cov = wls(design(pj), vj, wj)
    out["joint"]["K"] = float(math.hypot(b[2], b[3])); out["joint"]["rms"] = float(r.std())
    print(f"\nJoint CARMENES+APF ({nj} points, {tj.max()-tj.min():.0f} d): one sine, P = {pj:.3f} +/- {epj:.3f} d, K = {out['joint']['K']:.2f} m/s, rms {r.std():.2f}")
    print(f"  chi2 penalty for forcing 17.818 d: {out['joint']['dchi2_feng_scaled']:.1f} (scaled); P - Feng = {out['joint']['p_minus_feng_sigma']:+.1f} sigma")

    # seasons across both sets (gap > 60 d in the merged time series, per instrument)
    sc_ = seasons_of(tc); sa_ = seasons_of(ta)
    groups = np.concatenate([sc_, sa_ + sc_.max() + 1])
    lab = [f"CARMENES {i+1}" for i in range(sc_.max() + 1)] + [f"APF {i+1}" for i in range(sa_.max() + 1)]
    rows = []
    for P, key in ((pj, "joint_best"), (17.768, "carmenes_best"), (P_FENG, "feng")):
        rr = []
        for g in np.unique(groups):
            m = groups == g
            if m.sum() < 6:
                rr.append(None); continue
            amp, ph, eph, rms = phase_amp(tj[m], vj[m], np.ones(m.sum()), P, t0)
            rr.append({"label": lab[g], "n": int(m.sum()), "mean_bjd": float(tj[m].mean()), "amp": amp, "phase": ph % 360, "e_phase": eph})
        rows.append((key, P, rr))
        print(f"  season sine fits at P = {P:.3f} d:")
        for x in rr:
            if x: print(f"    {x['label']:11s} n={x['n']:2d} <BJD>={x['mean_bjd']:.0f}  K={x['amp']:5.2f} m/s  phase={x['phase']:6.1f} +/- {x['e_phase']:.1f} deg")
    out["seasons"] = {key: {"period": P, "rows": rr} for key, P, rr in rows}
    # coherence F-test at free P: one sine vs per-season sine (seasons with >= 6 points only get own terms)
    big = np.array([g for g in np.unique(groups) if (groups == g).sum() >= 6])
    g2 = np.where(np.isin(groups, big), groups, big[0])
    chi_sea = min(wls(design(P, g2), vj, wj)[2] for P in np.linspace(17.3, 18.3, 1001))
    k1, k2 = 5, 3 + 2 * len(np.unique(g2))
    F = ((chi_one[k] - chi_sea) / (k2 - k1)) / (chi_sea / (nj - k2))
    out["joint"]["coherence_F"] = float(F); out["joint"]["coherence_dof"] = [k2 - k1, nj - k2]
    out["joint"]["coherence_p"] = float(f_sf(F, k2 - k1, nj - k2))
    print(f"  coherence test, one sine vs free amplitude and phase per season: F({k2-k1},{nj-k2}) = {F:.2f}, p = {out['joint']['coherence_p']:.4f}")

    # --- Gaia DR4 G photometry
    G = load("gaia_dr4_g_epoch_phot.csv")
    tg = np.array([float(r["g_obs_time"]) for r in G]) + GAIA_T0
    mg = np.array([float(r["g_mag"]) for r in G])
    # clip gross outliers (5 MAD)
    med = np.median(mg); mad = 1.4826 * np.median(np.abs(mg - med))
    keep = np.abs(mg - med) < 5 * mad
    tg, mg = tg[keep], mg[keep]
    Tg = tg.max() - tg.min()
    frg = np.arange(1 / 100.0, 1 / 2.0, 1 / (20 * Tg))
    pg = gls(tg, mg, np.ones(len(tg)), frg)
    ig = int(pg.argmax())
    mxg = np.concatenate([gls(tg, RNG.permuted(np.tile(mg, (100, 1)), axis=1), np.ones(len(tg)), frg).max(axis=1) for _ in range(10)])
    plg, eplg, _ = best_period(tg, mg, np.ones(len(tg)), 17.3, 18.3)
    amp_g = phase_amp(tg, mg, np.ones(len(tg)), plg, t0)[0]
    out["gaia"] = {"n": int(len(tg)), "n_clipped": int((~keep).sum()), "bjd_min": float(tg.min()), "bjd_max": float(tg.max()),
                   "gls_peak_d": 1 / frg[ig], "gls_power": float(pg[ig]), "fap_perm_2_100d": float((mxg >= pg[ig]).mean()),
                   "fap_baluev": baluev_fap(float(pg[ig]), tg, len(tg), frg.max()),
                   "p_local": plg, "e_p_local": eplg, "semi_amp_mmag": 1000 * amp_g, "rms_mmag": 1000 * float(mg.std())}
    print(f"\nGaia DR4 G: {len(tg)} transits ({(~keep).sum()} clipped), BJD {tg.min():.0f} to {tg.max():.0f}")
    print(f"  GLS 2-100 d peak {1/frg[ig]:.3f} d, power {pg[ig]:.2f}, permutation FAP {out['gaia']['fap_perm_2_100d']:.3f} (Baluev {out['gaia']['fap_baluev']:.1e}); "
          f"local period {plg:.3f} +/- {eplg:.3f} d; semi-amplitude {1000*amp_g:.1f} mmag")

    # RV amplitude a spot signal of this photometric size can produce: |dPsi/dt| * R = A * v_eq
    R_SUN_KM, R_STAR = 695700.0, 0.63          # stellar radius from the NASA Exoplanet Archive overview
    v_eq = 2 * math.pi * R_STAR * R_SUN_KM / (plg * 86400.0) * 1000.0
    frac = amp_g * math.log(10) / 2.5
    out["gaia"].update({"v_eq_ms": v_eq, "flux_semi_amp": frac, "ffprime_rv_scale_ms": frac * v_eq})
    print(f"  flux semi-amplitude {100*frac:.2f}% x equatorial velocity {v_eq:.0f} m/s = {frac*v_eq:.1f} m/s (upper scale of the FF' RV term)")

    # --- photometric FF' test: phase of RV and of H-alpha against Gaia brightness, common period
    lag = {}
    for P in (plg, pj):
        res = {}
        for name, (tt, yy) in {"AVC": (tc, vc), "HALPHA": (tc, ha), "APF": (ta, va)}.items():
            f_y = phase_amp(tt, yy, np.ones(len(tt)), P, t0)[1]
            f_g = phase_amp(tg, -mg, np.ones(len(tg)), P, t0)[1]     # -mag = brightness
            d0 = wrap(f_y - f_g)
            bsd = []
            for _ in range(1000):
                i1 = RNG.integers(0, len(tt), len(tt)); i2 = RNG.integers(0, len(tg), len(tg))
                bsd.append(wrap(phase_amp(tt[i1], yy[i1], np.ones(len(tt)), P, t0)[1]
                                - phase_amp(tg[i2], -mg[i2], np.ones(len(tg)), P, t0)[1]))
            sd = float(np.sqrt(np.mean(wrap(np.array(bsd) - d0) ** 2)))
            res[name] = {"lag_deg": d0, "sd": sd}
            print(f"  lag({name} - Gaia brightness) at P = {P:.3f} d: {d0:+.0f} +/- {sd:.0f} deg")
        lag[f"{P:.3f}"] = res
    out["lag_vs_gaia"] = lag
    print("  (a dark-spot FF' signal predicts RV - brightness = +90 deg and H-alpha - brightness near 180 deg)")

    json.dump(out, open(HERE / "apf_gaia_results.json", "w"), indent=1, default=float)
    print("\nwrote apf_gaia_results.json")
    return dict(out=out, ta=ta, va=va, ea=ea, tc=tc, vc=vc, ec=ec, tg=tg, mg=mg, frg=frg, pg=pg, pj=pj, plg=plg, t0=t0)


if __name__ == "__main__":
    d = main()
    if "--plot" in sys.argv:
        from make_figure2 import draw
        draw(HERE / "figure_apf_gaia.png", d)
