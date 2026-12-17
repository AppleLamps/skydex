#!/usr/bin/env python3
"""Independent audit of the Skydex finding hip-48714-b-rotation-refutation (GJ 373).

Inputs (both re-downloaded from the public archives, not copied from the parent):
  carmenes_dr1_j09561_627.csv  CARMENES DR1 SERVAL+RACCOON table for Karmn J09561+627
                               (carmenes.cab.inta-csic.es DR1 public page), 29 of its columns
  hires_cls_hip48714.csv       Keck/HIRES velocities of hip48714 from the California Legacy
                               Survey table legacy_data.csv (github.com/leerosenthalj/CLSI)

Needs NumPy; add --plot (needs Matplotlib) to redraw figure.png next to this file.
Every number quoted in the follow-up is printed here and written to audit_results.json.
"""
from __future__ import annotations
import csv, json, math, pathlib, sys
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
RNG = np.random.default_rng(48714)

# NASA Exoplanet Archive "ps" default row for HIP 48714 b (Feng et al. 2020), queried 2026-12-16
P_FENG, EP_FENG = 17.818, 0.002
K_FENG, E_FENG, W_FENG, TP_FENG = 9.35, 0.50, 202.0, 2451539.8


def read_csv(name):
    with open(HERE / name) as f:
        rows = list(csv.DictReader(f))
    return rows


def col(rows, key):
    return np.array([float(r[key]) if r[key] not in ("", "nan", "NaN") else np.nan for r in rows])


# ---------------------------------------------------------------- periodogram tools
def gls(t, y, w, freqs):
    """Floating-mean (generalised) Lomb-Scargle power, weights w (normalised inside).
    y may be one series (n,) or a stack (m, n); the result is (nf,) or (m, nf)."""
    w = w / w.sum()
    Y = np.atleast_2d(y)
    yc = Y - (Y * w).sum(axis=1, keepdims=True)
    yy = (w * yc * yc).sum(axis=1)[:, None]
    ang = 2 * np.pi * np.outer(freqs, t)
    c, s = np.cos(ang), np.sin(ang)
    C, S = c @ w, s @ w
    YC, YS = (yc * w) @ c.T, (yc * w) @ s.T
    CC = (c * c) @ w - C * C
    SS = (s * s) @ w - S * S
    CS = (c * s) @ w - C * S
    D = CC * SS - CS * CS
    p = (SS * YC * YC + CC * YS * YS - 2 * CS * YC * YS) / (yy * D)
    return p[0] if np.ndim(y) == 1 else p


def freq_grid(t, pmin=2.0, pmax=200.0, over=20):
    T = t.max() - t.min()
    return np.arange(1.0 / pmax, 1.0 / pmin, 1.0 / (over * T))


def baluev_fap(pmax_power, t, n, fmax):
    """Baluev (2008) upper bound on the false-alarm probability for the GLS."""
    z = pmax_power
    nh, nk = n - 1, n - 3
    w_eff = fmax * math.sqrt(4 * math.pi * np.var(t))
    gam = math.sqrt(2.0 / nh) * math.exp(math.lgamma(nh / 2.0) - math.lgamma((nh - 1) / 2.0))
    tau = gam * w_eff * (1 - z) ** (0.5 * (nk - 1)) * math.sqrt(0.5 * nh * z)
    single = (1 - z) ** (0.5 * nk)
    return 1 - (1 - single) * math.exp(-tau)


def sine_design(t, period, t0):
    ang = 2 * np.pi * (t - t0) / period
    return np.column_stack([np.ones_like(t), np.cos(ang), np.sin(ang)])


def wls(X, y, w):
    A = (X.T * w) @ X
    b = np.linalg.solve(A, (X.T * w) @ y)
    r = y - X @ b
    return b, r, float((w * r * r).sum()), np.linalg.inv(A)


def best_period(t, y, w, lo, hi, n=4001):
    """Best sine period in [lo, hi] (maximum GLS power = minimum chi2) and its 1-sigma
    interval from the chi2 profile after rescaling to chi2_red = 1."""
    fr = np.linspace(1.0 / hi, 1.0 / lo, n)
    p = gls(t, y, w, fr)
    i = int(p.argmax())
    # chi2 = chi2_0 (1 - p); chi2 <= chi2_min (1 + 1/(N-4))
    ok = (1 - p) <= (1 - p[i]) * (1 + 1.0 / (len(t) - 4))
    j = i
    while j > 0 and ok[j - 1]:
        j -= 1
    k = i
    while k < n - 1 and ok[k + 1]:
        k += 1
    return 1 / fr[i], 0.5 * abs(1 / fr[j] - 1 / fr[k]), float(p[i])


def phase_amp(t, y, w, period, t0):
    b, r, chi, cov = wls(sine_design(t, period, t0), y, w)
    s2 = chi / max(1, len(t) - 3)
    cov = cov * s2
    c, s = b[1], b[2]
    amp = math.hypot(c, s)
    phi = math.degrees(math.atan2(s, c))
    g = np.array([-s, c]) / amp ** 2
    return amp, phi, math.degrees(math.sqrt(g @ cov[1:, 1:] @ g)), float(np.sqrt(np.average(r * r, weights=w)))


def wrap(d):
    return (d + 180.0) % 360.0 - 180.0


def kepler_rv(t, P, K, e, w_deg, tp):
    M = 2 * np.pi * (((t - tp) / P) % 1.0)
    E = M.copy()
    for _ in range(60):
        E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    nu = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2))
    w = math.radians(w_deg)
    return K * (np.cos(nu + w) + e * math.cos(w))


def f_sf(F, d1, d2):
    """Survival function of the F distribution through the regularised incomplete beta (series)."""
    x = d2 / (d2 + d1 * F)
    a, b = d2 / 2.0, d1 / 2.0
    # continued fraction (Numerical Recipes betacf)
    def betacf(a, b, x):
        qab, qap, qam = a + b, a + 1, a - 1
        c, d = 1.0, 1 - qab * x / qap
        d = 1 / d if abs(d) > 1e-30 else 1e30
        h = d
        for m in range(1, 300):
            m2 = 2 * m
            aa = m * (b - m) * x / ((qam + m2) * (a + m2))
            d = 1 + aa * d; d = 1 / d if abs(d) > 1e-30 else 1e30
            c = 1 + aa / c; c = c if abs(c) > 1e-30 else 1e-30
            h *= d * c
            aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
            d = 1 + aa * d; d = 1 / d if abs(d) > 1e-30 else 1e30
            c = 1 + aa / c; c = c if abs(c) > 1e-30 else 1e-30
            de = d * c
            h *= de
            if abs(de - 1) < 1e-12:
                break
        return h
    bt = math.exp(math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b) + a * math.log(x) + b * math.log(1 - x))
    if x < (a + 1) / (a + b + 2):
        return bt * betacf(a, b, x) / a
    return 1 - bt * betacf(b, a, 1 - x) / b


def main():
    out = {}
    C = read_csv("carmenes_dr1_j09561_627.csv")
    t = col(C, "BJD")
    avc, eavc = col(C, "AVC"), col(C, "E_AVC")
    rvc, ervc = col(C, "RVC"), col(C, "E_RVC")
    n = len(t)
    T = t.max() - t.min()
    out["carmenes"] = {"n": n, "bjd_min": t.min(), "bjd_max": t.max(), "span_d": T}
    print(f"CARMENES DR1: N={n}, span={T:.1f} d")

    # ---- 1. periodograms -------------------------------------------------------------
    freqs = freq_grid(t)
    series = {
        "AVC": (avc, eavc), "RVC": (rvc, ervc),
        "HALPHA": (col(C, "HALPHA"), col(C, "E_HALPHA")),
        "CAIRT1": (col(C, "CAIRT1"), col(C, "E_CAIRT1")),
        "CAIRT2": (col(C, "CAIRT2"), col(C, "E_CAIRT2")),
        "CAIRT3": (col(C, "CAIRT3"), col(C, "E_CAIRT3")),
        "DLW": (col(C, "DLW"), col(C, "E_DLW")),
        "CRX": (col(C, "CRX"), col(C, "E_CRX")),
        "CCF_FWHM": (col(C, "CCF_FWHM"), col(C, "CCF_E_FWHM")),
        "CCF_CONTRAST": (col(C, "CCF_CONTRAST"), col(C, "CCF_E_CONTRAST")),
        "CCF_BIS": (col(C, "CCF_BIS"), col(C, "CCF_E_BIS")),
    }
    nperm = 2000
    out["gls"] = {}
    pgs = {}
    print("\nGLS 2-200 d (unweighted, floating mean); FAP: Baluev bound and 2000 permutations")
    print(f"{'series':13s} {'P_peak':>8s} {'power':>6s} {'FAP_Baluev':>10s} {'FAP_perm':>9s} {'P_local':>8s} {'+/-':>6s} {'pw@17.818':>9s}")
    wu = np.ones(n)
    for name, (y, e) in series.items():
        p = gls(t, y, wu, freqs)
        pgs[name] = p
        i = int(p.argmax())
        fap_b = baluev_fap(float(p[i]), t, n, freqs.max())
        mx = np.concatenate([gls(t, RNG.permuted(np.tile(y, (250, 1)), axis=1), wu, freqs).max(axis=1)
                             for _ in range(nperm // 250)])
        fap_p = float((mx >= p[i]).mean())
        pl, epl, _ = best_period(t, y, wu, 17.3, 18.3)
        p_at = float(gls(t, y, wu, np.array([1 / P_FENG]))[0])
        out["gls"][name] = {"p_peak": 1 / freqs[i], "power": float(p[i]), "fap_baluev": fap_b,
                            "fap_perm": fap_p, "fap_perm_floor": 1.0 / nperm,
                            "p_local_17p3_18p3": pl, "e_p_local": epl, "power_at_feng": p_at}
        fp = f"<{1/nperm:.0e}" if fap_p == 0 else f"{fap_p:.4f}"
        print(f"{name:13s} {1/freqs[i]:8.3f} {p[i]:6.3f} {fap_b:10.1e} {fp:>9s} {pl:8.3f} {epl:6.3f} {p_at:9.3f}")

    # ---- 2. is the CARMENES RV period Feng's period? ---------------------------------
    w_avc = 1.0 / (eavc ** 2 + 5.0 ** 2)   # 5 m/s jitter floor (parent's ML jitter is 5.4 m/s)
    p_avc, ep_avc, _ = best_period(t, avc, w_avc, 17.3, 18.3)
    p_ha, ep_ha, _ = best_period(t, series["HALPHA"][0], wu, 17.3, 18.3)
    # bootstrap (pairs) period uncertainty for AVC and Halpha
    bs_avc, bs_ha = [], []
    for _ in range(500):
        idx = RNG.integers(0, n, n)
        bs_avc.append(best_period(t[idx], avc[idx], w_avc[idx], 17.3, 18.3, n=801)[0])
        bs_ha.append(best_period(t[idx], series["HALPHA"][0][idx], wu[idx], 17.3, 18.3, n=801)[0])
    sb_avc, sb_ha = float(np.std(bs_avc)), float(np.std(bs_ha))
    e1, e2 = max(ep_avc, sb_avc), max(ep_ha, sb_ha)
    out["period"] = {"p_avc": p_avc, "e_p_avc_profile": ep_avc, "e_p_avc_boot": sb_avc,
                     "p_halpha": p_ha, "e_p_halpha_profile": ep_ha, "e_p_halpha_boot": sb_ha,
                     "p_feng": P_FENG, "e_p_feng": EP_FENG,
                     "avc_minus_feng_sigma": (p_avc - P_FENG) / math.hypot(e1, EP_FENG),
                     "halpha_minus_feng_sigma": (p_ha - P_FENG) / math.hypot(e2, EP_FENG),
                     "avc_minus_halpha_sigma": (p_avc - p_ha) / math.hypot(e1, e2)}
    print(f"\nPeriod near 17.8 d: AVC {p_avc:.3f} +/- {ep_avc:.3f} (profile) / {sb_avc:.3f} (bootstrap); "
          f"Halpha {p_ha:.3f} +/- {ep_ha:.3f} / {sb_ha:.3f}; Feng+2020 {P_FENG} +/- {EP_FENG}")
    print(f"  AVC - Feng = {out['period']['avc_minus_feng_sigma']:+.1f} sigma; Halpha - Feng = "
          f"{out['period']['halpha_minus_feng_sigma']:+.1f} sigma; AVC - Halpha = {out['period']['avc_minus_halpha_sigma']:+.1f} sigma")

    # ---- 3. season phases: drift or period mismatch? ---------------------------------
    season = np.zeros(n, int)
    season[1:] = np.cumsum(np.diff(t) > 60.0)
    ns = season.max() + 1
    t0 = t[0]
    out["seasons"] = {"n_per_season": [int((season == s).sum()) for s in range(ns)],
                      "mean_bjd": [float(t[season == s].mean()) for s in range(ns)]}
    res = {}
    for label, P in (("feng", P_FENG), ("avc_best", p_avc), ("halpha_best", p_ha)):
        rows = []
        for s in range(ns):
            m = season == s
            a, ph, eph, rms = phase_amp(t[m], avc[m], np.ones(m.sum()), P, t0)
            rows.append((a, ph % 360.0, eph, rms))
        drift = wrap(rows[-1][1] - rows[0][1])
        edrift = math.hypot(rows[0][2], rows[-1][2])
        res[label] = {"period": P, "amp": [r[0] for r in rows], "phase_deg": [r[1] for r in rows],
                      "e_phase_deg": [r[2] for r in rows], "drift_first_last_deg": drift,
                      "e_drift_deg": edrift, "sigma": abs(drift) / edrift}
        print(f"Season phases at P={P:.3f} ({label}): " + ", ".join(f"{r[1]:.1f}+/-{r[2]:.1f}" for r in rows)
              + f" | first-to-last {drift:+.1f}+/-{edrift:.1f} deg ({abs(drift)/edrift:.1f} sigma)")
    dt = out["seasons"]["mean_bjd"][-1] - out["seasons"]["mean_bjd"][0]
    expected = -360.0 * dt * (1 / p_avc - 1 / P_FENG)
    expected_ha = -360.0 * dt * (1 / p_ha - 1 / P_FENG)
    res["expected_drift_from_period_mismatch_deg"] = {"dt_d": dt, "using_avc_period": expected, "using_halpha_period": expected_ha}
    print(f"Phase drift a strictly periodic {p_avc:.3f} d signal shows when folded at 17.818 d over {dt:.0f} d: "
          f"{expected:+.1f} deg (Halpha period {p_ha:.3f} d: {expected_ha:+.1f} deg)")
    # coherence F-test: one sine (P free) vs per-season cos/sin at the same free P
    def chi_coh(P):
        return wls(sine_design(t, P, t0), avc, w_avc)[2]
    def chi_sea(P):
        X = np.zeros((n, 1 + 2 * ns)); X[:, 0] = 1
        ang = 2 * np.pi * (t - t0) / P
        for s in range(ns):
            m = season == s
            X[m, 1 + 2 * s], X[m, 2 + 2 * s] = np.cos(ang[m]), np.sin(ang[m])
        return wls(X, avc, w_avc)[2]
    ps = np.linspace(17.3, 18.3, 1001)
    c1 = min(chi_coh(p) for p in ps)
    c2 = min(chi_sea(p) for p in ps)
    k1, k2 = 4, 2 + 2 * ns
    F = ((c1 - c2) / (k2 - k1)) / (c2 / (n - k2))
    pF = f_sf(F, k2 - k1, n - k2)
    res["coherence_ftest"] = {"chi2_single_sine": c1, "chi2_per_season": c2, "F": F, "dof": [k2 - k1, n - k2], "p": pF}
    print(f"Coherence test (single sine, P free, vs per-season amplitude+phase): F({k2-k1},{n-k2}) = {F:.2f}, p = {pF:.3f}")
    out["phase"] = res

    # ---- 4. AVC - Halpha lag with uncertainty ----------------------------------------
    ha = series["HALPHA"][0]
    lag = {}
    for P in (17.73, p_ha, p_avc, P_FENG):
        _, f1, _, _ = phase_amp(t, avc, wu, P, t0)
        _, f2, _, _ = phase_amp(t, ha, wu, P, t0)
        bs = []
        for _ in range(1000):
            idx = RNG.integers(0, n, n)
            a1 = phase_amp(t[idx], avc[idx], wu, P, t0)[1]
            a2 = phase_amp(t[idx], ha[idx], wu, P, t0)[1]
            bs.append(wrap(a1 - a2))
        bs = np.array(bs)
        d = wrap(f1 - f2)
        sd = float(np.sqrt(np.mean(wrap(bs - d) ** 2)))
        lo, hi = np.percentile(wrap(bs - d), [2.5, 97.5]) + d
        lag[f"{P:.3f}"] = {"lag_deg": d, "boot_sd_deg": sd, "ci95": [float(lo), float(hi)]}
        print(f"Lag AVC - Halpha at P={P:.3f}: {d:+.1f} +/- {sd:.1f} deg (95% {lo:+.0f}..{hi:+.0f})")
    out["lag"] = lag

    # ---- 5. line-shape correlations --------------------------------------------------
    def pear(a, b):
        return float(np.corrcoef(a, b)[0, 1])
    def spear(a, b):
        return pear(np.argsort(np.argsort(a)).astype(float), np.argsort(np.argsort(b)).astype(float))
    out["corr"] = {}
    for name in ("CCF_BIS", "CRX", "DLW", "CCF_FWHM", "HALPHA"):
        y = series[name][0]
        r, rs = pear(avc, y), spear(avc, y)
        perm = np.array([pear(avc, RNG.permutation(y)) for _ in range(20000)])
        pp = float((np.abs(perm) >= abs(r)).mean())
        bsr = []
        for _ in range(4000):
            idx = RNG.integers(0, n, n)
            bsr.append(pear(avc[idx], y[idx]))
        lo, hi = np.percentile(bsr, [2.5, 97.5])
        out["corr"][name] = {"pearson": r, "spearman": rs, "perm_p": pp, "perm_floor": 1 / 20000, "ci95": [float(lo), float(hi)]}
        ppt = f"<{1/20000:.0e}" if pp == 0 else f"{pp:.5f}"
        print(f"r(AVC, {name:9s}) = {r:+.3f} (Spearman {rs:+.3f}; permutation p {ppt}; bootstrap 95% {lo:+.2f}..{hi:+.2f})")

    # ---- 6. slopes -------------------------------------------------------------------
    yr = (t - t.mean()) / 365.25
    X = np.column_stack([np.ones(n), yr])
    sl = {}
    for name, y, e in (("AVC", avc, eavc), ("RVC", rvc, ervc)):
        w = 1 / (e ** 2 + 5.0 ** 2)
        b, r, chi, cov = wls(X, y, w)
        sl[name] = {"slope": float(b[1]), "err": float(math.sqrt(cov[1, 1] * chi / (n - 2)))}
    d = avc - rvc
    b, r, chi, cov = wls(X, d, np.ones(n))
    sl["AVC_minus_RVC"] = {"slope": float(b[1]), "err": float(math.sqrt(cov[1, 1] * chi / (n - 2))),
                           "mean": float(d.mean()), "sd": float(d.std(ddof=1))}
    # slope after removing the rotation sine (does the activity signal bias the trend?)
    Xs = np.column_stack([np.ones(n), yr, np.cos(2 * np.pi * t / p_avc), np.sin(2 * np.pi * t / p_avc)])
    b, r, chi, cov = wls(Xs, avc, w_avc)
    sl["AVC_with_sine"] = {"slope": float(b[1]), "err": float(math.sqrt(cov[1, 1] * chi / (n - 4))), "rms": float(r.std())}
    out["slopes"] = sl
    print("\nSlopes (m/s/yr): " + "; ".join(f"{k} {v['slope']:+.2f}+/-{v['err']:.2f}" for k, v in sl.items()))
    print(f"AVC - RVC: mean {sl['AVC_minus_RVC']['mean']:.1f} m/s, sd {sl['AVC_minus_RVC']['sd']:.1f} m/s")

    # ---- 7. Keck/HIRES ---------------------------------------------------------------
    H = read_csv("hires_cls_hip48714.csv")
    th, vh, eh = col(H, "jd"), col(H, "mnvel"), col(H, "errvel")
    tel = np.array([r["tel"] for r in H])
    nh = len(th)
    Xo = np.column_stack([(tel == "k").astype(float), (tel == "j").astype(float)])
    def hires_fit(extra, jit):
        Xh = np.column_stack([Xo] + extra) if extra else Xo
        w = 1 / (eh ** 2 + jit ** 2)
        b, r, chi, cov = wls(Xh, vh, w)
        ll = -0.5 * float(np.sum(w * r * r - np.log(w) + math.log(2 * math.pi)))
        return b, r, ll, cov
    def best_jit(extra):
        best = None
        for j in np.linspace(0, 20, 401):
            b, r, ll, cov = hires_fit(extra, j)
            if best is None or ll > best[2]:
                best = (b, r, ll, cov, j)
        return best
    b0, r0, ll0, _, j0 = best_jit([])
    model = kepler_rv(th, P_FENG, K_FENG, E_FENG, W_FENG, TP_FENG)
    # (a) Feng orbit with K fixed at 9.35 (no free parameter beyond offsets)
    best = None
    for j in np.linspace(0, 20, 401):
        w = 1 / (eh ** 2 + j ** 2)
        b, r, chi, cov = wls(Xo, vh - model, w)
        ll = -0.5 * float(np.sum(w * r * r - np.log(w) + math.log(2 * math.pi)))
        if best is None or ll > best[1]:
            best = (r, ll, j)
    r_fix, ll_fix, j_fix = best
    # (b) Feng orbit shape with free amplitude
    bK, rK, llK, covK, jK = best_jit([model / K_FENG])
    hir = {"n": nh, "n_pre2004": int((tel == "k").sum()), "n_post2004": int((tel == "j").sum()),
           "rms_offsets_only": float(r0.std()), "jitter_offsets_only": float(j0),
           "rms_feng_fixed": float(r_fix.std()), "jitter_feng_fixed": float(j_fix),
           "dlnL_feng_fixed": ll_fix - ll0,
           "K_free": float(bK[2]), "e_K_free": float(math.sqrt(covK[2, 2])), "dlnL_K_free": llK - ll0,
           "rms_K_free": float(rK.std())}
    hir["dBIC_feng_fixed"] = -2 * (ll_fix - ll0)                    # same number of parameters
    hir["dBIC_K_free"] = -2 * (llK - ll0) + math.log(nh)
    print(f"\nHIRES (CLS): N={nh} ({hir['n_pre2004']} pre-2004 + {hir['n_post2004']} post-2004)")
    print(f"  offsets only: rms {hir['rms_offsets_only']:.2f} m/s, jitter {j0:.2f}")
    print(f"  + Feng+2020 orbit, all elements fixed (K=9.35): rms {hir['rms_feng_fixed']:.2f}, jitter {j_fix:.2f}, dlnL {hir['dlnL_feng_fixed']:+.2f}")
    print(f"  + Feng orbit shape, K free: K = {hir['K_free']:.2f} +/- {hir['e_K_free']:.2f} m/s, rms {hir['rms_K_free']:.2f}, dlnL {hir['dlnL_K_free']:+.2f}, dBIC {hir['dBIC_K_free']:+.1f}")
    # (c) how often does pure noise do as well? shuffle velocities within each CCD era
    def K_stat(v):
        Xh = np.column_stack([Xo, model / K_FENG])
        w = 1 / (eh ** 2 + j0 ** 2)
        b, r, chi, cov = wls(Xh, v, w)
        return b[2] / math.sqrt(cov[2, 2])
    z_obs = K_stat(vh)
    zs = []
    for _ in range(20000):
        v = vh.copy()
        for c in ("k", "j"):
            m = tel == c
            v[m] = RNG.permutation(vh[m])
        zs.append(K_stat(v))
    zs = np.array(zs)
    hir["K_z"] = float(z_obs)
    hir["K_perm_p_one_sided"] = float((zs >= z_obs).mean())
    print(f"  K/sigma_K = {z_obs:.2f}; fraction of within-era shuffles with K/sigma >= observed: {hir['K_perm_p_one_sided']:.4f}")
    # (d) sensitivity: inject the Feng orbit into shuffled residual-free noise
    rec = []
    for _ in range(5000):
        noise = RNG.normal(0, np.sqrt(eh ** 2 + j_fix ** 2))
        v = Xo @ np.array([0.0, 0.0]) + noise + model
        rec.append(K_stat(v))
    rec = np.array(rec)
    thr = np.percentile(zs, 99)
    hir["injection_recovery_frac_at_1pct"] = float((rec >= thr).mean())
    hir["injection_noise_jitter"] = float(j_fix)
    print(f"  injection of the Feng orbit into N(0, err^2+{j_fix:.1f}^2) noise at the real epochs: recovered above the 1% shuffle threshold in {100*hir['injection_recovery_frac_at_1pct']:.0f}% of trials")
    # (e) blind sine search in HIRES near 17.8 d
    fh = np.arange(1 / 19.0, 1 / 16.8, 1.0 / (40 * (th.max() - th.min())))
    resid0 = r0
    ph = gls(th, resid0, np.ones(nh), fh)
    ih = int(ph.argmax())
    mxh = gls(th, RNG.permuted(np.tile(resid0, (1000, 1)), axis=1), np.ones(nh), fh).max(axis=1)
    hir["sine_search"] = {"window_d": [16.8, 19.0], "p_peak": 1 / fh[ih], "power": float(ph[ih]),
                          "fap_window_perm": float((mxh >= ph[ih]).mean()),
                          "power_at_feng": float(gls(th, resid0, np.ones(nh), np.array([1 / P_FENG]))[0])}
    print(f"  blind sine search 16.8-19.0 d on offset-subtracted HIRES: peak {1/fh[ih]:.3f} d, power {ph[ih]:.2f}, "
          f"window FAP {hir['sine_search']['fap_window_perm']:.2f}; power at 17.818 d = {hir['sine_search']['power_at_feng']:.2f}")
    out["hires"] = hir

    # ---- 8. Feng orbit against CARMENES ---------------------------------------------
    mc = kepler_rv(t, P_FENG, K_FENG, E_FENG, W_FENG, TP_FENG)
    b, r, chi, cov = wls(np.column_stack([np.ones(n), mc / K_FENG]), avc, w_avc)
    car = {"K_on_feng_ephemeris": float(b[1]), "e_K": float(math.sqrt(cov[1, 1] * chi / (n - 2))),
           "rms_offset_only": float(np.std(avc)), "rms_feng_fixed": float(np.std(avc - mc - np.mean(avc - mc))),
           "rms_free_sine": float(wls(sine_design(t, p_avc, t0), avc, w_avc)[1].std()),
           "K_sine": float(phase_amp(t, avc, w_avc, p_avc, t0)[0])}
    out["carmenes_vs_feng"] = car
    print(f"\nCARMENES AVC against the Feng ephemeris (phase and shape fixed, K free): K = {car['K_on_feng_ephemeris']:.2f} +/- {car['e_K']:.2f} m/s")
    print(f"  rms: offset only {car['rms_offset_only']:.2f}; Feng orbit fixed {car['rms_feng_fixed']:.2f}; free sine at {p_avc:.3f} d {car['rms_free_sine']:.2f} (semi-amplitude {car['K_sine']:.2f} m/s)")

    # phase test: the Feng ephemeris was fitted without CARMENES; how often does a random
    # time of periastron fit the CARMENES velocities as well as the published one?
    def rms_tp(tp, P=P_FENG):
        m = kepler_rv(t, P, K_FENG, E_FENG, W_FENG, tp)
        d = avc - m
        return float(np.std(d - np.average(d, weights=w_avc)))
    shifts = np.linspace(0, P_FENG, 720, endpoint=False)
    rms_s = np.array([rms_tp(TP_FENG + s) for s in shifts])
    car["phase_scramble_p"] = float((rms_s <= car["rms_feng_fixed"] + 1e-9).mean())
    car["best_shift_d"] = float(shifts[rms_s.argmin()] if shifts[rms_s.argmin()] < P_FENG / 2 else shifts[rms_s.argmin()] - P_FENG)
    car["rms_best_shift"] = float(rms_s.min())
    ncyc = (t.mean() - TP_FENG) / P_FENG
    car["cycles_since_tp"] = float(ncyc)
    car["ephemeris_sigma_at_carmenes_d"] = float(math.hypot(1.0, ncyc * EP_FENG))
    # same test with the period drawn from Feng's posterior width
    draws = []
    for _ in range(4000):
        P = RNG.normal(P_FENG, EP_FENG)
        draws.append(rms_tp(TP_FENG + RNG.uniform(0, P), P))
    car["phase_scramble_p_with_period_error"] = float((np.array(draws) <= car["rms_feng_fixed"]).mean())
    print(f"  {ncyc:.0f} cycles after Feng's T_p; ephemeris 1-sigma there = {car['ephemeris_sigma_at_carmenes_d']:.2f} d; "
          f"best-fitting shift of T_p = {car['best_shift_d']:+.2f} d (rms {car['rms_best_shift']:.2f})")
    print(f"  fraction of random periastron times fitting as well as the published one: {car['phase_scramble_p']:.3f}")

    # ---- 9. dLW after removing a slow trend (Ribas+2023 quote dLW as showing the signal) ----
    yr2 = (t - t.mean()) / 365.25
    dlw = series["DLW"][0]
    Xq = np.column_stack([np.ones(n), yr2, yr2 ** 2])
    dres = dlw - Xq @ np.linalg.lstsq(Xq, dlw, rcond=None)[0]
    pd_ = gls(t, dres, wu, freqs)
    i = int(pd_.argmax())
    out["dlw_detrended"] = {"p_peak": 1 / freqs[i], "power": float(pd_[i]),
                            "power_at_17p76": float(gls(t, dres, wu, np.array([1 / p_ha]))[0]),
                            "fap_baluev": baluev_fap(float(pd_[i]), t, n, freqs.max())}
    print(f"\ndLW after a quadratic detrend: GLS peak {1/freqs[i]:.2f} d (power {pd_[i]:.2f}, Baluev FAP {out['dlw_detrended']['fap_baluev']:.1e}); "
          f"power at {p_ha:.2f} d = {out['dlw_detrended']['power_at_17p76']:.3f}")

    with open(HERE / "audit_results.json", "w") as f:
        json.dump(out, f, indent=1, default=float)
    print("\nwrote audit_results.json")

    if "--plot" in sys.argv:
        sys.path.insert(0, str(HERE))
        from make_figure import draw
        draw(HERE / "figure.png", dict(t=t, avc=avc, eavc=eavc, ha=ha, rvc=rvc, freqs=freqs, pgs=pgs, out=out,
                                       th=th, vh=vh, eh=eh, tel=tel, off=b0, kepler=kepler_rv,
                                       feng=(P_FENG, K_FENG, E_FENG, W_FENG, TP_FENG), gls=gls))


if __name__ == "__main__":
    main()
