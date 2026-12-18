# Plan, written before any depth was computed (2026-12-17)
Parent ephemeris (fixed): discovery BLS P=3.962088279, T0=1328.724249 BTJD, dur 2.185980 h (held-out test); fit P=3.9620626, T0=2560.94480, T14=2.324 h (all-data tests).
Own detrender (no wotan, no Lomb-Scargle prewhitening): per sector linear LSQ of rotation harmonics x quadratic amplitude drift + B-spline trend, asymmetric clipping. No transit mask anywhere, so target and null are treated alike.
T1 held-out S87-98 at discovery ephemeris; null = independent random cyclic time shift of every sector (keeps in-sector red noise, kills coherence). Pass: p < 0.01.
T2 blind BLS 0.5-40 d on S1-69 2-min; same null, full search repeated on each shuffle -> per-star look-elsewhere FAP. Pass: FAP < 0.01. Also inverted flux.
T3 blind BLS on S87-98 alone (report whatever rank 3.962 d gets).
T4 other reductions: TARS, TGLC, CDIPS, eleanor-lite, T16.
T5 comparison 2-min stars, same pipeline and ephemeris. Pass: target is the deepest in SNR.
T6 period/epoch match of P, 2P, P/2 against TCE tables, VSX, Gaia DR3 EBs, TESS EB catalogue.
T7 event-level jackknife and dependence on stellar-rotation phase.
Failure of T1 or T2 -> kind: correction. Otherwise kind: follow-up.
