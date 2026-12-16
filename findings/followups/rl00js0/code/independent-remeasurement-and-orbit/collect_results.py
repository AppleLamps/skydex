"""Collect per-frame measurement JSONs, fit summaries and the unverified-frame audit into compact tables.
Usage: collect_results.py OUT_DIR DEST_DIR"""
import csv
import json
import sys

out, dest = sys.argv[1], sys.argv[2]
frames = [
    ("cfht_1938240", "detection", "CFHT MegaCam 1938240p ccd16", "w"),
    ("cfht_1938241", "detection", "CFHT MegaCam 1938241p ccd16", "w"),
    ("cfht_1938242", "detection", "CFHT MegaCam 1938242p ccd16", "w"),
    ("cfht_1938250", "detection", "CFHT MegaCam 1938250p ccd16", "w"),
    ("decam_857769", "detection", "DECam 857769 S18", "i"),
    ("decam_863505", "detection", "DECam 863505 S7", "g"),
    ("decam_863510", "detection", "DECam 863510 N20", "g"),
    ("cfht2023_2880160p", "detection (trailed PSF)", "CFHT MegaCam 2880160p ccd17", "w"),
    ("cfht2023_2880169p", "detection (trailed PSF)", "CFHT MegaCam 2880169p ccd17", "w"),
    ("cfht2023_2880173p", "detection (trailed PSF)", "CFHT MegaCam 2880173p ccd17", "w"),
    ("ctl_987952", "static-sky control at 2019-05-14 position", "DECam 987952 N21", "i"),
    ("ctl_1194310", "static-sky control at 2019-05-14 position", "DECam 1194310 N9", "i"),
    ("ctl_1033444", "static-sky control at 2019-05-14 position", "DECam 1033444 N9", "i"),
    ("ctl_1298620", "static-sky control at 2019-05-14 position", "DECam 1298620 S16", "i"),
    ("ctl_413735", "static-sky control at 2019-05-14 position", "DECam 413735 S5", "r"),
    ("forced_1033449", "forced at predicted 2021-09-16 position", "DECam 1033449 N4", "i"),
    ("forced_1034619", "forced at predicted 2021-09-18 position", "DECam 1034619 N17", "z"),
]
rows = []
for key, role, frame, band in frames:
    j = json.load(open(f"{out}/{key}.json"))
    rows.append(dict(frame=frame, band=band, role=role, mid_utc=j["mid_utc"], ra_deg=round(j["ra"], 7),
                     dec_deg=round(j["dec"], 7), sigma_arcsec=round(max(j["sigma_ra_arcsec"], j["sigma_dec_arcsec"]), 3),
                     snr_vs_300_random_apertures=round(j["snr_empirical"], 2),
                     random_apertures_ge_target=j["blank_ge_target"], fwhm_arcsec=round(j["fwhm_arcsec"], 2),
                     lim5_gaiaG_scale=round(j["lim5_gaiaG_scale"], 2),
                     mag_gaiaG_scale=None if j["mag_gaiaG_scale"] is None else round(j["mag_gaiaG_scale"], 2),
                     gaia_stars_in_local_fit=j["n_stars_fit"], star_rms_arcsec=round(max(j["star_rms_x"], j["star_rms_y"]), 3)))
with open(f"{dest}/measurements.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n"); w.writeheader(); w.writerows(rows)

fits = {}
for k in ("fit_v2", "fit_v2_all", "fit_v2_drop2016", "fit_v2_drop2019", "fit_v2_drop2023", "fit_v2_drop2025"):
    j = json.load(open(f"{out}/{k}.json"))
    fits[k] = dict(n_obs=j["n_obs"], dropped=j["dropped"], chi2=round(j["chi2"], 3), dof=j["dof"],
                   rms_1d_arcsec=round(j["rms_1d_arcsec"], 4),
                   elements_bary_ecl_J2000_epoch_JD2460862_TDB={k2: round(v, 6) for k2, v in j["elements"].items()},
                   sigma={k2: round(v, 6) for k2, v in j["sigma"].items()},
                   residuals=[dict(r, dra=round(r["dra"], 3), ddec=round(r["ddec"], 3)) for r in j["resid"]],
                   held_out=[{k2: (round(v, 3) if isinstance(v, float) else v) for k2, v in r.items()}
                             for r in j.get("held_out", [])])
json.dump(fits, open(f"{dest}/orbit_fits.json", "w"), indent=1)

occ = {}
for k in ("occ_v2_all", "occ_v2_no2026"):
    j = json.load(open(f"{out}/{k}.json"))
    occ[k] = {k2: (round(v, 4) if isinstance(v, float) else v) for k2, v in j.items()}
json.dump(occ, open(f"{dest}/occultation_2027-04-21.json", "w"), indent=1)
print("wrote measurements.csv, orbit_fits.json and occultation_2027-04-21.json")
