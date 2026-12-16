"""Replay fixed-position ZTF image checks, not orbital linkage or blind selection."""
import argparse
import csv
from concurrent.futures import ThreadPoolExecutor
import hashlib
from pathlib import Path
from urllib.request import urlopen

from astropy.io import fits
from astropy.wcs import WCS
import numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates

HERE = Path(__file__).resolve().parent


def fetch(cache, url, expected):
    target = cache / url.split("/")[-1]
    if not target.exists():
        with urlopen(url, timeout=70) as response:
            body = response.read(45_000_001)
        if len(body) > 45_000_000 or not body.startswith(b"SIMPLE"):
            raise ValueError(f"Invalid FITS response: {url}")
        part = target.with_suffix(target.suffix + ".part")
        part.write_bytes(body)
        if hashlib.sha256(body).hexdigest() != expected:
            raise ValueError(f"Archive checksum changed: {url}")
        part.replace(target)
    if hashlib.sha256(target.read_bytes()).hexdigest() != expected:
        raise ValueError(f"Checksum mismatch for {target.name}")
    return target


def measure(row, cache):
    image_file = fetch(cache, row["archive_url"], row["download_sha256"])
    ra, dec = float(row["ra_deg"]), float(row["dec_deg"])
    with fits.open(image_file) as hdus:
        hdu = next(h for h in hdus if h.header.get("NAXIS") == 2 and h.header.get("CTYPE1"))
        header = hdu.header
        stem = row["ztf_product_base"].split("_")
        assert (int(header["CCDID"]), int(header["QID"])) == (int(stem[3][1:]), int(stem[5][1:]))
        x, y = map(float, WCS(header).all_world2pix(ra, dec, 0))
        ix, iy = round(x), round(y)
        data = hdu.data[iy-40:iy+41, ix-40:ix+41].astype(float)
    assert data.shape == (81, 81), "Candidate is too close to a detector edge"
    Y, X = np.indices(data.shape)
    radius = np.hypot(X-40, Y-40)
    annulus = (radius > 9) & (radius < 38)
    filtered = gaussian_filter(np.nan_to_num(data, nan=np.nanmedian(data[annulus])),
                               float(header["SEEING"])/2.355)
    background = filtered[annulus]
    median = np.median(background)
    noise = 1.4826*np.median(abs(background-median))
    peak = map_coordinates(filtered, [[40+y-iy], [40+x-ix]], order=1)[0]
    return row["date"], row["product_type"], (peak-median)/noise


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cache", type=Path, default=Path("ztf-fits-cache"))
    arg = ap.parse_args()
    arg.cache.mkdir(parents=True, exist_ok=True)
    with (HERE/"pixel-inputs.csv").open(newline="") as f:
        rows = list(csv.DictReader(f))
    failed = False
    print("date,product_type,fixed_local_MAD_score")
    with ThreadPoolExecutor(max_workers=2) as pool:
        for row, task in zip(rows, [pool.submit(measure, row, arg.cache) for row in rows]):
            try:
                date, kind, score = task.result()
                print(f"{date},{kind},{score:.4f}")
            except Exception as exc:
                failed = True
                print(f"{row['date']},UNAVAILABLE,{exc}")
    return int(failed)


if __name__ == "__main__":
    raise SystemExit(main())
