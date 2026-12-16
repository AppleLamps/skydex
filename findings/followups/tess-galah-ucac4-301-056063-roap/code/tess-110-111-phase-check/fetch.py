"""Retrieve the public inputs into the analysis directory (about 70 MB).
Requires requests, astropy. Reuse an existing cache for repeat runs.
"""

from pathlib import Path
import time, io, zipfile, json, requests
from concurrent.futures import ThreadPoolExecutor
from astropy.io import fits


def fetch(dest, url, params=None):
    path = Path(dest)
    if path.is_file():
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    for attempt in range(4):
        try:
            res = requests.get(url, params=params, timeout=150)
            res.raise_for_status()
            data = res.content
            if path.name.startswith("tess-s"):
                with zipfile.ZipFile(io.BytesIO(data)) as z:
                    (name,) = [i for i in z.namelist() if i.endswith(".fits")]
                    data = z.read(name)
            if path.suffix == ".fits":
                assert data.startswith(b"SIMPLE")
            else:
                json.loads(data)
            path.write_bytes(data)
            return
        except Exception:
            if attempt == 3:
                raise
            time.sleep(2**attempt)


def sector(row):
    n, cam, ccd, start, stop, stamp, rr, cc = row
    url = "https://mast.stsci.edu/tesscut/api/v0.1/astrocut"
    fn = f"tess-s{n:04d}-{cam}-{ccd}_target.fits"
    fetch(fn, url, dict(ra=138.342, dec=-29.914888, x=11, y=11, units="px", sector=n))
    with fits.open(fn) as a:
        assert a[0].header["SECTOR"] == n
        assert (a[0].header["CAMERA"], a[0].header["CCD"]) == (cam, ccd)
        z = a[1].data
        print(n, len(z), "frames, last FFI", z["FFI_FILE"][-1])
    # TDB, geometric ICRF vectors from the solar system barycenter to TESS.
    params = dict(
        format="json",
        COMMAND="'-95'",
        CENTER="'500@0'",
        EPHEM_TYPE="'VECTORS'",
        START_TIME="'JD%s'" % (2457000 + start),
        STOP_TIME="'JD%s'" % (2457000 + stop),
        STEP_SIZE="'1 h'",
        REF_PLANE="'FRAME'",
        OUT_UNITS="'KM-S'",
        VEC_TABLE="'1'",
        CSV_FORMAT="'YES'",
        OBJ_DATA="'NO'",
    )
    fetch(f"vec{n}.json", "https://ssd.jpl.nasa.gov/api/horizons.api", params)
    base = f"https://archive.stsci.edu/missions/tess/models/prf_fitsfiles/start_s0004/cam{cam}_ccd{ccd}/"
    for r in rr:
        for c in cc:
            name = f"tess201910718190{stamp}-prf-{cam}-{ccd}-row{r:04d}-col{c:04d}.fits"
            fetch("prf/" + name, base + name)


def download():
    inputs = [
        (35, 2, 1, 2254, 2281, 1, [1536, 2048], [1580, 2092]),
        (99, 2, 4, 4046, 4074, 1, [1025, 1536], [1069, 1580]),
        (110, 4, 1, 4345, 4371, 2, [513, 1025], [1069, 1580]),
        (111, 3, 1, 4370, 4385, 1, [1536, 2048], [1069, 1580]),
    ]
    base = "https://raw.githubusercontent.com/Belzedar94/tess-galah-ucac4-301-056063-roap/6d645751988a204a04e76d6360036d00663f1cb3/data/"
    fetch("gaia_galah_catalog_snapshot.json", base + "gaia_galah_catalog_snapshot.json")
    with ThreadPoolExecutor(2) as workers:
        list(workers.map(sector, inputs))


if __name__ == "__main__":
    download()
