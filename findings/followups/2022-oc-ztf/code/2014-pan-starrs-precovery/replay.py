"""Download fingerprinted MAST cutouts and replay the static-sky subtraction."""
import argparse
import csv
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from urllib.request import urlopen

HERE = Path(__file__).resolve().parent
p = argparse.ArgumentParser(description=__doc__)
p.add_argument("--output", type=Path, default=Path("pan-starrs-replay"))
a = p.parse_args()
a.output.mkdir(exist_ok=True, parents=True)
rows = list(csv.DictReader((HERE / "image-inputs.csv").open(newline="")))

def fetch(row):
    out = a.output / row["relative_path"]
    out.parent.mkdir(exist_ok=True, parents=True)
    def digest(data):
        return hashlib.sha256(data).hexdigest()
    if out.exists() and digest(out.read_bytes()) == row["sha256"]:
        return
    with urlopen(row["public_url"], timeout=60) as stream:
        data = stream.read(2_000_001)
    if not data.startswith(b"SIMPLE") or digest(data) != row["sha256"]:
        raise ValueError(f"Unexpected FITS bytes for {out.name}")
    out.write_bytes(data)

with ThreadPoolExecutor(4) as pool:
    list(pool.map(fetch, rows))
shutil.copyfile(HERE / "forced.csv", a.output / "forced.csv")
subprocess.run([sys.executable, str(HERE / "difference.py")], cwd=a.output,
               check=True, env={**os.environ, "OPENBLAS_NUM_THREADS": "1"})
