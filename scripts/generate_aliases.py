#!/usr/bin/env python3
"""
Generate incremental cross-catalog aliases sidecar (`findings/_aliases.json`).

For stationary Skydex findings with sky coordinates (`coords.ra_deg`, `coords.dec_deg`),
queries public astronomy archives (ESA Gaia DR4 TAP, CDS SIMBAD TAP, and NED) to
collect canonical cross-identifications (Gaia DR4, SIMBAD, TIC, UCAC4, 2MASS,
AllWISE/WISEA, TYC, HD, HIP, NGC/IC, SDSS, DESI, NED, etc.).

Existing entries in `findings/_aliases.json` are reused whenever a finding's
coordinates are unchanged, so incremental runs on new PRs complete in seconds.
"""
from __future__ import annotations

import argparse
import concurrent.futures
import json
import math
import pathlib
import re
import ssl
import sys
import urllib.parse
import urllib.request
from typing import Any

try:
    import yaml
except ImportError:
    print("ERROR: PyYAML is required (`pip install pyyaml`).", file=sys.stderr)
    sys.exit(2)

try:
    import certifi
    SSL_CTX = ssl.create_default_context(cafile=certifi.where())
except ImportError:
    SSL_CTX = ssl.create_default_context()

REPO_ROOT = pathlib.Path(__file__).resolve().parent.parent
FINDINGS_DIR = REPO_ROOT / "findings"
OUT_PATH = FINDINGS_DIR / "_aliases.json"

KEEP_SIMBAD_PREFIXES = (
    "Gaia DR4 ",
    "Gaia DR3 ",
    "TIC ",
    "UCAC4 ",
    "2MASS ",
    "WISEA ",
    "AllWISE ",
    "TYC ",
    "HD ",
    "HIP ",
    "HR ",
    "BD",
    "CD",
    "CPD",
    "BPS ",
    "NGC ",
    "IC ",
    "PGC ",
    "LEDA ",
    "SDSS ",
    "DESI ",
    "PSR ",
    "WD ",
    "WDJ",
    "ZTF",
    "SN ",
    "AT ",
    "GRB ",
    "V* ",
    "NAME ",
)


def http_get_json(url: str, timeout: float = 12.0) -> Any:
    req = urllib.request.Request(
        url,
        headers={"User-Agent": "skydex-aliases/1.0 (+https://skydex.org)"},
    )
    with urllib.request.urlopen(req, timeout=timeout, context=SSL_CTX) as resp:
        result = json.loads(resp.read().decode("utf-8", errors="replace"))
    if not isinstance(result, dict) or not isinstance(result.get("data"), list):
        raise ValueError("missing TAP result table")
    return result


def parse_frontmatter(path: pathlib.Path) -> dict[str, Any] | None:
    try:
        text = path.read_text(encoding="utf-8")
    except OSError:
        return None
    if not text.startswith("---"):
        return None
    parts = text.split("---", 2)
    if len(parts) < 3:
        return None
    try:
        meta = yaml.safe_load(parts[1])
    except Exception:
        return None
    return meta if isinstance(meta, dict) else None


def extract_coords(meta: dict[str, Any]) -> tuple[float | None, float | None]:
    coords = meta.get("coords")
    if isinstance(coords, dict):
        ra = coords.get("ra_deg")
        dec = coords.get("dec_deg")
    else:
        ra = meta.get("ra_deg")
        dec = meta.get("dec_deg")
    try:
        ra_f = float(ra)
        dec_f = float(dec)
        if math.isfinite(ra_f) and math.isfinite(dec_f) and 0.0 <= ra_f <= 360.0 and -90.0 <= dec_f <= 90.0:
            return ra_f, dec_f
    except (TypeError, ValueError):
        pass
    return None, None


def query_gaia_dr4(ra: float, dec: float, radius_arcsec: float = 2.5) -> str | None:
    rad_deg = radius_arcsec / 3600.0
    adql = (
        "SELECT TOP 1 source_id, "
        f"DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {ra:.6f}, {dec:.6f})) AS dist "
        "FROM gaiadr4.gaia_source "
        f"WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, {rad_deg:.6f})) "
        "ORDER BY dist ASC"
    )
    url = (
        "https://gea.esac.esa.int/tap-server/tap/sync"
        f"?REQUEST=doQuery&LANG=ADQL&FORMAT=json&QUERY={urllib.parse.quote(adql)}"
    )
    rows = http_get_json(url, timeout=12.0)["data"]
    return f"Gaia DR4 {int(rows[0][0])}" if rows else None


def query_simbad_aliases(ra: float, dec: float, radius_arcsec: float = 3.0) -> list[str]:
    rad_deg = radius_arcsec / 3600.0
    adql = (
        "SELECT TOP 1 oid, main_id, "
        f"DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {ra:.6f}, {dec:.6f})) AS dist "
        "FROM basic "
        f"WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, {rad_deg:.6f})) = 1 "
        "ORDER BY dist ASC"
    )
    for base in (
        "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync",
        "https://simbad.cds.unistra.fr/simbad/sim-tap/sync",
    ):
        out: list[str] = []
        url = f"{base}?request=doQuery&lang=adql&format=json&query={urllib.parse.quote(adql)}"
        try:
            data = http_get_json(url, timeout=12.0)
            rows = data.get("data") or []
            if not rows:
                return out
            oid, main_id = rows[0][0], rows[0][1]
            if main_id:
                out.append(re.sub(r"\s+", " ", str(main_id)).strip())
            id_adql = f"SELECT id FROM ident WHERE oidref = {int(oid)}"
            id_url = f"{base}?request=doQuery&lang=adql&format=json&query={urllib.parse.quote(id_adql)}"
            id_data = http_get_json(id_url, timeout=12.0)
            for r in (id_data.get("data") or []):
                if not r or not r[0]:
                    continue
                cleaned = re.sub(r"\s+", " ", str(r[0])).strip()
                if any(cleaned.startswith(pref) for pref in KEEP_SIMBAD_PREFIXES):
                    out.append(cleaned)
            return out
        except Exception:
            continue
    raise RuntimeError("Both SIMBAD mirrors failed")


def query_ned_name(ra: float, dec: float, radius_arcsec: float = 3.0) -> str | None:
    rad_deg = radius_arcsec / 3600.0
    adql = (
        "SELECT TOP 1 prefname, "
        f"DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {ra:.6f}, {dec:.6f})) AS dist "
        "FROM objdir "
        f"WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, {rad_deg:.6f})) = 1 "
        "ORDER BY dist ASC"
    )
    url = (
        "https://ned.ipac.caltech.edu/tap/sync"
        f"?REQUEST=doQuery&LANG=ADQL&FORMAT=json&QUERY={urllib.parse.quote(adql)}"
    )
    rows = http_get_json(url, timeout=10.0)["data"]
    if rows and rows[0][0]:
        return re.sub(r"\s+", " ", str(rows[0][0])).strip()
    return None


def resolve_for_finding(slug: str, ra: float, dec: float) -> tuple[list[str], bool]:
    aliases: list[str] = []
    seen: set[str] = set()

    def add(val: str | None) -> None:
        if not val:
            return
        clean = re.sub(r"\s+", " ", val).strip()
        if not clean:
            return
        key = clean.lower()
        if key not in seen:
            seen.add(key)
            aliases.append(clean)

    complete = True
    for query in (query_gaia_dr4, query_simbad_aliases, query_ned_name):
        try:
            result = query(ra, dec)
        except Exception as exc:
            print(f"{slug}: {query.__name__} failed ({type(exc).__name__}), will retry", file=sys.stderr)
            complete = False
            continue
        if isinstance(result, list):
            for sid in result:
                add(sid)
            if result:
                break  # NED is a fallback for missing SIMBAD IDs.
        else:
            add(result)
    return aliases[:16], complete


def main() -> int:
    ap = argparse.ArgumentParser(description="Generate findings/_aliases.json cross-ID sidecar")
    ap.add_argument("--slug", action="append", help="Resolve only specific finding slug(s)")
    ap.add_argument("--limit", type=int, default=0, help="Max uncached findings to resolve in this run (0 = all)")
    ap.add_argument("--workers", type=int, default=4, help="Concurrent TAP worker threads")
    ap.add_argument("--force", action="store_true", help="Re-query even if already cached")
    args = ap.parse_args()

    prev_aliases: dict[str, list[str]] = {}
    prev_coords: dict[str, str] = {}
    if OUT_PATH.is_file():
        try:
            loaded = json.loads(OUT_PATH.read_text(encoding="utf-8"))
            if isinstance(loaded.get("aliases"), dict):
                prev_aliases = loaded["aliases"]
            if isinstance(loaded.get("coordKeys"), dict):
                prev_coords = loaded["coordKeys"]
        except Exception:
            pass

    target_slugs = set(args.slug) if args.slug else None
    todo: list[tuple[str, float, float, str]] = []
    active_slugs: set[str] = set()

    for md in sorted(FINDINGS_DIR.glob("*.md")):
        if md.name.startswith("_"):
            continue
        slug = md.stem
        active_slugs.add(slug)
        if target_slugs is not None and slug not in target_slugs:
            continue
        meta = parse_frontmatter(md)
        if not meta:
            continue
        if meta.get("moving") is True or str(meta.get("moving") or "").lower() == "true":
            continue
        ra, dec = extract_coords(meta)
        if ra is None or dec is None:
            continue
        ckey = f"{ra:.4f},{dec:.4f}"
        if not args.force and slug in prev_coords and prev_coords[slug] == ckey:
            continue
        todo.append((slug, ra, dec, ckey))

    if args.limit and args.limit > 0:
        todo = todo[: args.limit]

    # Prune deleted slugs
    aliases_out: dict[str, list[str]] = {
        k: v for k, v in prev_aliases.items() if k in active_slugs and isinstance(v, list) and v
    }
    coords_out: dict[str, str] = {k: v for k, v in prev_coords.items() if k in active_slugs}

    def save_checkpoint() -> None:
        payload = {
            "aliases": dict(sorted(aliases_out.items())),
            "coordKeys": dict(sorted(coords_out.items())),
        }
        OUT_PATH.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    if todo:
        print(f"Resolving cross-IDs for {len(todo)} finding(s) with {args.workers} workers...", flush=True)
        done_count = 0
        with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, args.workers)) as pool:
            futs = {
                pool.submit(resolve_for_finding, slug, ra, dec): (slug, ckey)
                for slug, ra, dec, ckey in todo
            }
            for fut in concurrent.futures.as_completed(futs):
                slug, ckey = futs[fut]
                try:
                    found_aliases, complete = fut.result()
                except Exception:
                    found_aliases, complete = [], False
                if complete:
                    coords_out[slug] = ckey
                else:
                    # Only completed lookups (including true zero matches) are cache hits.
                    coords_out.pop(slug, None)
                    if prev_coords.get(slug) == ckey and slug in prev_aliases:
                        found_aliases = prev_aliases[slug]
                if found_aliases:
                    aliases_out[slug] = found_aliases
                else:
                    aliases_out.pop(slug, None)
                done_count += 1
                if done_count % 50 == 0 or done_count == len(todo):
                    save_checkpoint()
                    print(
                        f"  [{done_count}/{len(todo)}] cached ({len(aliases_out)} with aliases)",
                        flush=True,
                    )

    save_checkpoint()
    print(f"Wrote {OUT_PATH} ({len(aliases_out)} findings with aliases, {len(coords_out)} indexed).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
