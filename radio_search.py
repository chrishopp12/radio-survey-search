#!/usr/bin/env python3
"""
radio_surveys_lookup.py

Download radio image cutouts + cone-search catalog tables for a target region.

Surveys supported (first pass):
  - LoTSS DR2 (image via LoTSS cutout API; catalog via VizieR)
  - TGSS ADR1 (image via HiPS; catalog via VizieR)
  - NVSS (image via HiPS; catalog via VizieR)
  - ASKAP (implemented as RACS-mid HiPS + RACS catalog via VizieR)

Outputs per survey:
  - <target>_<survey>_image.fits
  - <target>_<survey>_catalog.csv

Notes
-----
- HiPS cutouts returned by astroquery.hips2fits are FITS and include WCS.
- LoTSS DR2 cutouts from lofar-surveys.org are FITS and include WCS.

Requirements:
  pip install astropy astroquery pandas requests
"""

from __future__ import annotations

import argparse
import json
import sys
from dataclasses import dataclass
from pathlib import Path

import pandas as pd
import numpy as np
import requests
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astroquery.hips2fits import hips2fits
from astroquery.simbad import Simbad
from astroquery.vizier import Vizier
from astropy.coordinates import Angle


# -----------------------------
# Survey configuration
# -----------------------------

@dataclass(frozen=True)
class SurveyConfig:
    key: str
    pretty_name: str
    catalog_vizier: str | None
    hips_id_or_url: str | None
    image_mode: str  # "lotss_api" or "hips"


# VizieR catalogs
LOTSS_VIZIER = "J/A+A/659/A1/catalog"
TGSS_VIZIER = "J/A+A/598/A78/table3"
NVSS_VIZIER = "VIII/65/nvss"
RACS_VIZIER = "J/other/PASA/38.58"

# HiPS identifiers / base URLs
TGSS_HIPS = "Leiden/P/TGSSADR"
NVSS_HIPS = "CDS/P/NVSS"
RACS_MID_HIPS = "https://alasky.cds.unistra.fr/CASDA/CSIRO_P_RACS_mid_I"
# NVSS_HIPS_URL = "https://casda.csiro.au/hips/NVSS/"
# RACS_MID_HIPS_URL = "https://casda.csiro.au/hips/RACSmidb_I1/"

# LoTSS cutout endpoint
LOTSS_CUTOUT_URL = "https://lofar-surveys.org/dr2-cutout.fits"

SURVEYS: dict[str, SurveyConfig] = {
    "lotss": SurveyConfig(
        key="lotss",
        pretty_name="LoTSS DR2",
        catalog_vizier=LOTSS_VIZIER,
        hips_id_or_url=None,
        image_mode="lotss_api",
    ),
    "tgss": SurveyConfig(
        key="tgss",
        pretty_name="TGSS ADR1",
        catalog_vizier=TGSS_VIZIER,
        hips_id_or_url=TGSS_HIPS,
        image_mode="hips",
    ),
    "nvss": SurveyConfig(
        key="nvss",
        pretty_name="NVSS",
        catalog_vizier=NVSS_VIZIER,
        hips_id_or_url=NVSS_HIPS,
        image_mode="hips",
    ),
    "askap": SurveyConfig(
        key="askap",
        pretty_name="ASKAP (RACS-mid)",
        catalog_vizier=RACS_VIZIER,
        hips_id_or_url=RACS_MID_HIPS,
        image_mode="hips",
    ),
}


# -----------------------------
# Utilities
# -----------------------------

def resolve_target(name: str) -> SkyCoord:
    """
    Resolve a target name to ICRS coordinates using Simbad.

    Parameters
    ----------
    name : str
        Target name resolvable by Simbad.

    Returns
    -------
    SkyCoord
        ICRS coordinate in degrees.

    Raises
    ------
    RuntimeError
        If Simbad returns no match or expected columns are missing.
    """
    sim = Simbad()

    # New Simbad fields (old "ra(d)"/"dec(d)" are deprecated)
    sim.add_votable_fields("ra", "dec")

    result = sim.query_object(name)
    if result is None or len(result) == 0:
        raise RuntimeError(f'Could not resolve name via Simbad: "{name}"')

    # Simbad column names can vary slightly across versions; be defensive.
    col_ra = next((c for c in ("ra", "RA") if c in result.colnames), None)
    col_dec = next((c for c in ("dec", "DEC") if c in result.colnames), None)

    if col_ra is None or col_dec is None:
        raise RuntimeError(
            f'Simbad result missing RA/Dec columns for "{name}". '
            f"Columns: {result.colnames}"
        )

    ra_deg = float(result[col_ra][0])
    dec_deg = float(result[col_dec][0])

    return SkyCoord(ra=ra_deg * u.deg, dec=dec_deg * u.deg, frame="icrs")

def is_fits_image_valid(hdul: fits.HDUList) -> bool:
    """
    Check whether a FITS image contains any finite pixel values.

    Parameters
    ----------
    hdul : fits.HDUList
        FITS HDU list containing image data.

    Returns
    -------
    bool
        True if at least one finite pixel exists, False otherwise.
    """
    if hdul is None or len(hdul) == 0:
        return False

    # Find the first HDU with data
    for hdu in hdul:
        data = getattr(hdu, "data", None)
        if data is None:
            continue

        data = np.asarray(data)
        if data.size == 0:
            continue

        # Valid if *any* finite pixel exists
        if np.isfinite(data).any():
            return True

    return False

def ensure_outdir(path: str | Path) -> Path:
    outdir = Path(path).expanduser().resolve()
    outdir.mkdir(parents=True, exist_ok=True)
    return outdir


def safe_stem(s: str) -> str:
    return "".join(ch if (ch.isalnum() or ch in "-_+") else "_" for ch in s).strip("_")


def save_fits(hdul: fits.HDUList, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not is_fits_image_valid(hdul):
        print(f"[WARN] FITS image appears invalid (no finite pixels): {path}")
    else:
        hdul.writeto(path, overwrite=True)


def query_vizier_cone(
    coord: SkyCoord,
    radius_arcmin: float,
    catalog: str,
    *,
    row_limit: int = -1,
) -> pd.DataFrame:
    """
    Generic VizieR cone search returning a pandas DataFrame.

    Parameters
    ----------
    coord : SkyCoord
        Center position.
    radius_arcmin : float
        Cone radius in arcmin.
    catalog : str
        VizieR catalog identifier (e.g., 'VIII/65/nvss').
    row_limit : int
        VizieR row limit (-1 for unlimited).

    Returns
    -------
    pd.DataFrame
        Empty if no results.
    """
    viz = Vizier(row_limit=row_limit)
    try:
        res = viz.query_region(coord, radius=radius_arcmin * u.arcmin, catalog=catalog)
    except Exception as e:
        print(f"[WARN] VizieR query failed for {catalog}: {e}")
        return pd.DataFrame()

    if not res:
        return pd.DataFrame()

    # Most VizieR cone searches return a single primary table.
    return res[0].to_pandas()


def fetch_lotss_cutout(
    coord: SkyCoord,
    fov_arcmin: float,
    *,
    timeout: int = 120,
) -> fits.HDUList:
    """
    Fetch a LoTSS DR2 cutout FITS via the LOFAR surveys cutout API.

    API uses:
      pos=<ra_deg>,<dec_deg>   OR pos=<name>
      size=<arcmin>

    Returns
    -------
    fits.HDUList
    """
    params = {
        "pos": f"{coord.ra.deg:.8f},{coord.dec.deg:.8f}",
        "size": f"{float(fov_arcmin):.6f}",
    }
    r = requests.get(LOTSS_CUTOUT_URL, params=params, timeout=timeout)
    r.raise_for_status()
    return fits.HDUList.fromstring(r.content)




def fetch_hips_cutout(
    coord: SkyCoord,
    fov_arcmin: float,
    hips_id_or_url: str,
    *,
    width_px: int = 1024,
    height_px: int = 1024,
) -> fits.HDUList:
    """
    Fetch a HiPS-generated FITS cutout via astroquery.hips2fits.

    Returns
    -------
    fits.HDUList
    """
    # Keep ra/dec as Angles (most compatible across astroquery versions)
    ra = coord.ra
    dec = coord.dec

    # Pass fov as an Angle/Quantity (NOT a string)
    fov = Angle(float(fov_arcmin), unit=u.arcmin)

    hdul = hips2fits.query(
        hips=hips_id_or_url,
        ra=ra,
        dec=dec,
        fov=fov,
        width=width_px,
        height=height_px,
        projection="TAN",
        format="fits",
    )
    return hdul



# -----------------------------
# Main survey runner
# -----------------------------

def run_survey(
    survey: SurveyConfig,
    coord: SkyCoord,
    fov_arcmin: float,
    outdir: Path,
    target_tag: str,
    *,
    catalog_radius_arcmin: float,
    hips_width_px: int,
    hips_height_px: int,
) -> dict:
    """
    Run one survey: image + catalog.

    Returns a small status dict for summary JSON.
    """
    status: dict[str, object] = {
        "survey": survey.key,
        "pretty_name": survey.pretty_name,
        "image_saved": False,
        "catalog_saved": False,
        "image_path": None,
        "catalog_path": None,
        "notes": [],
    }

    # --- image ---
    try:
        if survey.image_mode == "lotss_api":
            hdul = fetch_lotss_cutout(coord, fov_arcmin)
        elif survey.image_mode == "hips":
            if not survey.hips_id_or_url:
                raise RuntimeError("HiPS ID/URL not configured for this survey.")
            hdul = fetch_hips_cutout(
                coord,
                fov_arcmin,
                survey.hips_id_or_url,
                width_px=hips_width_px,
                height_px=hips_height_px,
            )
        else:
            raise RuntimeError(f"Unknown image_mode: {survey.image_mode}")

        image_path = outdir / f"{target_tag}_{survey.key}_image.fits"
        if is_fits_image_valid(hdul):
            save_fits(hdul, image_path)
            status["image_saved"] = True
            status["image_path"] = str(image_path)
            print(f"  Image:   OK -> {image_path}")
        else:
            status["image_saved"] = False
            status["image_path"] = None
            print("  Image:   BLANK (all NaN)")

    except Exception as e:
        status["notes"].append(f"image_failed: {e}")
        print(f"[WARN] {survey.pretty_name} image failed: {e}")

    # --- catalog ---
    if survey.catalog_vizier:
        try:
            df = query_vizier_cone(coord, catalog_radius_arcmin, survey.catalog_vizier)

            nrows = int(len(df))
            status["catalog_rows"] = nrows

            if nrows > 0:
                cat_path = outdir / f"{target_tag}_{survey.key}_catalog.csv"
                df.to_csv(cat_path, index=False)

                status["catalog_saved"] = True
                status["catalog_path"] = str(cat_path)

            else:
                status["catalog_saved"] = False
                status["catalog_path"] = None
                status["notes"].append("no_catalog_configured")


        except Exception as e:
            status["notes"].append(f"catalog_failed: {e}")
            print(f"[WARN] {survey.pretty_name} catalog failed: {e}")
    else:
        status["notes"].append("no_catalog_configured")

    if status["image_saved"]:
        print(f"  Image:   OK -> {status['image_path']}")
    else:
        print("  Image:   FAIL")

    if status["catalog_saved"]:
        nrows = status.get("catalog_rows", 0)
        print(f"  Catalog: OK ({nrows} sources) -> {status['catalog_path']}")
    else:
        print("  Catalog: FAIL")



    return status


def parse_args(argv: list[str]) -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Download radio survey cutouts + catalogs (LoTSS/TGSS/NVSS/ASKAP-RACS)."
    )

    tgt = p.add_mutually_exclusive_group(required=True)
    tgt.add_argument("--name", type=str, help="Target name resolvable by Simbad (e.g. 'Abell 2744').")
    tgt.add_argument("--radec", nargs=2, type=float, metavar=("RA_DEG", "DEC_DEG"),
                     help="Target coordinates in degrees (ICRS).")

    p.add_argument("--fov-arcmin", type=float, default=15.0,
                   help="Cutout field-of-view (arcmin). [default: 15]")
    p.add_argument("--outdir", type=str, default="./../radio_outputs",
                   help="Output directory. [default: ./../radio_outputs]")

    # Survey toggles
    p.add_argument("--with-lotss", action="store_true", help="Retrieve LoTSS DR2 image + catalog.")
    p.add_argument("--with-tgss", action="store_true", help="Retrieve TGSS ADR1 image + catalog.")
    p.add_argument("--with-nvss", action="store_true", help="Retrieve NVSS image + catalog.")
    p.add_argument("--with-askap", action="store_true", help="Retrieve ASKAP (RACS-mid) image + catalog.")

    # HiPS rendering controls (keep simple; still useful)
    p.add_argument("--hips-width", type=int, default=1024, help="HiPS cutout width in pixels. [default: 1024]")
    p.add_argument("--hips-height", type=int, default=1024, help="HiPS cutout height in pixels. [default: 1024]")

    # Catalog cone radius: default to half the FoV (simple first pass)
    p.add_argument("--catalog-radius-arcmin", type=float, default=None,
                   help="Cone search radius for catalogs (arcmin). Default: fov/2")

    return p.parse_args(argv)


def main(argv: list[str]) -> int:
    args = parse_args(argv)

    # Default behavior:
    # If no --with-* flags are given, retrieve LoTSS + TGSS.
    any_selected = any([args.with_lotss, args.with_tgss, args.with_nvss, args.with_askap])
    if not any_selected:
        args.with_lotss = True
        args.with_tgss = True

    outdir = ensure_outdir(args.outdir)

    if args.name:
        coord = resolve_target(args.name)
        target_tag = safe_stem(args.name)
    else:
        ra, dec = args.radec
        coord = SkyCoord(ra=ra * u.deg, dec=dec * u.deg, frame="icrs")
        target_tag = safe_stem(f"RA{ra:.5f}_DEC{dec:.5f}")

    fov_arcmin = float(args.fov_arcmin)
    catalog_radius_arcmin = float(args.catalog_radius_arcmin) if args.catalog_radius_arcmin else (fov_arcmin / 2.0)

    selected_keys: list[str] = []
    if args.with_lotss:
        selected_keys.append("lotss")
    if args.with_tgss:
        selected_keys.append("tgss")
    if args.with_nvss:
        selected_keys.append("nvss")
    if args.with_askap:
        selected_keys.append("askap")

    summary: dict[str, object] = {
        "target": args.name if args.name else None,
        "ra_deg": float(coord.ra.deg),
        "dec_deg": float(coord.dec.deg),
        "fov_arcmin": fov_arcmin,
        "catalog_radius_arcmin": catalog_radius_arcmin,
        "outdir": str(outdir),
        "surveys_requested": selected_keys,
        "results": [],
    }

    print("\n==============================")
    print(" Radio survey lookup")
    print("==============================")
    print(f" Target: {args.name if args.name else target_tag}")
    print(f" RA, Dec: {coord.ra.deg:.6f}, {coord.dec.deg:.6f}")
    print(f" FoV: {fov_arcmin:.1f} arcmin")
    print(f" Output: {outdir}")
    print("------------------------------")


    for key in selected_keys:
        survey = SURVEYS[key]
        print(f"\n=== {survey.pretty_name} ({survey.key}) ===")
        result = run_survey(
            survey=survey,
            coord=coord,
            fov_arcmin=fov_arcmin,
            outdir=outdir,
            target_tag=target_tag,
            catalog_radius_arcmin=catalog_radius_arcmin,
            hips_width_px=int(args.hips_width),
            hips_height_px=int(args.hips_height),
        )
        summary["results"].append(result)

    summary_path = outdir / f"{target_tag}_radio_summary.json"
    print("\n==============================")
    print(" Summary")
    print("==============================")

    for res in summary["results"]:
        survey_name = res["pretty_name"]
        img = "YES" if res["image_saved"] else "NO"
        cat = "YES" if res["catalog_saved"] else "NO"
        ncat = res.get("catalog_rows", 0)

        print(f" {survey_name:18s} | Image: {img:3s} | Catalog: {cat:3s} ({ncat:4d})")


    summary_path.write_text(json.dumps(summary, indent=2))
    print(f"\nWrote summary: {summary_path}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
