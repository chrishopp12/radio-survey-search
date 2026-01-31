# Radio Survey Lookup

A lightweight Python tool to retrieve **radio image cutouts** and **source catalogs** for galaxy clusters (or arbitrary sky positions) from major public radio surveys.

This repository is intentionally **standalone** and **minimal**. It is designed as a first building block toward a broader, modular “cluster information lookup” suite (optical, photometry, redshifts, radio, etc.), without prematurely locking into a larger codebase or framework.

---

## Supported Radio Surveys

Current first-pass support includes:

| Survey | Image Retrieval | Catalog Retrieval | Notes |
|------|-----------------|------------------|------|
| LoTSS DR2 | LoFAR cutout API | VizieR | Primary low-frequency survey |
| TGSS ADR1 | HiPS (CDS) | VizieR | Legacy low-frequency survey |
| NVSS | HiPS (CDS) | VizieR | All-sky reference survey |
| ASKAP (RACS-mid) | HiPS (CDS mirror) | VizieR | Coverage-dependent (may return blank images) |

The script automatically detects and discards **blank (all-NaN) image cutouts** and **empty catalogs**, avoiding unnecessary filesystem clutter.

---

## Features

- Resolve targets by **name** (via SIMBAD) or by **RA/Dec**
- Retrieve:
  - WCS-enabled FITS **image cutouts**
  - Corresponding **source catalogs** (when available)
- Sensible defaults:
  - If no surveys are specified, retrieves **LoTSS + TGSS**
- Clean console summaries:
  - Which surveys succeeded
  - Whether images and/or catalogs were found
  - Number of catalog sources
- Machine-readable **JSON summary** per target
- No dependency on any larger pipeline or project structure

---

## Installation

Create and activate a Python environment (recommended):

conda create -n radio_lookup python=3.11  
conda activate radio_lookup  

Install required packages:

pip install numpy pandas astropy astroquery requests  

---

## Usage

Resolve by target name (default: LoTSS + TGSS):

python radio_search.py --name "Abell 1925" --fov-arcmin 30 --outdir ./radio_output

Specify surveys explicitly:

python radio_search.py --name "Abell 1925" --fov-arcmin 30 --with-lotss --with-tgss --with-nvss --with-askap

Use explicit coordinates:

python radio_search.py --radec 217.1961 33.5039 --fov-arcmin 20 --with-nvss

---

## Output Structure

For a target named Abell_1925, the output directory may contain:

radio_output/  
├── Abell_1925_lotss_image.fits  
├── Abell_1925_lotss_catalog.csv  
├── Abell_1925_nvss_image.fits  
├── Abell_1925_nvss_catalog.csv  
└── Abell_1925_radio_summary.json  

Files are only written if they contain **real data**:
- Blank HiPS images are not saved
- Empty catalogs are not written

---

## Summary JSON

Each run produces a JSON summary describing:
- Target coordinates
- Surveys requested
- Which images and catalogs were successfully retrieved
- Catalog source counts
- File paths

This is intended for **downstream automation** or integration into larger workflows.

---

## Known Limitations

- ASKAP/RACS coverage is **not uniform**; blank images are expected outside survey footprint.
- No pre-check against HiPS MOCs (coverage maps) yet.
- Catalog schemas are survey-native (not homogenized).
- Designed for inspection and triage, not high-throughput bulk querying (yet).

---

## Roadmap (Planned, Not Implemented)

- Unified survey selection via --surveys lotss tgss nvss askap
- Optional coverage pre-checks using HiPS MOCs
- Standardized catalog columns (RA, Dec, flux)
- Expansion to additional radio surveys (e.g., MeerKAT, GMRT)
- Integration into a broader multi-wavelength cluster lookup suite

---

## License

MIT License (or replace with your preferred license).
