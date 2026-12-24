# MHW Duration-Class Phytoplankton Phenology — North Pacific (2003–2024)

Analysis code associated with a manuscript submitted to *Environmental Research Letters*.

---

## Overview

This repository contains the core MATLAB scripts used to investigate how marine heatwave (MHW) duration modulates phytoplankton bloom phenology across the North Pacific. MHW events are classified into four duration classes (D1–D4), regional hotspot boxes are identified per class, and bloom initiation, peak, and termination are extracted from harmonic-fitted Chl-a seasonal cycles.

| Class | Duration | Label |
|-------|----------|-------|
| D4 | ≥ 400 d | Extreme / Multi-annual |
| D3 | 200–400 d | High / Annual |
| D2 | 100–200 d | Moderate / Sub-annual |
| D1 | < 100 d | Low / Episodic |

---

## Repository Contents

| File | Description |
|------|-------------|
| `phenology_analysis_core.m` | Main analysis script — duration classification, hotspot box selection, harmonic fitting, bloom phenology extraction |
| `block_avg.m` | 2D/3D spatial block-average helper (Racault 2012 style, 2×2 → ~0.5° grid) |
| `fith_peak.m` | Bloom detector — returns initiation, peak, and termination days from a fitted annual cycle above a threshold |

> **Note:** Input data files are not included due to size constraints. See the *Data* section below.

---

## Data

The analysis uses the following publicly available datasets:

| Dataset | Variable | Source |
|---------|----------|--------|
| OISST v2.1 | Daily SST | [NOAA NCEI](https://www.ncei.noaa.gov/products/optimum-interpolation-sst) |
| MODIS-Aqua | Daily Chl-a (Level-3) | [NASA Ocean Color](https://oceancolor.gsfc.nasa.gov) |
| HYCOM GFS 3.1 | Monthly MLD (0.03 kg m⁻³ criterion) | [Oregon State University](https://orca.science.oregonstate.edu/1080.by.2160.monthly.hdf.mld030.hycom.php) |
| Bio-Argo | Synthetic / bio-profile index | [Ifremer / Argo](https://data-argo.ifremer.fr) |

Pre-processed intermediate arrays (chl-a / SST masked by MHW event windows, harmonic shape outputs) are available from the corresponding author upon reasonable request.

---

## Requirements

- MATLAB R2016b or later
- Statistics and Machine Learning Toolbox (`prctile`, `year`, `datetime`)
- [m_map toolbox](https://www.eoas.ubc.ca/rich/map.html) (required only for figure scripts, not for the core analysis)

---

## Usage

```matlab
% 1. Set the path to your input data
data_dir = '/path/to/your/data';

% 2. Load input variables (see Load section in script for variable list)
%    — data available from the corresponding author upon request

% 3. Run the analysis
run('phenology_analysis_core.m')

% Output: mhw_class_phenology_r105.mat
```

---

## Methods Summary

MHW events are detected following [Hobday et al. (2016)](https://doi.org/10.1016/j.pocean.2011.12.012) using the 90th-percentile SST threshold over a 1982–2011 climatological baseline. Events are classified by duration into D1–D4 classes. For each class, the regional hotspot box is identified by binning event centroids into 10° × 5° cells and selecting the maximum-count cell. A representative year is selected per class as the first candidate year with >30 valid (cloud-free) Chl-a days at the box. Bloom phenology is extracted from single- or double-harmonic fits (10% RMSE improvement criterion; [Racault et al. 2012](https://doi.org/10.1016/j.rse.2014.08.003)) using a 1.05 × median threshold.

---

## License

MIT License. See `LICENSE` for details.
