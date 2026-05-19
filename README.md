# Keck LRIS Reduction Workflow

This repository contains scripts, notebooks, and reusable helper functions for
working with Keck/LRIS spectra.  The workflow was developed for downloading KOA
data, reducing LRIS blue/red spectra with PypeIt, building and matching
standard-star sensitivity functions, flux calibrating, telluric fitting,
coadding, connecting blue/red arms, and checking targets against Gaia
white-dwarf catalogs.

The code is written for an interactive research workflow.  Many paths and query
values are intentionally local and should be edited before running on a new
machine.

## Repository Structure

```text
code/
  lris_reduction_init.py      # Notebook startup/import helper
  lris_reduction_tools.py     # Reusable LRIS/PypeIt helper classes

jupyter_notebook/
  Download_WD_From_KOA.ipynb
  Keck_Gaia_Crossmatch.ipynb
  flux_calib.ipynb
  standard_spectra_quality_selection.ipynb

script/
  koa_reducing_v5.sh
  koa_reducing_r_v5.sh
  coadd.py
  LRIS_br_connect_v1.py
  match_flux_calib_tellfit.py
  senstivity_tellfit_production.py
```

## Main Workflows

1. **Download KOA targets**

   `jupyter_notebook/Download_WD_From_KOA.ipynb` queries KOA for LRIS targets,
   identifies likely white-dwarf or compact-binary sources with SIMBAD, groups
   candidates by date, and downloads selected science files with `pykoa`.

2. **Run LRIS PypeIt reductions**

   `script/koa_reducing_v5.sh` and `script/koa_reducing_r_v5.sh` are batch
   helpers for LRIS blue and red reductions.  They run `pypeit_setup`, edit the
   generated `.pypeit` files, and call `run_pypeit`.

3. **Build and inspect standard-star products**

   `jupyter_notebook/standard_spectra_quality_selection.ipynb` and helper code
   in `code/lris_reduction_tools.py` are used to inspect `sensfunc.fits` quality
   and organize standard-star products by setup.

4. **Flux calibrate and telluric fit science spectra**

   `jupyter_notebook/flux_calib.ipynb` and the `PypeItWorkflow` class write
   flux-calibration files, run `pypeit_flux_calib`, and run `pypeit_tellfit`.

5. **Coadd spectra**

   `PypeItWorkflow.write_coadd1d()` builds PypeIt coadd configuration files.
   It first checks the best-S/N object in each `spec1d*.txt` file and uses the
   most frequent best object id as the coadd target, which helps avoid mixing
   different extracted objects in crowded or binary systems.

6. **Connect LRIS blue/red arms**

   `LRISConnector` reads blue and red spectra, removes strong outliers, scales
   the red arm to the blue arm in the overlap region, and merges the two arms.

7. **Cross-match with Gaia white-dwarf catalogs**

   `jupyter_notebook/Keck_Gaia_Crossmatch.ipynb` cross-matches target positions
   against a Gaia-based white-dwarf catalog and plots a Gaia HR diagram.

## Reusable Python Helpers

The main reusable module is:

```python
from lris_reduction_tools import Spec1DTools, PypeItWorkflow, LRISConnector
```

Example notebook setup:

```python
import sys
from pathlib import Path

PROJECT_ROOT = Path.cwd().resolve()
if PROJECT_ROOT.name == "jupyter_notebook":
    PROJECT_ROOT = PROJECT_ROOT.parent

CODE_DIR = PROJECT_ROOT / "code"
if str(CODE_DIR) not in sys.path:
    sys.path.insert(0, str(CODE_DIR))

from lris_reduction_tools import Spec1DTools, PypeItWorkflow, LRISConnector
```

Example calls:

```python
cfg = PypeItWorkflow.write_coadd1d("/path/to/keck_lris_blue_A")
best_spec, best_obj, best_snr = Spec1DTools.select_best_exposure(spec_files)
wave, flux = LRISConnector.connect(blue_file, red_file)
```

## Installation

Create or activate a Python environment compatible with PypeIt, then install the
Python dependencies:

```bash
pip install -r requirements.txt
```

PypeIt command-line tools must also be available on your `PATH`, including:

```text
pypeit_setup
run_pypeit
pypeit_sensfunc
pypeit_flux_calib
pypeit_coadd_1dspec
pypeit_tellfit
```

## Important Notes

- Edit all local paths before running scripts or notebooks.
- KOA query keywords such as `progid`, `progtitl` / `programtitl`, PI name,
  semester, target name, and observing dates should be checked on the KOA
  website before running archive queries.
- Automated KOA calibration downloads with `pykoa` may be incomplete for
  multi-target nights.  In particular, a loop that only enables `calibfile=1`
  for the first target will only download calibrations associated with that
  first target.  For complete calibration files, verify and download them from
  the KOA website or run carefully checked per-target downloads.
- The shell scripts were developed for specific local directory layouts and LRIS
  setups.  Treat them as workflow templates and check generated `.pypeit` files
  before large batch reductions.
- Some notebooks query remote astronomy services such as KOA, Gaia, Vizier, and
  SIMBAD, so network access is required.

## Development Status

This is a research reduction workflow rather than a packaged library.  The
`code/` module is intended to reduce repeated helper code across notebooks and
scripts, while the original scripts are kept as runnable references for the
workflow history.
