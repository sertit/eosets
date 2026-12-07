# EOSets Technical Guide

This file is the technical reference for the **EOSets** codebase:
architecture, module layout, build & test setup, code style, CI/CD, and common pitfalls.
It is the "read this" target for the task-based navigation in [AGENTS.md](https://github.com/sertit/eosets/blob/main/AGENTS.md).

Human contribution guidelines live in [CONTRIBUTING.md](https://github.com/sertit/eosets/blob/main/CONTRIBUTING.md).
The project's AI-assisted contribution policy lives in [AI_POLICY.md](https://github.com/sertit/eosets/blob/main/AI_POLICY.md).

For product-level details (band abstraction, product hierarchy, reader factory, SNAP, orthorectification, STAC), see the [EOReader technical guide](https://github.com/sertit/eoreader/blob/main/ARCHITECTURE.md).

---

## Project Overview

**EOSets** is a remote-sensing open-source Python library that composes [EOReader](https://github.com/sertit/eoreader) products into sets of products.
It adds set-level logic (merging, differencing, time-series alignment) on top of EOReader's product-level features.

- **Language**: Python 3.11–3.14
- **Package name**: `eosets`
- **License**: Apache 2.0
- **Repository**: https://github.com/sertit/eosets
- **Default branch**: `main`
- **Author**: ICube-SERTIT (https://sertit.unistra.fr/)

> [!IMPORTANT]
> EOSets is a **thin wrapper** around EOReader. It does not read satellite data itself.
> It composes EOReader `Product` objects into `Mosaic`, `Pair`, and `Series` objects, and propagates product-level features (bands, indices, cleaning, DEM, windows) to the set level.

---

## Key Files to Read First (by task)

| Task                               | Read Order                                                                                      |
|------------------------------------|-------------------------------------------------------------------------------------------------|
| Understanding the set abstraction  | `eosets/set.py` → `eosets/mosaic.py` → `eosets/pair.py` → `eosets/series.py`                     |
| Adding a new set type              | `eosets/set.py` → `eosets/mosaic.py` (as a template) → `eosets/__init__.py`                      |
| Modifying set behavior             | `eosets/set.py` → the relevant set module (`mosaic.py`, `pair.py`, `series.py`)                  |
| Understanding `load()`/`stack()`   | `eosets/set.py` (`load`, `stack`, `_write_stack`) → `eosets/mosaic.py` (`load`, `stack`)         |
| Geometry checks                    | `eosets/set.py` (`GeometryCheck`, `_compute_geom`) → `eosets/mosaic.py` (`check_contiguity`)     |
| Testing                            | `ci/conftest.py` → `ci/scripts_utils.py` → `ci/test_mosaic.py`                                  |
| CI/CD                              | `.gitlab-ci.yml` → `.github/workflows/`                                                         |
| Configuration                      | `eosets/env_vars.py` → `eoreader/env_vars.py`                                                   |

---

## Architecture

### Core Concepts

1. **Composition over product reading**: EOSets does not open satellite files. It uses EOReader's `Reader` to open products, then composes them into sets. All product-level logic (band loading, orthorectification, metadata parsing, SNAP) lives in EOReader.
2. **Set class hierarchy**:
   - `Set` (base class, `eosets/set.py`): output management, temporary files, condensed name, default pixel size, `load()`/`stack()` interface, geometry computation.
   - `Mosaic(Set)` (`eosets/mosaic.py`): contiguous products acquired the same day. Merges bands with VRT or GeoTIFF.
   - `Pair(Set)` (`eosets/pair.py`): a reference mosaic and a secondary mosaic that overlap. Computes difference bands.
   - `Series(Set)` (`eosets/series.py`): a list of mosaics with different datetimes that overlap. Aligns mosaics on a reference and adds a `time` dimension.
3. **Geometry checks**: `GeometryCheck` enum (`FOOTPRINT`, `EXTENT`, `NONE`) controls contiguity (Mosaic) and overlap (Pair, Series) verification.
4. **Default pixel size**: `DefaultPixelSize` enum (`COARSEST`, `MOST_RES`) controls the default resolution of heterogeneous sets.
5. **Georeferenced lazy I/O**: bands are returned as `xarray.DataArray`/`xr.Dataset` (crs/transform from the product metadata, via `rioxarray`/`rasterio`). Vectors (footprint, extent) are `geopandas.GeoDataFrame`s. Stacks can be written to disk.
6. **Optional Dask**: if `EOREADER_USE_DASK=1` and `dask` is installed, products are read as dask-backed arrays. EOSets propagates this laziness.
7. **Cloud storage**: products can live on S3. All path handling goes through `sertit.AnyPath`. Never use raw `os.path` on product paths.

### Key Modules

| Module                   | Purpose                                                                                                                            |
|--------------------------|------------------------------------------------------------------------------------------------------------------------------------|
| `eosets/set.py`          | `Set` base class, `GeometryCheck`, `DefaultPixelSize`                                                                               |
| `eosets/mosaic.py`       | `Mosaic`, `MosaicMethod` (`GTIFF`, `VRT`)                                                                                           |
| `eosets/pair.py`         | `Pair`, `DiffMethod` (`REFERENCE_SECONDARY`, `SECONDARY_REFERENCE`)                                                                 |
| `eosets/series.py`       | `Series`, `Alignment` (`FIRST`, `LAST`, `MEAN`, `CUSTOM`, `EXTERNAL`)                                                               |
| `eosets/env_vars.py`     | Environment variables (`CI_EOSETS_BAND_FOLDER`)                                                                                     |
| `eosets/exceptions.py`   | `EOSetsError`, `IncompatibleProducts`                                                                                               |
| `eosets/utils.py`        | Path helpers, `look_for_prod_band_file`, re-exports from `eoreader.utils`                                                           |
| `eosets/__init__.py`     | `EOSETS_NAME`, `__version__`, public exports (`Mosaic`, `Pair`, `Series`)                                                           |

### Key Enums

| Enum                | Module          | Values                                                        | Purpose                                      |
|---------------------|-----------------|---------------------------------------------------------------|----------------------------------------------|
| `GeometryCheck`     | `set.py`        | `FOOTPRINT`, `EXTENT`, `NONE`                                 | Geometry check method                        |
| `DefaultPixelSize`  | `set.py`        | `COARSEST`, `MOST_RES`                                        | Default pixel size for heterogeneous sets    |
| `MosaicMethod`      | `mosaic.py`     | `GTIFF`, `VRT`                                                | Mosaicing method                             |
| `DiffMethod`        | `pair.py`       | `REFERENCE_SECONDARY`, `SECONDARY_REFERENCE`                  | Difference computation direction             |
| `Alignment`         | `series.py`     | `FIRST`, `LAST`, `MEAN`, `CUSTOM`, `EXTERNAL`                 | Series alignment reference                   |

---

## Configuration

EOSets has no config file. Behaviour is driven by **environment variables**.
EOSets-specific variables are declared in `eosets/env_vars.py`.
Most behaviour is controlled by EOReader's environment variables (declared in `eoreader/env_vars.py`), which EOSets propagates.

Set them at runtime:

```python
import os

os.environ["EOREADER_USE_DASK"] = "1"
os.environ["EOREADER_DEM_PATH"] = "/path/to/dem.tif"
```

> [!NOTE]
> These variables are read at import/call time where relevant. Do not hardcode machine-specific paths. Always read from the environment.

---

## Build & Test Setup

### Dev Environment

The project uses conda (conda-forge) or plain pip:

```bash
# Conda
conda env create -f environment.yml
conda activate eosets
pip install -e .

# or Pip
pip install -r requirements.txt
pip install -e .
```

Additional extras:

```bash
pip install -r requirements-doc.txt   # documentation build
```

### Linting

We use `pre-commit` with `ruff` (check + format) plus JSON/YAML/XML and large-file checks.
It's important to install it, since we run the exact same hooks in CI:

```bash
pre-commit install
pre-commit run --all-files
```

The ruff ruleset (`select`, `ignore`, `keep-runtime-typing`) is declared in `pyproject.toml` (`[tool.ruff.lint]`). That file is the source of truth.

### Running the Tests

Tests live in `ci/` (NOT in `eosets/tests/`):

```bash
# Everything that runs on every push (requires CI data, see below)
python -m pytest ci

# A single file / test
python -m pytest ci/test_mosaic.py
python -m pytest ci/test_pair.py::test_pair_non_ortho_with_window
```

> [!IMPORTANT]
> The test suite is **not self-contained**: it reads real satellite products from SERTIT infrastructure
> (S3 bucket `s3://sertit-ci/eosets` or the local DB3 database).
> Some products are licensed and cannot be redistributed, so most contributors cannot run the full suite locally.
> Use `--ci_db_dir <path>` to point pytest at a local directory containing the CI database layout.

Relevant pytest options (`ci/conftest.py`):
- `--ci_db_dir`: override the CI database directory
- `--tmp_directory`: where temporary outputs are written

Relevant environment variables in tests:
- `CI_EOSETS_USE_S3=0|1`: read CI data from S3 or from disk
- `EOREADER_USE_DASK=0|1`: exercise the dask code path
- `EOREADER_DEM_PATH`: path to a DEM (e.g. COPDEM) for DEM-related tests
- `CI_EOSETS_BAND_FOLDER`: bypass band recomputation in tests

---

## Testing Patterns

### Test File Organization

- `ci/test_mosaic.py`: Mosaic tests (S2 mosaic, custom product, geometry checks)
- `ci/test_pair.py`: Pair tests (non-ortho, window, diff bands)
- `ci/test_series.py`: Series tests (S2 series, alignment, default pixel size)
- `ci/scripts_utils.py`: shared helpers: `get_ci_data_dir()`, `data_folder()`, `mosaic_folder()`, `pair_folder()`, `series_folder()`, `compare_geom()`, `s3_env()`
- `ci/conftest.py`: dask fixture, logging setup

### Assertion Style

- Compare loaded `xr.Dataset`s against expected values/properties (crs, transform, shape, nodata, band names) rather than full arrays when possible.
- Use `pytest` markers and fixtures over manual skip logic.
- Reuse the `READER = Reader()` instance from `ci.scripts_utils` where appropriate.

---

## Code Style & Conventions

### Copyright header

Every Python file starts with the Apache 2.0 header (year updated at each release):

```python
# Copyright 202x, SERTIT-ICube - France, https://sertit.unistra.fr/
# This file is part of eosets project
#     https://github.com/sertit/eosets
#
# Licensed under the Apache License, Version 2.0 (the "License");
# ...
```

Always include it in new files. Do not touch the year in unrelated files.

### Docstrings

- Google-style docstrings with `Args:`, `Returns:`, `Raises:`, `Examples:`.
- Public API docstrings are rendered in the Sphinx docs (autosummary). Keep them accurate and self-contained.
- `Examples` must be runnable when used as doctests.

### Enums & typing

- Set/sensor/band enumerations are `ListEnum` (from `sertit.misc`) with per-member docstrings (see `eosets/set.py`).
- Add type hints to every new function and method (including tests).
- `from __future__ import annotations` is used in the core modules. Follow the local pattern.

### Naming

- One module per set type: `mosaic.py`, `pair.py`, `series.py` in `eosets/`.
- Private helpers are prefixed with `_`.
- Tests: `ci/test_<set_type>.py`.

### Import organisation

```python
from __future__ import annotations

import os  # stdlib
import numpy as np  # third-party
import xarray as xr
from eoreader.bands import RED  # eoreader
from sertit import AnyPath  # sertit (SERTIT utils)

from eosets import EOSETS_NAME  # eosets
from eosets.set import GeometryCheck  # eosets submodules
```

---

## Key Patterns for Contributors

### Adding a New Set Type

1. Create `eosets/<name>.py` with a `Name(Set)` class.
2. Implement the mandatory overrides:
   - `get_mosaics()`: return the list of mosaics composing the set
   - `_compute_geom()`: compute the extent or footprint of the set
   - `load()`: load bands from the set
   - `stack()`: stack bands from the set
   - `_update_attrs_constellation_specific()`: update xarray attributes
3. Register the class in `eosets/__init__.py` with the `__all__` update.
4. Add tests in `ci/test_<name>.py` following the existing per-set patterns.
5. Add the set type to `CHANGES.md` with an `ENH:` entry, to the docs (`docs/main_features.md`) and to the `README.md` object list.

### Modifying Set Behavior

- Set-level logic (merging, differencing, alignment) belongs in the set modules.
- Product-level logic (band loading, orthorectification, metadata) belongs in EOReader.
- Never duplicate product-level logic in EOSets. If a feature is missing in EOReader, add it there first.

### Adding a New Environment Variable

- EOSets-specific: declare it in `eosets/env_vars.py` with a full docstring (it is part of the public API docs), then use it in the code path.
- Product-level: declare it in `eoreader/env_vars.py` (EOSets propagates EOReader's variables).

---

## CI/CD

### GitLab CI (`.gitlab-ci.yml`): where tests run

GitHub is the primary repo. Pushes are mirrored to SERTIT's GitLab, which runs CI.

Per-PR, the `ci` suite runs (with or without S3, with data on disk or read from S3).
The heavier end-to-end suite runs on schedule and tags, including on the newest supported Python.
Stages: `lint` → `test`, in SERTIT `geo` containers. The exact job matrix is maintained in `.gitlab-ci.yml` (source of truth).

### GitHub Actions (`.github/workflows/`)

| Workflow | Purpose |
|---|---|
| `publish.yml` | On tag `v*`: build + publish to PyPI via trusted publishing |

---

## Release Procedure

Releases are made by maintainers. The procedure lives in [CONTRIBUTING.md § Release EOSets](https://github.com/sertit/eosets/blob/main/CONTRIBUTING.md#release-eosets).
Conda-forge packaging follows automatically.

> [!CAUTION]
> **A coding agent must NEVER create a new release** (no tags, no version bumps, no publish workflow dispatches).
> See the hard limits in [AGENTS.md](https://github.com/sertit/eosets/blob/main/AGENTS.md).

---

## Common Pitfalls & Gotchas

1. **Composition boundary**: never duplicate product-level logic (band loading, orthorectification, metadata parsing) in EOSets. If a feature is missing, add it to EOReader first.
2. **Dask laziness**: never force materialisation (`.compute()`, `np.asarray`, `rasters.read`) in the middle of a `load()`/`stack()` pipeline. The whole point of the dask path is to stay lazy until the user computes.
3. **Caching**: `eoreader.cache` wraps `methodtools.lru_cache` per instance. Be careful with `@cache`-decorated methods and mutable state.
4. **Cloud paths**: always use `AnyPath`/`cloudpathlib`. S3 products are byte-ranged. Reading a whole file from S3 when a window suffices is a bug.
5. **Windows vs full product**: band names encode the window (`get_band_file_name`). Changing window handling affects cached band paths.
6. **Geometry checks**: `GeometryCheck.NONE` disables checks but does not skip geometry computation. The `extent()` and `footprint()` properties are still computed.
7. **Heterogeneous sets**: when mixing constellations, always set `default_pixel_size` explicitly. The default (`COARSEST`) may not be what the user expects.
8. **numpy 2**: `rasterio>=1.3.10` and `xarray>=2024.06.0` require numpy 2. Don't reintroduce numpy-1-only patterns.
9. **Test data licensing**: do NOT commit satellite products, stacks or derived outputs. `check-added-large-files` (1600 kB) is a backstop, not a license.
10. **Copyright year**: updated project-wide at release time (`DOC:` commit). Do not do it as a side effect of unrelated PRs.

---

## External Dependencies (Key)

Key dependencies and their roles in the stack. The source of truth for what is actually installed is `pyproject.toml` (runtime `dependencies`) and `requirements.txt` (development):

| Dependency          | Purpose                                                                              |
|---------------------|--------------------------------------------------------------------------------------|
| `eoreader>=0.23.0`  | Product reading, band loading, orthorectification, metadata parsing                  |
| `sertit[full]>=1.50.2` | SERTIT utilities: `AnyPath`, rasters, geometry, `ListEnum`, CI/dask/s3 helpers     |
| `xarray` / `rioxarray` | Georeferenced arrays, raster writing                                                 |
| `rasterio`          | Raster I/O backend (GDAL)                                                            |
| `geopandas` / `shapely` | Vector data (footprints, extents, masks)                                           |
| `odc-geo`           | Geometry handling (warping)                                                          |
| `cloudpathlib[s3]` / `s3fs` | Cloud (S3) storage                                                             |
| `dask[distributed]` | Optional lazy computation                                                            |
| `methodtools`       | Per-instance `lru_cache`                                                             |

---

## Documentation

- **Source**: `docs/` (Sphinx + MyST, `.md` files with `eval-rst` blocks, notebooks rendered by `myst_nb`)
- **Build**: `sphinx-build docs docs/_build/html -E` (needs `requirements-doc.txt`)
- **Notebooks**: `docs/notebooks/{mosaic,pair,series}.ipynb`. Outputs are served from a Jupyter cache (see `readthedocs.yml` and the *Update notebooks* section of `CONTRIBUTING.md`)
- **API docs**: generated by autosummary from module docstrings
- **Online**: https://eosets.readthedocs.io/latest/
- `docs/contributing.md` and `docs/history.md` simply include `CONTRIBUTING.md` and `CHANGES.md`. Keep those files as the source of truth.
