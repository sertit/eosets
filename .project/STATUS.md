# EOSets Documentation

## Task
Create genAI documentation for the eosets project, reusing and adapting the documentation style/content from eoreader.

## Status: PENDING OWNER ACCEPTANCE

## Changes
- **New files**:
  - `docs/main_features.md`: Main features page (Mosaic, Pair, Series, default pixel size, other features)
  - `docs/faq.md`: FAQ page (EOSets-specific questions, references to EOReader FAQ)
  - `docs/contributing.md`: Includes `CONTRIBUTING.md`
  - `docs/architecture.md`: Brief architecture reference (class hierarchy, key enums, modules, build/test, CI/CD)
  - `docs/_static/custom.css`: Copied from eoreader (adapted header comment)
- **Modified files**:
  - `docs/index.md`: Added "For Users" toctree (main_features, faq) and "For Contributors" entries (contributing, architecture)
  - `docs/conf.py`: Added `html_css_files = ["custom.css"]`
  - `CONTRIBUTING.md`: Updated to match eoreader's style (quick start, commit conventions, AI policy, release procedure)

## Review
- qwen-reviewer: **Accept with minor changes**
  - 3 minor issues found and fixed:
    1. Misleading shape comment in Series example → fixed to `ds["NBR"].dims -> (y, x, time)`
    2. Missing `import os` in Mosaic stack example → added
    3. `default_pixel_size="20"` should be `20` (string would raise ValueError) → fixed
  - 2 nits addressed:
    4. `contiguity_check` not documented for Pair/Series → added one-line mention
    5. "Abstract base class" imprecise for `Set` → changed to "base class"
  - 1 info item: source code bug in `series.py:267` (intersection with self instead of next mosaic). Not a doc defect; noted for separate fix.

## Checks
- Sphinx build: `sphinx-build docs docs/_build/html -E` → **succeeded, 2 warnings**
  - Warning 1: intersphinx inventory for `rioxarray` not fetchable (404) — pre-existing, network-dependent
  - Warning 2: `README.md:9` image `docs/_static/eosets_objects.png` not readable — pre-existing, relative path issue
- No new warnings introduced by the documentation changes

## Limitations
- The `README.md` image warning is pre-existing and not addressed
- The intersphinx warning is network-dependent and pre-existing
- No context file was added (per owner instruction)
- Source code bug in `series.py:267` (intersection logic) noted but not fixed (out of scope for docs task)

## Next Steps
- Owner acceptance
- Owner commits manually

## Source fix applied
- `eosets/series.py:262-269`: Fixed `_compute_geom` intersection logic. Was `geom.overlay(geom, "intersection")` (self-intersection no-op), now correctly intersects with each mosaic's geometry.
- `CHANGES.md`: Added `FIX:` entry for the series geometry fix and `DOC:` entry for the new pages.
- Tests: 7/7 series tests pass (1 deselected: `test_series_from_custom_prod_disconnected` requires CI data not available locally).
