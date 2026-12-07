# Main features

EOSets is a thin wrapper around [EOReader](https://eoreader.readthedocs.io/latest/): it composes EOReader products into sets of products, and propagates the product-level features (bands, indices, cleaning, DEM, windows, ...) to the set level.

Everything that is true for a single product in EOReader stays true here: the same band names, the same `load`/`stack` keywords, the same nodata conventions, the same orthorectified UTM grids. For details on any of these, see the [EOReader main features](https://eoreader.readthedocs.io/latest/main_features.html) page.

The three set objects are:

- `Mosaic`: contiguous products acquired the same day
- `Pair`: a reference mosaic and a secondary mosaic that overlap
- `Series`: a list of mosaics with different datetimes that overlap

![eosets_objects](_static/eosets_objects.png)

## Mosaic

A `Mosaic` groups several EOReader products that are contiguous and acquired on the same day.

```python
from eosets import Mosaic
from eoreader.bands import NDVI, NIR

s2_paths = [
    r"S2B_MSIL2A_20220228T102849_N0400_R108_T32TLT_20220228T134712.SAFE",
    r"S2B_MSIL2A_20220228T102849_N0400_R108_T32ULU_20220228T134712.SAFE",
    r"S2B_MSIL2A_20220228T102849_N0400_R108_T32ULV_20220228T134712.SAFE",
]

mosaic = Mosaic(s2_paths)
```

Paths can be given as a list of paths, a single path, or already-opened `eoreader.Product` objects. The mosaic checks that all components have the same sensor type and the same date, and that they are contiguous.

### Contiguity check

The `contiguity_check` keyword controls how contiguity is verified:

- `GeometryCheck.EXTENT` (default): the union of the product extents must be a single polygon
- `GeometryCheck.FOOTPRINT`: the union of the product footprints must be a single polygon
- `GeometryCheck.NONE`: no check is performed

### Mosaicing method

The `mosaic_method` keyword controls how the bands of the products are merged:

- `MosaicMethod.VRT` (default): a VRT is built over the product bands. Lightweight and fast; the product temporary files are kept.
- `MosaicMethod.GTIFF`: the bands are merged into a single GeoTIFF. The product temporary files are removed.

### Load and stack

`Mosaic.load` and `Mosaic.stack` behave like their EOReader counterparts, but operate on the merged set.

```python
import os

# Load bands and indices
ds = mosaic.load(bands=[NIR, NDVI], pixel_size=20)

# Write a stack on disk
stk = mosaic.stack(
    bands=[NIR, NDVI],
    pixel_size=20,
    stack_path=os.path.join(mosaic.output, "stack.tif"),
)
```

The additional arguments (`window`, `clean_optical`, `to_reflectance`, DEM keywords, ...) are the same as in EOReader. See the [EOReader main features](https://eoreader.readthedocs.io/latest/main_features.html) page for the full list.

## Pair

A `Pair` is composed of a reference mosaic and a secondary mosaic that overlap. The secondary is aligned on the reference.

```python
from eosets import Pair
from eoreader.bands import NBR

pair = Pair(
    reference_paths=[r"S2A_MSIL1C_20200824T110631_N0209_R137_T29TQE_20200824T150432.zip"],
    secondary_paths=[r"S2B_MSIL1C_20200908T110619_N0209_R137_T29TQE_20200908T132324.zip"],
)
```

The `reference_paths` and `secondary_paths` can be given as a list of paths, a single path, or an already-created `Mosaic`. A pair with only a reference (no secondary) is allowed. The `contiguity_check` keyword is propagated to the underlying mosaics.

### Overlap check

The `overlap_check` keyword controls how the overlap between the two mosaics is verified:

- `GeometryCheck.EXTENT` (default): the reference and secondary extents must intersect
- `GeometryCheck.FOOTPRINT`: the reference and secondary footprints must intersect
- `GeometryCheck.NONE`: no check is performed

### Difference bands

`Pair.load` and `Pair.stack` accept three band lists: `reference_bands`, `secondary_bands`, and `diff_bands`. The difference bands are computed as `reference - secondary` by default, or `secondary - reference` with `diff_method=DiffMethod.SECONDARY_REFERENCE`.

```python
ref_ds, sec_ds, diff_ds = pair.load(
    reference_bands=[NBR],
    secondary_bands=[NBR],
    diff_bands=[NBR],
    pixel_size=30,
)
```

The difference bands are written on disk with a `d` prefix (e.g. `dNBR`).

## Series

A `Series` is a list of mosaics with different datetimes that overlap. The mosaics are aligned on a reference mosaic.

```python
from eosets import Series
from eoreader.bands import NBR

s2_paths = [
    [r"S2A_MSIL1C_20200824T110631_N0209_R137_T29TQE_20200824T150432.zip"],
    [r"S2B_MSIL1C_20200908T110619_N0209_R137_T29TQE_20200908T132324.zip"],
]

series = Series(paths=s2_paths)
```

Each element of `paths` is a list of paths (or a `Mosaic`) corresponding to one mosaic of the series. All mosaics must have a different datetime and must overlap. The `contiguity_check` keyword is propagated to the underlying mosaics.

### Alignment

The `alignement` keyword controls which mosaic is used as the reference for alignment:

- `Alignment.FIRST` (default): align on the first mosaic
- `Alignment.LAST`: align on the last mosaic
- `Alignment.MEAN`, `Alignment.CUSTOM`, `Alignment.EXTERNAL`: not yet implemented

### Load and stack

`Series.load` returns a `xr.Dataset` with a `time` dimension, one slice per mosaic.

```python
ds = series.load(bands=[NBR], pixel_size=30)
# ds["NBR"].dims -> (y, x, time), one time slice per mosaic
```

`Series.stack` stacks all bands of all mosaics, with the time encoded in the band names (e.g. `2020-08-24T11:06:31_NBR`).

## Default pixel size

In case of a heterogeneous set (products from different constellations), it is not straightforward to determine the default pixel size. The `default_pixel_size` keyword controls this:

- `None` (default for heterogeneous sets): the coarsest pixel size of the set, with a warning
- `DefaultPixelSize.COARSEST`: the coarsest pixel size of the set
- `DefaultPixelSize.MOST_RES`: the most resolute pixel size of the set
- A floating point number: a custom pixel size

For example, in the case of a Series of Sentinel-2 and Landsat-8 data:

- Nothing specified: the default pixel size is 30 meters
- `default_pixel_size="coarsest"`: the default pixel size is 30 meters
- `default_pixel_size="most_resolute"`: the default pixel size is 10 meters
- `default_pixel_size=20`: the default pixel size is 20 meters

## Other features

### Extent and footprint

The `extent` and `footprint` of a set are computed from the components:

- `Mosaic`: union of the product extents/footprints
- `Pair`: intersection of the reference and secondary extents/footprints
- `Series`: intersection of all mosaic extents/footprints

They are returned as `gpd.GeoDataFrame`, in the CRS of the first product.

### Output management

Each set has an `output` directory, where the temporary files (merged bands, difference bands, stacks) are written. If no `output_path` is given, a temporary directory is created and cleaned up when the set is deleted.

```python
mosaic = Mosaic(s2_paths, output_path=os.path.abspath("./output"))
```

The `remove_tmp` keyword (default `True`) controls whether the temporary files are removed when the set is deleted.

### Condensed name

Each set has a `condensed_name`, a compact identifier built from the dates and constellations of its components. It is used to name the files written on disk.

```python
mosaic.condensed_name
# '20220228_S2B'

pair.condensed_name
# '20200824_S2A_20200908_S2B'
```

An `id` can be given to override the condensed name.

## Examples

See the notebooks for complete examples:

- [Mosaic](https://eosets.readthedocs.io/latest/notebooks/mosaic.html)
- [Pair](https://eosets.readthedocs.io/latest/notebooks/pair.html)
- [Series](https://eosets.readthedocs.io/latest/notebooks/series.html)
