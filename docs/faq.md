# Frequently Asked Questions (FAQ)

## EOSets

### Can I use EOSets with any EOReader product?

Yes. EOSets composes EOReader products, so any constellation supported by EOReader can be used in a `Mosaic`, `Pair`, or `Series`. See the [EOReader optical](https://eoreader.readthedocs.io/latest/optical.html) and [SAR](https://eoreader.readthedocs.io/latest/sar.html) pages for the list of supported constellations.

### What is the difference between a Mosaic, a Pair, and a Series?

- A `Mosaic` groups contiguous products acquired on the **same day**. It is used to merge several tiles of the same acquisition.
- A `Pair` is composed of a **reference** mosaic and a **secondary** mosaic that overlap. It is used to compute difference bands (e.g. `dNBR` for fire detection).
- A `Series` is a list of mosaics with **different datetimes** that overlap. It is used to build time series.

### Can I mix different constellations in a set?

Yes, but with constraints:

- A `Mosaic` requires all products to have the **same sensor type** (optical or SAR) and the **same date**. Mixing Sentinel-2 and Landsat-8 in a mosaic is not allowed.
- A `Pair` and a `Series` can mix constellations, but the `default_pixel_size` keyword must be set to avoid ambiguity (see the *Default pixel size* section of the [Main features](main_features) page).

### Why do I get an `IncompatibleProducts` error?

This error is raised when the products given to a set are not compatible:

- `Mosaic`: products are not contiguous, or have different dates, or have different sensor types
- `Pair`: the reference and secondary mosaics do not overlap
- `Series`: two mosaics have the same datetime, or the mosaics do not overlap

You can disable the checks with `contiguity_check=GeometryCheck.NONE` and/or `overlap_check=GeometryCheck.NONE`, but this is not recommended.

### How do I load bands with a window?

The `window` keyword is propagated to EOReader. You can pass a `gpd.GeoDataFrame`, a `shapely` geometry, or a path to a vector file.

```python
ds = mosaic.load(bands=[NIR], window=aoi_path, pixel_size=20)
```

See the [EOReader windowed reading notebook](https://eoreader.readthedocs.io/latest/notebooks/windowed_reading.html) for details.

### How do I use a DEM with EOSets?

Set the `DEM_PATH` environment variable (from `eoreader.env_vars`) to the path of your DEM, then load DEM bands as usual.

```python
import os
from eoreader.env_vars import DEM_PATH
from eoreader.bands import SLOPE, HILLSHADE

os.environ[DEM_PATH] = r"/path/to/my_dem.tif"
ds = mosaic.load(bands=[SLOPE, HILLSHADE], pixel_size=30)
```

See the [EOReader DEM notebook](https://eoreader.readthedocs.io/latest/notebooks/dem.html) for details.

### Can I use Dask with EOSets?

Yes, EOSets propagates the Dask support of EOReader. Set the `EOREADER_USE_DASK` environment variable to `1`. See the [EOReader FAQ](https://eoreader.readthedocs.io/latest/faq.html) for the caveats.

### Where are the temporary files written?

Each set has an `output` directory. If no `output_path` is given, a temporary directory is created. The merged bands, difference bands, and stacks are written there. Set `remove_tmp=False` to keep the files after the set is deleted.

### Can I create a multi-pair (several reference/secondary couples)?

No, multi-pairs are not implemented. Use a list of `Pair` objects instead. If you need this feature, open an issue to discuss it.

## EOReader

EOSets depends on EOReader. For questions about EOReader itself (band names, cleaning methods, orthorectification, SNAP, ...), see the [EOReader FAQ](https://eoreader.readthedocs.io/latest/faq.html).
