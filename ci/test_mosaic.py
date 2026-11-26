"""Testing mosaics"""

import os

import pytest
from eoreader.bands import NBR, NDVI, NIR, SLOPE
from eoreader.env_vars import CI_EOREADER_BAND_FOLDER, DEM_PATH
from eoreader.reader import Reader
from rasterio.windows import Window
from sertit import ci, path
from tempenv import tempenv

from ci.scripts_utils import (
    compare_geom,
    data_folder,
    get_ci_data_dir,
    get_copdem_30,
    get_output,
    mosaic_folder,
    s3_env,
)
from eosets import Mosaic
from eosets.exceptions import IncompatibleProducts
from eosets.set import GeometryCheck

ci.reduce_verbosity()

ON_DISK = False


def get_ci_mosaic_data_dir():
    return str(get_ci_data_dir() / "MOSAIC")


@s3_env
def test_s2_mosaic(tmp_path):
    """Test mosaic object with Sentinel-2 products"""
    with tempenv.TemporaryEnvironment(
        {DEM_PATH: get_copdem_30(), CI_EOREADER_BAND_FOLDER: get_ci_mosaic_data_dir()}
    ):
        # Get some Sentinel-2 paths
        s2_32umu = (
            data_folder()
            / "S2B_MSIL2A_20220330T102619_N0400_R108_T32UMU_20220330T141833.SAFE"
        )
        s2_32ulu = (
            data_folder()
            / "S2B_MSIL2A_20220228T102849_N0400_R108_T32ULU_20220228T134712.SAFE"
        )
        s2_32ulv = (
            data_folder()
            / "S2B_MSIL2A_20220228T102849_N0400_R108_T32ULV_20220228T134712.SAFE"
        )

        output = get_output(tmp_path, "MOSAIC", ON_DISK)

        # First try with incompatible products
        with pytest.raises(IncompatibleProducts):
            mosaic = Mosaic(
                [s2_32umu, s2_32ulu], output_path=output, mosaic_method="VRT"
            )

        # Create object
        mosaic = Mosaic(
            [s2_32ulv, s2_32ulu], mosaic_method="VRT", remove_tmp=not ON_DISK
        )
        mosaic.output = os.path.join(output, mosaic.condensed_name)

        # Some checks
        # TODO: add more
        ci.assert_val(mosaic.is_optical, True, "Is Optical?")
        ci.assert_val(mosaic.is_sar, False, "Is SAR?")

        # Check extent
        compare_geom("extent", mosaic, mosaic_folder(), ON_DISK)

        # Check footprint
        compare_geom("footprint", mosaic, mosaic_folder(), ON_DISK)

        # Stack with a pixel_size of 600m
        mosaic_out = mosaic.output / "stack.tif"
        bands = [NIR, "NDVI"]
        assert mosaic.has_bands(bands)
        mosaic.stack(
            bands,
            stack_path=mosaic_out,
            pixel_size=600,
        )

        # Get mosaics and get prods
        ci.assert_val(mosaic.get_mosaics(), [mosaic], "get_mosaics")
        ci.assert_val(len(mosaic.get_prods()), 2, "get_prods")

        # Test it
        if ON_DISK:
            ci_path = mosaic_out
        else:
            ci_path = mosaic_folder() / mosaic.condensed_name / mosaic_out.name

        try:
            ci.assert_raster_equal(mosaic_out, ci_path)
        except AssertionError:
            from sertit import misc

            if misc.compare_version("sertit", "1.55", ">"):
                pytest.xfail(
                    reason="Diff in bands are OK with unreleased eoreader / sertit / geoutils / xdem versions."
                )

        # Not implemented
        with pytest.raises(NotImplementedError):
            mosaic.read_mtd()

        # Clean everything
        if not ON_DISK:
            mosaic.clear()
            mosaic.clean_tmp()


@s3_env
def test_mosaic_dem(tmp_path):
    """Test mosaic object with Sentinel-2 products"""
    with tempenv.TemporaryEnvironment(
        {DEM_PATH: get_copdem_30(), CI_EOREADER_BAND_FOLDER: get_ci_mosaic_data_dir()}
    ):
        s2_32ulu = (
            data_folder()
            / "S2B_MSIL2A_20220228T102849_N0400_R108_T32ULU_20220228T134712.SAFE"
        )

        output = get_output(tmp_path, "MOSAIC_DEM", ON_DISK)

        # Create object
        mosaic = Mosaic([s2_32ulu], mosaic_method="VRT", remove_tmp=not ON_DISK)
        mosaic.output = os.path.join(output, mosaic.condensed_name)

        # Juste make it work for DEM bands
        mosaic.load(SLOPE, pixel_size=30, window=Window(0, 0, 250, 250))


@s3_env
def test_mono_mosaic(tmp_path):
    """Test mosaic object with Sentinel-2 products (only one product)"""

    with tempenv.TemporaryEnvironment(
        {CI_EOREADER_BAND_FOLDER: get_ci_mosaic_data_dir()}
    ):
        output = get_output(tmp_path, "MOSAIC", ON_DISK)

        # Get some Sentinel-2 paths
        s2_32umu = (
            data_folder()
            / "S2B_MSIL2A_20220330T102619_N0400_R108_T32UMU_20220330T141833.SAFE"
        )

        # Create object
        mosaic = Mosaic([s2_32umu], mosaic_method="VRT", remove_tmp=not ON_DISK)
        mosaic.output = os.path.join(output, mosaic.condensed_name)
        mosaic.stack(
            [NDVI],
            pixel_size=600,
        )

        # Some checks
        # TODO: add more
        ci.assert_val(mosaic.is_optical, True, "Is Optical?")
        ci.assert_val(mosaic.is_sar, False, "Is SAR?")

        # Just see if this doesn't fail


def test_mosaic_from_custom_prod(tmp_path):
    with tempenv.TemporaryEnvironment(
        {CI_EOREADER_BAND_FOLDER: get_ci_mosaic_data_dir()}
    ):
        output = get_output(tmp_path, "MOSAIC", ON_DISK)

        # Get a custom stack path
        pld_psh_path = data_folder() / "pld_psh.tif"

        # Create object
        pld_psh = Reader().open(
            pld_psh_path,
            custom=True,
            sensor_type="OPTICAL",
            band_map={"BLUE": 1, "GREEN": 2, "RED": 3, "NIR": 4},
        )
        mosaic = Mosaic(pld_psh, mosaic_method="VRT", remove_tmp=not ON_DISK)
        mosaic.output = os.path.join(output, mosaic.condensed_name)
        stack = mosaic.stack(
            [NDVI, "RED", "BLUE"],
            pixel_size=60,
            stack_path=output / "stack.tif",
        )

        # Some checks
        # TODO: add more
        ci.assert_val(mosaic.is_optical, True, "Is Optical?")
        ci.assert_val(mosaic.is_sar, False, "Is SAR?")
        ci.assert_val(stack.rio.count, 3, "Count")


def test_ci_eoreader_band_folder(tmp_path):
    """Test mosaic with CI_EOREADER_BAND_FOLDER set to an arbitrary diretcory."""
    with tempenv.TemporaryEnvironment(
        {CI_EOREADER_BAND_FOLDER: get_ci_mosaic_data_dir()}
    ):
        output = get_output(tmp_path, "MOSAIC", ON_DISK)

        # Get some Sentinel-2 paths
        s2_32umu = (
            data_folder()
            / "S2B_MSIL2A_20220330T102619_N0400_R108_T32UMU_20220330T141833.SAFE"
        )

        # Create object
        mosaic = Mosaic([s2_32umu], mosaic_method="VRT", remove_tmp=not ON_DISK)
        mosaic.output = os.path.join(output, mosaic.condensed_name)
        mosaic.stack(
            [NBR],
            pixel_size=600,
        )

        # Some checks
        # TODO: add more
        ci.assert_val(mosaic.is_optical, True, "Is Optical?")
        ci.assert_val(mosaic.is_sar, False, "Is SAR?")

        ci.assert_val(len(mosaic), 1, "Number of products")


def test_mosaic_from_custom_prod_disconnected(tmp_path):
    # Get a custom stack path
    fw082_folder = data_folder() / "FW082"
    fw082_pre_paths = fw082_folder.glob("PRE/*/*.TIL")

    vantor_band_map = {"BLUE": 1, "GREEN": 2, "RED": 3, "NIR": 4}
    pre_prods = []
    for prod_path in fw082_pre_paths:
        pre_prods.append(
            Reader().open(
                prod_path,
                custom=True,
                sensor_type="OPTICAL",
                band_map=vantor_band_map,
                condensed_name=path.get_filename(prod_path),
            )
        )

    # Mosaic is disconnected, so contiguity test should fail
    with pytest.raises(IncompatibleProducts):
        Mosaic(
            pre_prods,
            remove_tmp=not ON_DISK,
        )

    # Don't check contiguity and it should work
    mosaic = Mosaic(
        pre_prods, remove_tmp=not ON_DISK, contiguity_check=GeometryCheck.NONE
    )

    assert len(mosaic.extent()) == 2

    ci.assert_val(len(mosaic), 2, "Number of products")


# TODO: Add tests for SAR mosaics
