import logging
import os

import pytest

from eosets.utils import EOSETS_NAME

LOGGER = logging.getLogger(EOSETS_NAME)


@pytest.fixture(autouse=True)
def run_before_tests():
    """Fixture to execute asserts before and after a test is run"""
    from eoreader.env_vars import USE_DASK
    from sertit import dask

    # Declare dask cluster
    if os.getenv(USE_DASK, "0") == "1":
        os.environ[dask.SERTIT_DEFAULT_CHUNKS] = "auto"
        with (
            dask.get_or_create_dask_client(processes=True),
        ):
            yield  # this is where the testing happens
    else:
        os.environ[dask.SERTIT_DEFAULT_CHUNKS] = "none"
        os.environ["CI_SERTIT_USE_DASK"] = "0"
        os.environ[USE_DASK] = "0"
        yield
