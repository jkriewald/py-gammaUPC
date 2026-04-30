import pytest

from gammaupc.core import GammaUPC


@pytest.fixture(autouse=True)
def clear_gammaupc_cache():
    GammaUPC.clear_cache()
    yield
    GammaUPC.clear_cache()