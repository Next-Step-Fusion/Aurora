import ctypes as C
import os
import sys

import pytest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import support  # noqa: E402


def pytest_addoption(parser):
    g = parser.getgroup("aurora standalone")
    g.addoption("--lib", default=None,
                help="libaurora_standalone to test (default: AURORA_COUPLING_LIB, "
                     "else an fpm release build into tests/_build)")
    g.addoption("--substeps", type=int, default=4,
                help="substeps per time step (aurora_n_substeps) of the tested runs (default 4)")
    g.addoption("--plot", action="store_true", default=False,
                help="write figures and gifs")
    g.addoption("--plot-dir", default=None,
                help="where figures go (default tests/outputs)")


@pytest.fixture(scope="session")
def lib(request):
    path = support.library_path(request.config.getoption("--lib"))
    print(f"\nlibrary: {path}")
    return C.CDLL(str(path))


@pytest.fixture(scope="session")
def substeps(request):
    return request.config.getoption("--substeps")


@pytest.fixture(scope="session")
def plot_dir(request):
    if not request.config.getoption("--plot"):
        return None
    out = request.config.getoption("--plot-dir") or os.path.join(support.HERE, "outputs")
    os.makedirs(out, exist_ok=True)
    return out
