import os
import shutil
import tempfile

# Set before the settings are loaded, so the cluster workers inherit it. On
# network storage, deleting a file that is still open leaves a .nfs file behind,
# and then removing its directory fails.
_worker_storage = tempfile.mkdtemp(prefix="clineage-tests-")
os.environ["CLINEAGE_DATA_STORE"] = _worker_storage

import django
django.setup()

import pytest

from django.conf import settings

# pytest-django may have loaded them already.
settings.DATA_STORE = _worker_storage


def pytest_addoption(parser):
    parser.addoption("--runslow", action="store_true", help="run slow tests")


def pytest_configure(config):
    config.addinivalue_line("markers", "slow: only run with --runslow")
    config.addinivalue_line(
        "markers", "needs_migrations: uses views and triggers created by migrations")


def pytest_collection_modifyitems(config, items):
    for item in items:
        if "slow" in item.keywords and not config.getoption("--runslow"):
            item.add_marker(pytest.mark.skip(reason="need --runslow option to run"))
        if "needs_migrations" in item.keywords and config.getoption("nomigrations"):
            item.add_marker(pytest.mark.skip(reason="No migrations, no view."))


@pytest.fixture(scope="session")
def temp_storage():
    t = tempfile.mkdtemp()
    settings.DATA_STORE = t
    yield
    for root, dirs, files in os.walk(t, topdown=False):
        if files:
            shutil.rmtree(t)
            raise Exception("Extra files in dir {}: {}".format(root, files))
        os.rmdir(root)


def pytest_unconfigure(config):
    shutil.rmtree(_worker_storage, ignore_errors=True)
