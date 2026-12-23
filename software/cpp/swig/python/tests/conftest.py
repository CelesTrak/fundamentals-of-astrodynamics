"""Fixtures for the DTM-2012 tests."""

import os
from pathlib import Path

import pytest


@pytest.fixture(scope="session")
def coeff_file():
    path = Path(__file__).resolve().parents[5] / "datalib" / "dtm_2012_NF.dat"
    return os.path.relpath(path)


@pytest.fixture(scope="session")
def unc_files(tmp_path_factory):
    # DTMInit requires three uncertainty grids even for density-only calls.
    directory = tmp_path_factory.mktemp("dtm")
    files = [directory / f"unc{i}.dat" for i in range(3)]
    for path in files:
        path.write_text(" 0.0000E+00 " * (18 * 24) + "\n")
    return tuple(min((str(p), os.path.relpath(p)), key=len) for p in files)


@pytest.fixture(scope="session")
def data_available(coeff_file):
    return os.path.isfile(coeff_file) and os.access(coeff_file, os.R_OK)
