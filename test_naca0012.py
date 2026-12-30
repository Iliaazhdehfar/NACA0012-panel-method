import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from naca0012 import naca0012_geometry, build_panels, solve_panel


@pytest.fixture(scope="module")
def solution():
    pan = build_panels(*naca0012_geometry())
    sigma, _, cp = solve_panel(pan)
    return pan, sigma, cp


def test_maximum_thickness():
    _, y = naca0012_geometry()
    assert y.max() - y.min() == pytest.approx(0.12, abs=1e-3)


def test_symmetry_at_zero_alpha(solution):
    cp = solution[2][:-1]  # last panel is the trailing-edge base
    np.testing.assert_allclose(cp, cp[::-1], atol=1e-8)


def test_minimum_cp(solution):
    pan, _, cp = solution
    assert cp.min() == pytest.approx(-0.41, abs=0.02)
    assert 0.08 < pan["xm"][np.argmin(cp)] < 0.16


def test_net_source_strength_near_zero(solution):
    pan, sigma, _ = solution
    assert abs(np.sum(sigma * pan["S"])) < 0.01
