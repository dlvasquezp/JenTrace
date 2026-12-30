# -*- coding: utf-8 -*-
"""Tests of the 2D plot, one per type of surface (see docs/core/plt_fnc.md)."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pytest
from matplotlib.patches import Arc, FancyArrowPatch

import JenTrace.core.opt_sfc as optElement
from JenTrace.core.opt_dsg import OpDesign
from JenTrace.core.opt_sys import OpSysData
from JenTrace.core.plt_fnc import conic_profile, mechanical_SemDia, plot_system
from JenTrace.core.ray_src import PointSource

Z1 = 10  # vertex of the first surface: thickness of the default object


@pytest.fixture(autouse=True)
def close_figures():
    yield
    plt.close("all")


def draw(*surfaces):
    system = OpSysData()
    for surface in surfaces:
        system.add_surface(surface)
    fig, ax = plt.subplots()
    plot_system(system, fig=fig, ax=ax)
    fig.canvas.draw()
    return ax


def patches(ax, kind):
    return [p for p in ax.patches if isinstance(p, kind)]


def profiles(ax):
    """Sampled curves; the straight lines have only 2 or 3 points."""
    return [line.get_xydata() for line in ax.lines if len(line.get_xdata()) > 3]


def has_vertical_line(ax, z, h):
    return any(np.allclose(line.get_xydata(), [[z, h], [z, -h]]) for line in ax.lines)


@pytest.mark.parametrize("curvature, angle", [(0.2, 180), (-0.2, 0)])
def test_standard(curvature, angle):
    ax = draw(optElement.standard(thickness=2, curvature=curvature, material=1.5, clearSemDia=2))
    (arc,) = patches(ax, Arc)
    assert arc.center == pytest.approx((Z1 + 1/curvature, 0))
    assert arc.width == arc.height == pytest.approx(10)
    assert arc.angle == angle
    assert arc.theta2 == pytest.approx(np.degrees(np.arcsin(0.4)))


def test_standard_flat():
    ax = draw(optElement.standard(thickness=2, curvature=0, material=1.5, clearSemDia=2))
    assert not patches(ax, Arc)
    assert has_vertical_line(ax, Z1, 2)


def test_grin():
    ax = draw(optElement.grin(thickness=2, curvature=0.2, clearSemDia=2, n0=1.5),
              optElement.standard(thickness=2, curvature=-0.2, material=1, clearSemDia=2))
    assert [a.center[0] for a in patches(ax, Arc)] == pytest.approx([Z1 + 5, Z1 + 2 - 5])


def test_paraxial():
    ax = draw(optElement.paraxial(thickness=2, focalLength=10, clearSemDia=2))
    assert len(patches(ax, FancyArrowPatch)) == 1
    assert not patches(ax, Arc)


@pytest.mark.parametrize("K", [-2.5, -1, -0.5, 0, 1.5])
@pytest.mark.parametrize("curvature", [0.2, -0.2])
def test_aspheric(curvature, K):
    ax = draw(optElement.aspheric(thickness=2, curvature=curvature, material=1.5, clearSemDia=2, K=K))
    assert not patches(ax, Arc)
    (curve,) = profiles(ax)
    sag, y = curve[:, 0] - Z1, curve[:, 1]
    assert (y[0], y[-1]) == pytest.approx((-2, 2))
    # Implicit equation of a conic, independent of the sag formula
    assert y**2 - 2*sag/curvature + (1 + K)*sag**2 == pytest.approx(0, abs=1e-9)
    assert np.sign(sag[-1]) == np.sign(curvature)


def test_aspheric_flat():
    ax = draw(optElement.aspheric(thickness=2, curvature=0, material=1.5, clearSemDia=2, K=-1))
    (curve,) = profiles(ax)
    assert np.all(curve[:, 0] == Z1)


@pytest.mark.parametrize("curvature", [0.5, -0.5])
@pytest.mark.parametrize("clearSemDia", [1, 5])  # 5: larger than the radius
def test_aspheric_without_conic_equals_standard(curvature, clearSemDia):
    args = dict(curvature=curvature, clearSemDia=clearSemDia)
    assert mechanical_SemDia(3, optElement.aspheric(K=0, **args)) == pytest.approx(
        mechanical_SemDia(3, optElement.standard(**args)))


def test_aspheric_larger_than_conic():
    sag, y = conic_profile(optElement.aspheric(curvature=0.5, clearSemDia=5, K=3))
    assert np.all(np.isfinite(sag))
    assert (sag[-1], y[-1]) == pytest.approx((0.5, 1))  # R/(1+K), R/sqrt(1+K)


def test_aspheric_edge_lines_meet_profile():
    ax = draw(optElement.aspheric(thickness=3, curvature=0.3, material=1.5, clearSemDia=2, K=-1),
              optElement.aspheric(thickness=3, curvature=-0.3, material=1, clearSemDia=2, K=-3))
    front, back = profiles(ax)
    edges = [line.get_xydata() for line in ax.lines if len(line.get_xdata()) == 3]
    for end in (0, -1):
        assert any(np.allclose(e[0], front[end]) and np.allclose(e[-1], back[end]) for e in edges)


def test_surfaces_are_drawn_in_the_given_axes():
    system = OpSysData()
    system.add_surface(optElement.standard(thickness=2, curvature=0.2, material=1.5, clearSemDia=2))
    fig, (first, last) = plt.subplots(1, 2)  # 'last' is the current axes
    plot_system(system, fig=fig, ax=first)
    assert len(patches(first, Arc)) == 1
    assert not last.patches


def test_design_with_traces():
    system = OpSysData()
    system.add_surface(optElement.standard(thickness=2, curvature=0.2, material=1.5, clearSemDia=2))
    system.add_surface(optElement.standard(thickness=5, curvature=-0.2, material=1, clearSemDia=2))
    fig, ax = OpDesign(PointSource([0, 0.5, 0], 635), system, aprRad=1, aprInd=1).plot()
    assert len(patches(ax, Arc)) == 2
    assert any(line.get_color() == "b" for line in ax.lines)
