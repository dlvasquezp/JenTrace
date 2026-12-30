# -*- coding: utf-8 -*-
"""
Tests of the 2D plot, one per case.

Run as a script to see the figures:   python tests/core/plt_fnc_test.py
Run with pytest to check the values:  python -m pytest tests/core/plt_fnc_test.py
"""
import matplotlib
if __name__ != "__main__":
    matplotlib.use("Agg")   # pytest: do not open windows
import matplotlib.pyplot as plt
from matplotlib.patches import Arc, FancyArrowPatch
import numpy as np

import JenTrace.core.opt_sfc as optElement
from JenTrace.core.opt_dsg import OpDesign
from JenTrace.core.opt_sys import OpSysData
from JenTrace.core.plt_fnc import plot_system
from JenTrace.core.ray_src import PointSource


#%% Auxiliary functions
def build_system(*surfaces):
    syst = OpSysData()
    for surface in surfaces:
        syst.add_surface(surface)
    return syst

def example_system():
    return build_system(
        optElement.standard(thickness=2, curvature=0,    material=1.0, clearSemDia=2),
        optElement.standard(thickness=2, curvature=0.2,  material=1.5, clearSemDia=2),
        optElement.standard(thickness=1, curvature=-0.2, material=1,   clearSemDia=3),
        optElement.standard(thickness=4, curvature=-0.2, material=1.1, clearSemDia=2),
        optElement.standard(thickness=3, curvature=-0.3, material=1,   clearSemDia=2),
        optElement.standard(thickness=4, curvature=+0.4, material=1.8, clearSemDia=1.5))

def draw(syst, title):
    fig, ax = plt.subplots()
    plot_system(syst, fig=fig, ax=ax)
    ax.set_title(title)
    ax.set_aspect('equal')
    return ax

def vertices(syst):
    """Z position of each surface, starting with the object at 0"""
    return np.cumsum([0] + [s.thickness for s in syst.surfaceData[:-1]])

def get_patches(ax, kind):
    return [p for p in ax.patches if isinstance(p, kind)]

def check_arcs(ax, syst):
    """Every curved surface is an arc with the correct radius and center"""
    expected = [(z + 1/s.curvature, 2/abs(s.curvature))
                for z, s in zip(vertices(syst), syst.surfaceData) if s.curvature]
    drawn = [(arc.center[0], arc.width) for arc in get_patches(ax, Arc)]
    assert len(drawn) == len(expected)
    assert np.allclose(drawn, expected)

def check_conic(ax, z, surface):
    """One of the curves fulfills y**2 - 2*R*z + (1+K)*z**2 = 0 up to clearSemDia"""
    R = 1/surface.curvature
    for line in ax.lines:
        sag, y = line.get_xdata() - np.array(z), np.array(line.get_ydata())
        if (len(y) > 3 and np.allclose(y**2 - 2*R*sag + (1+surface.K)*sag**2, 0)
                and np.isclose(y.max(), surface.clearSemDia)
                and np.isclose(y.min(), -surface.clearSemDia)):
            return
    raise AssertionError('{} is not drawn at z={}'.format(surface, z))


#%% Types of surface
def test_standard():
    syst = build_system(
        optElement.standard(thickness=2, curvature=0.2,  material=1.5, clearSemDia=2),
        optElement.standard(thickness=3, curvature=-0.2, material=1,   clearSemDia=2))
    check_arcs(draw(syst, 'standard'), syst)

def test_standard_flat():
    syst = build_system(
        optElement.standard(thickness=2, curvature=0, material=1.5, clearSemDia=2),
        optElement.standard(thickness=3, curvature=0, material=1,   clearSemDia=2))
    ax = draw(syst, 'standard, flat')
    assert not get_patches(ax, Arc)
    for z in vertices(syst)[1:3]:
        assert any(np.allclose(line.get_xydata(), [[z, 2], [z, -2]])
                   for line in ax.lines if len(line.get_xdata()) == 2)

def test_grin():
    syst = build_system(
        optElement.grin(thickness=4, curvature=0.2, clearSemDia=2, n0=1.52, n2=-1.5E-2, n4=1.2E-4),
        optElement.standard(thickness=3, curvature=-0.2, material=1, clearSemDia=2))
    check_arcs(draw(syst, 'grin'), syst)

def test_paraxial():
    syst = build_system(optElement.paraxial(thickness=3, focalLength=10, clearSemDia=2))
    ax = draw(syst, 'paraxial')
    assert len(get_patches(ax, FancyArrowPatch)) == 1
    assert not get_patches(ax, Arc)

def check_aspheric(K, title):
    front = optElement.aspheric(thickness=4, curvature=0.3,  material=1.5, clearSemDia=2, K=K)
    back  = optElement.aspheric(thickness=3, curvature=-0.3, material=1,   clearSemDia=2, K=K)
    syst = build_system(front, back)
    ax = draw(syst, 'aspheric, {} (K={})'.format(title, K))
    assert not get_patches(ax, Arc)
    check_conic(ax, vertices(syst)[1], front)
    check_conic(ax, vertices(syst)[2], back)

def test_aspheric_hyperbola():
    check_aspheric(-4, 'hyperbola')

def test_aspheric_parabola():
    check_aspheric(-1, 'parabola')

def test_aspheric_prolate_ellipse():
    check_aspheric(-0.5, 'prolate ellipse')

def test_aspheric_sphere():
    check_aspheric(0, 'sphere')

def test_aspheric_oblate_ellipse():
    check_aspheric(1, 'oblate ellipse')


#%% Optical system and optical design
def test_system():
    syst = example_system()
    syst.plot()                     # OpSysData.plot does not return the axes
    ax = plt.gca()
    ax.set_title('OpSysData.plot')
    check_arcs(ax, syst)

def test_inverted_system():
    syst = example_system()
    syst.invert_surface_order(1, 5)
    assert np.allclose([s.curvature for s in syst.surfaceData[1:6]], [0.3, 0.2, 0.2, -0.2, 0])
    check_arcs(draw(syst, 'Inverted system'), syst)

def test_design():
    syst = example_system()
    syst.invert_surface_order(1, 5)
    design = OpDesign(PointSource([0, 0.5, 0], 635), syst, aprRad=1.5, aprInd=2)
    fig, ax = design.plot()
    ax.set_title('OpDesign.plot')
    check_arcs(ax, syst)
    # Aperture stop: two thick lines starting at the aperture radius
    stop = [line.get_xydata()[0] for line in ax.lines
            if line.get_color() == 'black' and line.get_linewidth() == 2.0]
    assert np.allclose(stop, [[vertices(syst)[2], 1.5], [vertices(syst)[2], -1.5]])
    # Ray traces: source rays in blue, design rays in green
    assert {'b', 'g'} <= {line.get_color() for line in ax.lines}


if __name__ == "__main__":
    for name, function in list(globals().items()):
        if name.startswith('test_'):
            function()
            print(name, 'ok')
    plt.show()
