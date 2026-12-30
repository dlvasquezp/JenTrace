# -*- coding: utf-8 -*-
"""
Tests of the 3D plot, one per case.

Run as a script to see the figures:   python tests/core/plt_fnc_3d_test.py
Run with pytest to check the values:  python -m pytest tests/core/plt_fnc_3d_test.py
"""
import numpy as np
import pytest
vtk = pytest.importorskip("vtk") if __name__ != "__main__" else __import__("vtk")
from matplotlib.colors import to_rgb
from vtk.util.numpy_support import vtk_to_numpy

import JenTrace.core.opt_sfc as optElement
from JenTrace.core.opt_dsg import OpDesign
from JenTrace.core.opt_sys import OpSysData
from JenTrace.core.plt_fnc_3d import (COLORS, make_window_3d, plot_rayTrace_3d,
                                      plot_system_3d, show_3d)
from JenTrace.core.ray_src import PointSource
from JenTrace.core.ray_trc import Prop, trace


#%% Auxiliary functions
def build_system(*surfaces):
    syst = OpSysData()
    for surface in surfaces:
        syst.add_surface(surface)
    # Smaller object and image planes, to see the lenses better
    syst.surfaceData[0].clearSemDia = syst.surfaceData[-1].clearSemDia = 3
    return syst

def vertices(syst):
    """Z position of each surface, starting with the object at 0"""
    return np.cumsum([0] + [s.thickness for s in syst.surfaceData[:-1]])

def get_points(renderer, color):
    """Points (x,y,z) of each actor with the given color, in drawing order"""
    actors = [a for a in renderer.GetActors() if np.allclose(a.GetProperty().GetColor(), to_rgb(color))]
    return [vtk_to_numpy(a.GetMapper().GetInput().GetPoints().GetData()) for a in actors]

def check_surface(points, z, surface):
    """The points fulfill r**2 - 2*R*z + (1+K)*z**2 = 0, all around up to clearSemDia"""
    r2, sag = points[:, 0]**2 + points[:, 1]**2, points[:, 2] - z
    if surface.curvature:
        K = getattr(surface, 'K', 0)
        assert np.allclose(r2 - 2*sag/surface.curvature + (1+K)*sag**2, 0, atol=1e-4)
    else:
        assert np.allclose(sag, 0, atol=1e-5)
    h = surface.clearSemDia
    assert np.allclose(points[:, :2].max(axis=0),  h, rtol=1e-2)
    assert np.allclose(points[:, :2].min(axis=0), -h, rtol=1e-2)

def check_system(renderer, syst):
    lenses = [(z, s) for z, s in zip(vertices(syst), syst.surfaceData)][1:-1]
    drawn = get_points(renderer, COLORS['surface'])
    assert len(drawn) == len(lenses)
    for points, (z, surface) in zip(drawn, lenses):
        check_surface(points, z, surface)

def lens(kind, curvature, **args):
    """Biconvex lens (or plate if curvature is 0)"""
    return build_system(kind(thickness=4, curvature=curvature,  material=1.5, clearSemDia=2, **args),
                        kind(thickness=6, curvature=-curvature, material=1,   clearSemDia=2, **args))

def example_system():
    return build_system(
        optElement.standard(thickness=2, curvature=0.2,  material=1.5, clearSemDia=2),
        optElement.standard(thickness=1, curvature=-0.2, material=1,   clearSemDia=3),
        optElement.standard(thickness=4, curvature=-0.2, material=1.1, clearSemDia=2),
        optElement.standard(thickness=6, curvature=-0.3, material=1,   clearSemDia=2))


#%% Types of surface
def case_standard():
    syst = lens(optElement.standard, 0.2)
    renderer = plot_system_3d(syst)
    check_system(renderer, syst)
    return renderer

def case_standard_flat():
    syst = lens(optElement.standard, 0)
    renderer = plot_system_3d(syst)
    check_system(renderer, syst)
    return renderer

def case_grin():
    # Values used by ray_trc.grinTrace, so the drawn rays are the traced ones
    syst = build_system(
        optElement.grin(thickness=6, curvature=0.1, clearSemDia=2,
                        n0=1.52392, n2=-1.53691E-2, n4=1.2562E-4),
        optElement.standard(thickness=6, curvature=-0.1, material=1, clearSemDia=2))
    renderer = plot_system_3d(syst)
    check_system(renderer, syst)
    rays = [{'XYZ': [x, y, 0], 'LMN': [0, 0, 1], 'wvln': 0.67}
            for x, y in [(1, 0.5), (-1, 0.5), (0.5, -1)]]
    rayTrace = trace(rays, syst.surfaceData)
    plot_rayTrace_3d(rayTrace, renderer, color='b')
    # The path inside the grin joins the positions of the ray in both surfaces
    (grin,), z = get_points(renderer, COLORS['grin']), vertices(syst)
    for ray in rayTrace:
        for w in (1, 2):
            position = [ray[Prop.X, w], ray[Prop.Y, w], z[w] + ray[Prop.Z, w]]
            assert np.linalg.norm(grin - position, axis=1).min() < 1e-4
    return renderer

def case_paraxial():
    surface = optElement.paraxial(thickness=6, focalLength=10, clearSemDia=2)
    syst = build_system(surface)
    renderer = plot_system_3d(syst)
    (points,) = get_points(renderer, COLORS['paraxial'])
    check_surface(points, vertices(syst)[1], surface)
    return renderer

def case_aspheric(K):
    syst = lens(optElement.aspheric, 0.3, K=K)
    renderer = plot_system_3d(syst)
    check_system(renderer, syst)
    return renderer


#%% Optical system and optical design
def case_system():
    syst = example_system()
    renderer = plot_system_3d(syst)
    check_system(renderer, syst)
    assert len(get_points(renderer, COLORS['edge'])) == 2     # two lenses
    assert not get_points(renderer, COLORS['stop'])
    return renderer

def case_design():
    syst = example_system()
    design = OpDesign(PointSource([0, 0.5, 0], 635), syst, aprRad=1.5, aprInd=2)
    renderer = plot_system_3d(design)
    plot_rayTrace_3d(design.raySrcTrace, renderer, color='b')
    plot_rayTrace_3d(design.dsgPtoTrace, renderer, color='g')
    check_system(renderer, syst)
    # Aperture stop: ring between the aperture radius and 1.5 times this value
    (stop,) = get_points(renderer, COLORS['stop'])
    r = np.hypot(stop[:, 0], stop[:, 1])
    assert np.allclose([r.min(), r.max()], [1.5, 2.25])
    assert np.allclose(stop[:, 2], vertices(syst)[2])
    # The rays start in the source
    (rays,) = get_points(renderer, 'b')
    assert np.allclose(rays[0], [0, 0.5, 0])
    assert len(get_points(renderer, 'g')) == 1
    return renderer


CASES = {
    'standard'                 : case_standard,
    'standard, flat'           : case_standard_flat,
    'grin'                     : case_grin,
    'paraxial'                 : case_paraxial,
    'aspheric, hyperbola K=-4' : lambda: case_aspheric(-4),
    'aspheric, parabola K=-1'  : lambda: case_aspheric(-1),
    'aspheric, ellipse K=-0.5' : lambda: case_aspheric(-0.5),
    'aspheric, sphere K=0'     : lambda: case_aspheric(0),
    'aspheric, ellipse K=1'    : lambda: case_aspheric(1),
    'OpSysData'                : case_system,
    'OpDesign with rays'       : case_design,
}

@pytest.mark.parametrize('name', CASES)
def test_case(name):
    CASES[name]()


#%% Special situations
def test_aspheric_larger_than_conic():
    surface = optElement.aspheric(thickness=6, curvature=0.5, clearSemDia=5, K=3)
    (points,) = get_points(plot_system_3d(build_system(surface)), COLORS['surface'])
    assert np.isfinite(points).all()
    assert np.isclose(points[:, 0].max(), 1)     # R/sqrt(1+K)

def test_missed_rays_are_not_drawn():
    syst = lens(optElement.standard, 0.4)        # radius 2.5
    rays = [{'XYZ': [0, y, 0], 'LMN': [0, 0, 1], 'wvln': 635} for y in (0.5, 4)]
    rayTrace = trace(rays, syst.surfaceData)
    assert np.isnan(rayTrace[1, Prop.Y, 1])
    renderer = plot_rayTrace_3d(rayTrace, plot_system_3d(syst))
    (points,) = get_points(renderer, 'b')
    assert np.isfinite(points).all()
    assert points[:, 1].max() < 1

def test_invalid_arguments():
    with pytest.raises(TypeError):
        plot_system_3d('system')
    with pytest.raises(AssertionError):
        plot_system_3d(OpSysData(), renderer='renderer')

def test_window_is_rendered():
    window = make_window_3d(case_standard(), case_paraxial(), size=(200, 100))
    window.SetOffScreenRendering(1)
    window.Render()
    image = vtk.vtkWindowToImageFilter()
    image.SetInput(window)
    image.Update()
    pixels = vtk_to_numpy(image.GetOutput().GetPointData().GetScalars())
    assert len(np.unique(pixels, axis=0)) > 10   # not an empty image
    window.Finalize()


if __name__ == "__main__":
    renderers = []
    for name, case in CASES.items():
        renderer = case()
        title = vtk.vtkTextActor()
        title.SetInput(name)
        title.SetPosition(10, 10)
        title.GetTextProperty().SetColor(0, 0, 0)
        title.GetTextProperty().SetFontSize(16)
        renderer.AddViewProp(title)
        renderers.append(renderer)
        print(name, 'ok')
    show_3d(*renderers, size=(1600, 1000))
