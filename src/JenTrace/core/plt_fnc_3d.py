# -*- coding: utf-8 -*-
"""
3D visualization of optical systems and ray traces with VTK.
It follows the structure and the drawing rules of plt_fnc (2D).
function:   -plot_system_3d
            -plot_rayTrace_3d
            -make_window_3d
            -show_3d
"""
import math
from types import SimpleNamespace

import numpy
import vtk
from matplotlib.colors import to_rgb
from vtk.util.numpy_support import numpy_to_vtk

from JenTrace.core.plt_fnc import conic_profile, mechanical_SemDia
from JenTrace.core.ray_trc import Prop, grinTrace

#Colors in matplotlib format, as in plt_fnc
COLORS = {'surface' : 'lightskyblue',
          'edge'    : 'steelblue',
          'paraxial': 'mediumseagreen',
          'plane'   : 'silver',          #object and image
          'stop'    : 'black',
          'rim'     : 'dimgray',
          'axis'    : 'gray',
          'grin'    : 'red'}             #rays inside a grin

RESOLUTION = 96     #number of divisions around the optical axis

def add_actor(renderer, polyData, color, opacity=1.0, lineWidth=1.0):
    mapper = vtk.vtkPolyDataMapper()
    mapper.SetInputData(polyData)
    mapper.ScalarVisibilityOff()
    actor = vtk.vtkActor()
    actor.SetMapper(mapper)
    actor.GetProperty().SetColor(to_rgb(color))
    actor.GetProperty().SetOpacity(opacity)
    actor.GetProperty().SetLineWidth(lineWidth)
    renderer.AddActor(actor)
    return actor

def make_lines(lines):
    '''
    vtkPolyData with one polyline for each array of points (x,y,z) in lines
    '''
    points = vtk.vtkPoints()
    cells  = vtk.vtkCellArray()
    if len(lines) > 0:
        points.SetData(numpy_to_vtk(numpy.concatenate(lines).astype(float), deep=True))
    first = 0
    for line in lines:
        cells.InsertNextCell(len(line))
        for idx in range(first, first+len(line)):
            cells.InsertCellPoint(idx)
        first += len(line)
    polyData = vtk.vtkPolyData()
    polyData.SetPoints(points)
    polyData.SetLines(cells)
    return polyData

def revolve(z, r):
    '''
    Surface of revolution: rotates the profile (z,r) around the optical axis
    '''
    z = numpy.asarray(z, dtype=float)
    r = numpy.asarray(r, dtype=float)
    profile = make_lines([numpy.column_stack((r, numpy.zeros_like(r), z))])
    rotation = vtk.vtkRotationalExtrusionFilter()
    rotation.SetInputData(profile)
    rotation.SetResolution(RESOLUTION)
    rotation.CappingOff()
    normals = vtk.vtkPolyDataNormals()
    normals.SetInputConnection(rotation.GetOutputPort())
    normals.Update()
    return normals.GetOutput()

def surface_profile(surface, noPoints=81):
    '''
    Profile (sag, r) of a surface from the vertex (r=0) to the edge.
    Without conic constant the surface is a sphere (K=0) and without curvature a plane.
    '''
    conic = SimpleNamespace(curvature   = surface.curvature or 0
                            ,K          = getattr(surface,'K',0)
                            ,clearSemDia= surface.clearSemDia)
    sag, r = conic_profile(conic, noPoints)
    half = noPoints//2
    sag, r = sag[half:], r[half:]
    r[0] = 0
    return sag, r

def make_circle(z, r):
    angle = numpy.linspace(0, 2*math.pi, RESOLUTION+1)
    return numpy.column_stack((r*numpy.cos(angle), r*numpy.sin(angle), numpy.full_like(angle,z)))

def new_renderer():
    renderer = vtk.vtkRenderer()
    renderer.SetBackground(1,1,1)
    #Correct order of the transparent surfaces
    renderer.UseDepthPeelingOn()
    renderer.SetMaximumNumberOfPeels(20)
    renderer.UseFXAAOn()
    #Same orientation as the 2D plot (z to the right, y up), slightly turned
    camera = renderer.GetActiveCamera()
    camera.SetFocalPoint(0,0,0)
    camera.SetPosition(-1,0,0)
    camera.SetViewUp(0,1,0)
    camera.Azimuth(-35)
    camera.Elevation(20)
    return renderer

def plot_system_3d(optObj, renderer=None):
    '''
    plot_system_3d accepts either OpSysData or OpDesign
    
    The system is added to the renderer (vtkRenderer). If it is not given, a new one 
    is created. Returns the renderer, see show_3d to open it in a window.
    '''
    # Check optObj type
    if optObj.__class__.__name__=='OpSysData':
        optSystem = optObj
        apIndex   = -1
    elif optObj.__class__.__name__=='OpDesign':
        optSystem = optObj.optSys
        apRadius  = optObj.aprRad
        apIndex   = optObj.aprInd
    else:
        raise TypeError ('plot_system_3d accepts either OpSysData or OpDesign')
    
    if renderer is None:
        renderer = new_renderer()
    assert isinstance(renderer, vtk.vtkRenderer),'Invalid [renderer] instance'
    
    surfaceData = optSystem.surfaceData
    surf_len    = len(surfaceData)
    
    #list the Z coordinates
    z0=[0]
    for surface in surfaceData[:-1]:
        z0.append(z0[-1] + surface.thickness)
    
    # Optical axis line
    add_actor(renderer, make_lines([numpy.array([[0,0,z0[0]],[0,0,z0[-1]]])]), COLORS['axis'])
    
    rims = []
    for idx, surface in enumerate(surfaceData):
        if idx == 0 or idx == (surf_len-1):
            color, opacity = COLORS['plane'], 0.25
        elif surface.__class__.__name__=="paraxial":
            color, opacity = COLORS['paraxial'], 0.35
        else:
            color, opacity = COLORS['surface'], 0.35
        
        sag, r = surface_profile(surface)
        add_actor(renderer, revolve(z0[idx]+sag, r), color, opacity)
        rims.append(make_circle(z0[idx]+sag[-1], r[-1]))
        
        # Edge of the lens, with the same shape as in the 2D plot
        if surface.material!=1.0 and idx < (surf_len-1):
            [za,ra]=mechanical_SemDia(z0[idx],surface)
            [zb,rb]=mechanical_SemDia(z0[idx+1],surfaceData[idx+1])
            if ra>rb:
                edge = revolve([za,zb,zb],[ra,ra,rb])
            else:
                edge = revolve([za,za,zb],[ra,rb,rb])
            add_actor(renderer, edge, COLORS['edge'], 0.25)
    
    add_actor(renderer, make_lines(rims), COLORS['rim'], lineWidth=1.5)
    
    # Plot aperture stop: ring on the reference plane of the surface
    HIGH=1.5
    if apIndex != -1:
        add_actor(renderer, revolve([z0[apIndex],z0[apIndex]],[apRadius,apRadius*HIGH])
                  ,COLORS['stop'], 0.8)
    
    renderer.ResetCamera()
    return renderer

def plot_rayTrace_3d(rayTrace, renderer, color='b'):
    '''
    Adds the rays to the renderer. The rays which do not meet a surface (nan) are 
    drawn until the last valid position.
    '''
    #Check instances
    assert isinstance(rayTrace, numpy.ndarray)   ,'Invalid rayTrace' 
    assert isinstance(renderer, vtk.vtkRenderer) ,'Invalid [renderer] instance'
    
    lines, grinLines = [], []
    for q in range(rayTrace.shape[0]):
        #list the Z coordinates
        z0 = numpy.concatenate(([0], numpy.cumsum(rayTrace[q,Prop.d,:-1])))
        points = numpy.column_stack((rayTrace[q,Prop.X], rayTrace[q,Prop.Y], z0+rayTrace[q,Prop.Z]))
        
        for w in range(1,rayTrace.shape[2]):
            if not numpy.isfinite(points[w-1:w+1]).all():
                break
            if rayTrace[q,Prop.surfType,w-1]==3:
                xGrin,yGrin,zGrin = grinTrace (rayTrace,q,w)
                #zGrin is relative to the vertex of the surface w
                grinLines.append(numpy.column_stack((xGrin, yGrin, z0[w]+zGrin)))
            else:
                lines.append(points[w-1:w+1])
    
    if lines:
        add_actor(renderer, make_lines(lines), color, lineWidth=1.5)
    if grinLines:
        add_actor(renderer, make_lines(grinLines), COLORS['grin'], lineWidth=1.5)
    
    renderer.ResetCamera()
    return renderer

def make_window_3d(*renderers, size=(1200,800), title='JenTrace 3D'):
    '''
    vtkRenderWindow with one or more renderers, distributed in a grid
    '''
    assert len(renderers) > 0, 'At least one renderer is needed'
    window = vtk.vtkRenderWindow()
    window.SetSize(*size)
    window.SetWindowName(title)
    #Needed by the depth peeling
    window.SetAlphaBitPlanes(1)
    window.SetMultiSamples(0)
    
    cols = math.ceil(math.sqrt(len(renderers)))
    rows = math.ceil(len(renderers)/cols)
    for idx, renderer in enumerate(renderers):
        row, col = divmod(idx, cols)
        renderer.SetViewport(col/cols, 1-(row+1)/rows, (col+1)/cols, 1-row/rows)
        window.AddRenderer(renderer)
        renderer.ResetCamera()
    #White background in the empty cells of the grid
    for idx in range(len(renderers), rows*cols):
        row, col = divmod(idx, cols)
        empty = vtk.vtkRenderer()
        empty.SetBackground(1,1,1)
        empty.SetViewport(col/cols, 1-(row+1)/rows, (col+1)/cols, 1-row/rows)
        window.AddRenderer(empty)
    return window

def show_3d(*renderers, size=(1200,800), title='JenTrace 3D'):
    '''
    Opens an interactive window and waits until it is closed.
    Left button: rotate, middle button: move, wheel: zoom, r: reset, q: close
    '''
    window = make_window_3d(*renderers, size=size, title=title)
    interactor = vtk.vtkRenderWindowInteractor()
    interactor.SetRenderWindow(window)
    interactor.SetInteractorStyle(vtk.vtkInteractorStyleTrackballCamera())
    
    #Orientation of the axes x,y,z
    marker = vtk.vtkOrientationMarkerWidget()
    marker.SetOrientationMarker(vtk.vtkAxesActor())
    marker.SetInteractor(interactor)
    marker.SetDefaultRenderer(renderers[0])
    marker.SetViewport(0, 0, 0.15, 0.2)
    marker.EnabledOn()
    marker.InteractiveOff()
    
    window.Render()
    interactor.Start()
    
    marker.EnabledOff()
    window.Finalize()
