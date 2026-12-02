# script-version: 2.1
"""Resident geometry and explicit small-host wall charts in ParaView sessions."""
import ctypes
import io
import json
from math import isfinite
import os
from pathlib import Path
import sys
from time import perf_counter

from PIL import Image
from paraview import catalyst, servermanager
from paraview import simple as pv
from paraview.modules.vtkRemotingViews import vtkPVProcessWindow
from vtkmodules.vtkCommonCore import vtkIntArray, vtkDoubleArray,vtkTypeInt64Array
from vtkmodules.vtkCommonDataModel import vtkDataObject, vtkPolyData
from vtkmodules.vtkCommonDataModel import vtkPlane
from vtkmodules.vtkFiltersSources import vtkPlaneSource
from vtkmodules.vtkIOImage import vtkJPEGWriter
from vtkmodules.vtkParallelCore import vtkCommunicator, vtkMultiProcessController
from vtkmodules.vtkRenderingCore import vtkActor
from vtkmodules.vtkRenderingOpenGL2 import vtkOpenGLPolyDataMapper
from vtkmodules.util.numpy_support import vtk_to_numpy

sys.path.insert(0, str(Path(catalyst.get_script_filename()).resolve().parent))
from egl_identity import EGL, gl_context_information
from image_publication import publish_pair, eps_output_enabled, RECOVERABLE_ERRNOS
import product_dispatch as dispatch
from streamline_preview import seed_projection, retain_display_resources
from sbli_products import PLANE_TITLES, WALL_COLUMNS

arguments = catalyst.get_args()
if len(arguments) not in (4, 5) or (arguments[3] not in (
        'standard-device', 'direct-device') and not (arguments[2]=='runtime_catalog' and arguments[3]=='compatible')):
    raise RuntimeError('Strict rendering requires an explicit resident pipeline')
output = Path(arguments[0])
expected_device, profile, pipeline = arguments[1:4]
runtime_handler = None
if profile == 'runtime_catalog':
    from runtime_products import RuntimeProducts
    runtime_handler = RuntimeProducts()
write_eps = eps_output_enabled()
preview_payload = json.loads(arguments[4]) if len(arguments) == 5 else {}
streamline_views = preview_payload.get('candidates', [])
preview_source = preview_payload.get('source')
product_names = {
    'all': ('q_surface', 'velocity_slice', 'instantaneous_streamlines', 'crossing_streamlines'),
    'q_surface': ('q_surface',),
    'velocity_slice': ('velocity_slice',),
    'streamlines': ('instantaneous_streamlines', 'crossing_streamlines'),
    'q_streamlines': ('q_surface', 'instantaneous_streamlines', 'crossing_streamlines'),
    'tgv256_demo': ('q_surface', 'instantaneous_streamlines'),
    'curve_demo': ('q_surface', 'instantaneous_streamlines'),
    'boundary_layer': ('q_surface', 'velocity_slice', 'instantaneous_streamlines'),
    'sbli_diagnostics': ('q_surface', 'velocity_slice', 'instantaneous_streamlines'),
    'sbli_2d': tuple(PLANE_TITLES)+tuple(WALL_COLUMNS),
    'm12_diagnostics': ('q_surface', 'velocity_slice', 'instantaneous_streamlines'),
    'channel_walls': ('wall_pressure', 'wall_shear_x', 'wall_heat_into_gas'),
    'curve_walls': ('wall_pressure', 'wall_shear_x', 'wall_heat_into_gas'),
    'air5_walls': ('pressure', 'temperature', 'vibrational_temperature', 'Y_N2', 'Y_O2',
                   'Y_N', 'Y_O', 'Y_NO', 'wall_shear_x', 'wall_heat_into_gas'),
    'physical_plane': ('velocity_slice',),
    'runtime_catalog': ('runtime_product',),
}.get(profile)
if product_names is None:
    raise RuntimeError('Unsupported bounded resident product profile')
if not output.is_dir() or (pipeline!='compatible' and os.environ.get('ASTR_VTK_STRICT_DEVICE_ACCESS') != '1'):
    raise RuntimeError('Missing output directory or strict device access guard')
options = catalyst.Options()
options.GlobalTrigger = 'TimeStep'
options.EnableCatalystLive = 0
pv._DisableFirstRenderCameraReset()
controller = vtkMultiProcessController.GetGlobalController()
rank = controller.GetLocalProcessId()
sources = {name: pv.TrivialProducer(registrationName=name) for name in (('runtime_product',) if runtime_handler else (
    'q_surface', 'velocity_slice', 'instantaneous_streamlines', 'crossing_streamlines',
    'mean_reynolds_streamlines', 'mean_favre_streamlines',
    'wall_pressure', 'wall_shear_x', 'wall_heat_into_gas', 'pressure', 'temperature',
    'vibrational_temperature', 'Y_N2', 'Y_O2', 'Y_N', 'Y_O', 'Y_NO', 'temperature_slice',
    'spanwise_slice', 'spanwise_slice_weak'))}
if profile=='sbli_2d':
    sources.update({name:pv.TrivialProducer(registrationName=name) for name in product_names if name not in sources})
wall_profile = profile in ('channel_walls', 'curve_walls', 'air5_walls')
if wall_profile:
    sources.update({('mean_'+name): pv.TrivialProducer(registrationName='mean_'+name) for name in product_names})
render_objects = {}
frames = []
pending_frame = None
image_size = [1280, 960] if profile in ('tgv256_demo','curve_demo') else [800, 600]
color_range = [0., 1.] if profile in ('tgv256_demo','curve_demo') else [-1., 1.]
if profile == 'boundary_layer':
    image_size, color_range = [1536, 384], [0., 1.1]
if profile in ('sbli_diagnostics','sbli_2d'):
    image_size, color_range = [2560, 640], [0., 1.1]
if profile=='sbli_2d':
    image_size=[3840,960]
timing = os.environ.get('ASTR_INSITU_TIMING', '') in ('1', 't', 'T', 'true', 'TRUE', 'on', 'ON')


def collective_error(message):
    local, total = vtkIntArray(), vtkIntArray()
    local.InsertNextValue(int(bool(message)))
    total.SetNumberOfTuples(1)
    controller.AllReduce(local, total, vtkCommunicator.MAX_OP)
    if total.GetValue(0):
        # Check CUDA health and classify only after every rank has left the stage.
        dispatch.collective_failure(controller, message or 'Strict device rendering failed on another rank')


def verify_device_binding(window):
    if window.GetClassName() != 'vtkEGLRenderWindow':
        raise RuntimeError('Strict device rendering requires an EGL hardware window')
    if expected_device.startswith('pci:'):
        check = ctypes.CDLL(None).astr_insitu_dcu_validate_egl_binding
        check.argtypes = [ctypes.c_char_p, ctypes.POINTER(ctypes.c_char), ctypes.c_int]
        check.restype = ctypes.c_int
        message = ctypes.create_string_buffer(256)
        if check(expected_device[4:].encode(), message, len(message)):
            raise RuntimeError(message.value.decode())
        return {'egl_pci': expected_device[4:], **gl_context_information(window)}
    if EGL().current_uuid() != expected_device:
        raise RuntimeError('Actual CUDA/EGL identity mismatch')
    return {'egl_uuid': expected_device}


def local_piece(data):
    if data.IsA('vtkDataSet'):
        return data
    iterator = data.NewIterator()
    iterator.InitTraversal()
    pieces = []
    while not iterator.IsDoneWithTraversal():
        piece = iterator.GetCurrentDataObject()
        if piece is not None and piece.IsA('vtkDataSet'):
            pieces.append(piece)
        iterator.GoToNextItem()
    if len(pieces) != 1:
        raise RuntimeError('Strict entry requires one local homogeneous product, without merging')
    return pieces[0]


def metadata(piece, name):
    array = piece.GetFieldData().GetArray(name)
    if array is None or array.GetNumberOfTuples() != 1:
        raise RuntimeError('Missing bounded frame metadata: ' + name)
    return array.GetTuple1(0)


def is_two_dimensional_product(name, profile, bounds):
    if 'slice' in name or profile == 'physical_plane':
        return True
    return profile.endswith('_walls') and bounds is not None and any(bounds[2*d] == bounds[2*d+1] for d in range(3))


def update_geometry(name, piece):
    item = render_objects.setdefault(name, {})
    points = int(metadata(piece, 'device_points'))
    cells = int(metadata(piece, 'device_cells'))
    arity = int(metadata(piece, 'device_arity'))
    if arity not in (2, 3):
        raise RuntimeError('Unsupported resident product cell arity')
    if pipeline in ('standard-device','compatible'):
        poly = vtkPolyData()
        poly.SetPoints(piece.GetPoints())
        if arity == 3:
            poly.SetPolys(piece.GetCells())
        else:
            poly.SetLines(piece.GetCells())
        poly.GetPointData().ShallowCopy(piece.GetPointData())
        poly.GetInformation().Set(vtkDataObject.BOUNDING_BOX(),
            [metadata(piece, 'bound' + str(d)) for d in range(6)], 6)
        if poly.GetNumberOfPoints() != points or poly.GetNumberOfCells() != cells:
            raise RuntimeError('Device array extent differs from bounded metadata')
        if not item:
            mapper = vtkOpenGLPolyDataMapper()
            if pipeline=='compatible':
                mapper.ScalarVisibilityOn()
                mapper.SetScalarModeToUsePointFieldData()
                mapper.SelectColorArray('quantity')
                mapper.SetColorModeToMapScalars()
                mapper.UseLookupTableScalarRangeOn()
            else:
                mapper.ScalarVisibilityOff()
            actor = vtkActor()
            actor.SetMapper(mapper)
            item.update(actor=actor, mapper=mapper)
        item['mapper'].SetInputData(poly)
        item['poly'] = poly
    elif not item:
        bridge = ctypes.CDLL(None)
        bridge.astr_insitu_resident_actor.argtypes = [ctypes.c_char_p]
        bridge.astr_insitu_resident_actor.restype = ctypes.c_size_t
        address = bridge.astr_insitu_resident_actor(name.encode())
        if not address:
            raise RuntimeError('Missing registered direct device actor')
        actor = vtkActor(f'_{address:016x}_p_vtkActor')
        item.update(actor=actor, mapper=actor.GetMapper())
    if 'view' not in item:
        if runtime_handler is not None:
            runtime_handler.setup_view(name, item, piece, globals())
        elif dispatch.enabled(name, 'image'):
            setup_view(name, item, piece)
    if profile in ('boundary_layer','sbli_diagnostics','sbli_2d'):
        item['local_bounds'] = [metadata(piece, 'bound'+str(d)) for d in range(6)] if points else None
    if profile=='sbli_2d':
        item['actual_range']=[metadata(piece,'actual_min'),metadata(piece,'actual_max')]
    if runtime_handler is not None:
        if points:
            item['actual_range']=[metadata(piece,'actual_min'),metadata(piece,'actual_max')]
        else:
            item.pop('actual_range',None)
    if profile == 'm12_diagnostics':
        item['local_bounds'] = [metadata(piece, 'bound'+str(d)) for d in range(6)] if points else None
        if name in ('velocity_slice', 'temperature_slice', 'spanwise_slice', 'spanwise_slice_weak'):
            item['actual_ranges'] = [[metadata(piece, f'range{w}_min'), metadata(piece, f'range{w}_max')]
                                     for w in range(1 if name.startswith('spanwise_slice') else 4)]
        if name.startswith('spanwise_slice'):
            item['weak_half_range'] = metadata(piece, 'weak_half_range')
        if name == 'spanwise_slice_weak':
            selected = [metadata(piece, 'color_min'), metadata(piece, 'color_max')]
            item['lut'].RescaleTransferFunction(*selected)
            item['legend'].CustomLabels = [selected[0]+(selected[1]-selected[0])*i/4 for i in range(5)]
            item['color_range'] = selected
            item['shared_device_geometry'] = bool(metadata(piece, 'shared_device_geometry'))
    if runtime_handler is None:
        item['coordinate_actual_bounds']=None
        if not streamline_views and not item['coordinate_window_fixed']:
            item['coordinate_actual_bounds']=global_device_bounds(piece,allow_planar=True,allow_empty=True,minimum_dimensions=0)
    return points, cells


def global_device_bounds(piece, allow_planar=False, allow_empty=False,minimum_dimensions=2,
                         count_name='device_points',bounds_prefix='bound'):
    local, total = vtkDoubleArray(), vtkDoubleArray()
    points = int(metadata(piece, count_name))
    for d in range(6):
        value = metadata(piece, bounds_prefix + str(d)) if points else (float('inf') if d % 2 == 0 else -float('inf'))
        local.InsertNextValue(-value if d % 2 == 0 else value)
    total.SetNumberOfTuples(6)
    controller.AllReduce(local, total, vtkCommunicator.MAX_OP)
    bounds = [(-1. if d % 2 == 0 else 1.) * total.GetValue(d) for d in range(6)]
    from math import isfinite
    if allow_empty and all(bounds[2*d] == float('inf') and bounds[2*d+1] == -float('inf') for d in range(3)):
        return None
    if not all(isfinite(value) for value in bounds) or any(
            bounds[2*d] > bounds[2*d+1] if allow_planar else bounds[2*d] >= bounds[2*d+1] for d in range(3)):
        raise RuntimeError('Invalid globally reduced device wall bounds')
    if allow_planar and sum(bounds[2*d] < bounds[2*d+1] for d in range(3)) < minimum_dimensions:
        raise RuntimeError('Physical slice has no two-dimensional extent')
    return bounds


def setup_view(name, item, piece):
    if profile == 'm12_diagnostics':
        setup_m12_view(name, item, piece)
        return
    field = name.removeprefix('mean_') if wall_profile else name
    if 'streamlines' in name:
        item['actor'].GetProperty().SetLineWidth(2.)
    view = pv.CreateView('RenderView')
    item['view'] = view
    view.ViewSize = image_size
    view.UseColorPaletteForBackground = 0
    view.Background = [1., 1., 1.]
    view.OrientationAxesVisibility = 0
    view.RemoteRenderThreshold = 0.
    view.CameraPosition = [13., 11., 12.]
    view.CameraFocalPoint = [3.141592653589793] * 3
    view.CameraViewUp = [0., 0., 1.]
    view.CameraParallelProjection = 1
    view.CameraParallelScale = 5.
    bounds = [0., 6.283185307179586] * 3
    if profile=='channel_walls':
        # Approved Cartesian fixture bounds; no scan of device geometry.
        from math import pi
        center=[pi,1.,.5*pi]
        length=[2*pi,2.,pi]
        view.CameraPosition=[center[d]+length[d]*[1.2,1.7,1.7][d] for d in range(3)]
        view.CameraFocalPoint=center
        view.CameraViewUp=[0.,1.,0.]
        view.CameraParallelScale=.6*max(length)
        bounds=[0.,2*pi,0.,2.,0.,pi]
    elif profile=='curve_walls':
        # Six metadata scalars were reduced on the GPU, not scanned in VTK.
        bounds=global_device_bounds(piece)
        center=[.5*(bounds[2*d]+bounds[2*d+1]) for d in range(3)]
        length=[bounds[2*d+1]-bounds[2*d] for d in range(3)]
        view.CameraPosition=[center[d]+length[d]*[1.2,1.7,1.7][d] for d in range(3)]
        view.CameraFocalPoint=center
        view.CameraViewUp=[0.,1.,0.]
        view.CameraParallelScale=max(length)
    elif profile=='air5_walls':
        from math import sqrt
        bounds=global_device_bounds(piece, allow_planar=True)
        center=[.5*(bounds[2*d]+bounds[2*d+1]) for d in range(3)]
        length=[bounds[2*d+1]-bounds[2*d] for d in range(3)]
        offset=[.3,1.7,.5]
        view.CameraPosition=[center[d]+max(length)*offset[d] for d in range(3)]
        view.CameraFocalPoint=center
        view.CameraViewUp=[0.,1.,0.]
        magnitude=sqrt(sum(value*value for value in offset))
        forward=[-value/magnitude for value in offset]
        right=[-forward[2],0.,forward[0]]
        magnitude=sqrt(sum(value*value for value in right))
        right=[value/magnitude for value in right]
        up=[right[1]*forward[2]-right[2]*forward[1],
            right[2]*forward[0]-right[0]*forward[2],right[0]*forward[1]-right[1]*forward[0]]
        half_height=.5*sum(abs(up[d])*length[d] for d in range(3))
        half_width=.5*sum(abs(right[d])*length[d] for d in range(3))
        view.CameraParallelScale=max(.6*max(length),1.05*half_height,
            1.05*half_width/(image_size[0]/image_size[1]))
        item['physical_bounds']=bounds
    elif profile in ('sbli_diagnostics','sbli_2d'):
        bounds=[metadata(piece,'domain_bound'+str(d)) for d in range(6)]
        center=[.5*(bounds[2*d]+bounds[2*d+1]) for d in range(3)]
        length=[bounds[2*d+1]-bounds[2*d] for d in range(3)]
        view.CameraPosition=[center[0],center[1],center[2]+2.*max(length)]
        view.CameraFocalPoint=center
        view.CameraViewUp=[0.,1.,0.]
        view.CameraParallelScale=.65*max(length[1],length[0]/(image_size[0]/image_size[1]))
        item['physical_bounds']=bounds
        if name in PLANE_TITLES:
            item['plane']={'origin':[0.,0.,center[2]],'normal':[0.,0.,1.]}
    elif profile=='boundary_layer':
        view.CameraPosition = [550., 375. if name == 'q_surface' else 75., 900.]
        view.CameraFocalPoint = [550., 75., 45.]
        view.CameraViewUp = [0., 1., 0.]
        view.CameraParallelScale = 150.
        bounds = [0., 1100., 0., 150., 0., 90.]
        item['physical_bounds'] = bounds
        if name == 'velocity_slice':
            item['plane'] = {
                'origin': [metadata(piece, 'plane_origin'+str(d)) for d in range(3)],
                'normal': [metadata(piece, 'plane_normal'+str(d)) for d in range(3)]}
    elif profile=='physical_plane':
        from math import sqrt
        plane_origin=[metadata(piece, 'plane_origin'+str(d)) for d in range(3)]
        normal=[metadata(piece, 'plane_normal'+str(d)) for d in range(3)]
        plane_bounds=global_device_bounds(piece, allow_planar=True, allow_empty=True)
        center=plane_origin if plane_bounds is None else [.5*(plane_bounds[2*d]+plane_bounds[2*d+1]) for d in range(3)]
        length=6.283185307179586 if plane_bounds is None else max(plane_bounds[2*d+1]-plane_bounds[2*d] for d in range(3))
        axis=min(range(3), key=lambda d: abs(normal[d]))
        up=[float(d==axis)-normal[axis]*normal[d] for d in range(3)]
        norm=sqrt(sum(value*value for value in up))
        view.CameraPosition=[center[d]+2.*length*normal[d] for d in range(3)]
        view.CameraFocalPoint=center
        view.CameraViewUp=[value/norm for value in up]
        view.CameraParallelScale=.8*length
        if plane_bounds is not None:
            # Camera clipping padding only; never used to classify intersections.
            bounds=[value+(-.05 if d%2==0 else .05)*length for d,value in enumerate(plane_bounds)]
        item['plane']={'origin':plane_origin, 'normal':normal}
    view.UpdateVTKObjects()
    item['actor'].GetProperty().SetLighting(not is_two_dimensional_product(name, profile, bounds))
    client = view.GetClientSideObject()
    client.GetRenderer().AddActor(item['actor'])
    client.SetMaxClipBounds(bounds)
    client.SetLockBounds(True)
    item['coordinate_display_bounds']=list(bounds)
    item['coordinate_planar']=is_two_dimensional_product(name,profile,bounds)
    item['coordinate_window_fixed']=False
    selected_range=color_range
    if profile in ('channel_walls','curve_walls'):
        color=name
        selected_range={'wall_pressure':[0.,12.], 'wall_shear_x':[-.02,.02],
                        'wall_heat_into_gas':[-.2,.2]}[field]
        if profile=='curve_walls':
            selected_range={'wall_pressure':[80.,120.], 'wall_shear_x':[-.2,.2],
                            'wall_heat_into_gas':[0.,15000.]}[field]
    elif profile=='air5_walls':
        color=name
        selected_range=({'pressure':[0.,60000.], 'temperature':[1500.,3500.],
            'vibrational_temperature':[1500.,3500.], 'wall_shear_x':[-1.,1.],
            'wall_heat_into_gas':[-60000.,60000.]}).get(field,[0.,1.])
    elif profile=='sbli_2d':
        color=name
        selected_range=[metadata(piece,'color_min'),metadata(piece,'color_max')]
    elif profile in ('tgv256_demo','curve_demo','boundary_layer','sbli_diagnostics'):
        color = 'speed'
    elif name.startswith('mean_'):
        color = 'mean_u_' + ('reynolds' if name=='mean_reynolds_streamlines' else 'favre')
    else:
        color = 'u'
    lut = pv.GetColorTransferFunction(color)
    lut.AutomaticRescaleRangeMode = 'Never'
    lut.ApplyPreset('Cool to Warm (Extended)', False)
    lut.RescaleTransferFunction(*selected_range)
    legend = pv.GetScalarBar(lut, view)
    legend.Visibility = 1
    legend.Title = {'mean_u_reynolds': 'Reynolds u', 'mean_u_favre': 'Favre u', 'speed': 'Speed'}.get(color, color)
    if profile=='sbli_diagnostics':
        legend.Title='Speed / U_inf'
    elif profile=='sbli_2d':
        legend.Title=PLANE_TITLES[name]
    legend.ComponentTitle = ''
    legend.WindowLocation = 'Upper Right Corner'
    legend.ScalarBarLength = .45
    legend.ScalarBarThickness = 16
    legend.TitleFontSize = 16
    legend.LabelFontSize = 14
    if profile=='sbli_2d':
        legend.TitleFontSize=24
        legend.LabelFontSize=21
        legend.ScalarBarThickness=24
    legend.TitleColor = [0., 0., 0.]
    legend.LabelColor = [0., 0., 0.]
    if profile in ('curve_walls','physical_plane','air5_walls'):
        legend.WindowLocation='Any Location'
        legend.Position=[.8,.5]
        legend.ScalarBarLength=.4
    item.update(view=view, legend=legend, lut=lut, color=color, color_range=selected_range)


def m12_oblique_camera(bounds, size, streamlines=False):
    from math import cos, radians, sin, sqrt
    azimuth, elevation = radians(40.), radians(30. if streamlines else 18.)
    direction = [-cos(elevation)*cos(azimuth), sin(elevation), cos(elevation)*sin(azimuth)]
    right = [direction[2], 0., -direction[0]]
    norm = sqrt(sum(value*value for value in right))
    right = [value/norm for value in right]
    up = [direction[1]*right[2], direction[2]*right[0]-direction[0]*right[2],
          -direction[1]*right[0]]
    center = [.5*(bounds[2*d]+bounds[2*d+1]) for d in range(3)]
    half = [.5*(bounds[2*d+1]-bounds[2*d]) for d in range(3)]
    width = sum(abs(right[d])*half[d] for d in range(3))
    height = sum(abs(up[d])*half[d] for d in range(3))
    scale = 1.25*max(height, width/(size[0]/size[1]))
    # Fit all eight physical corners, with room below for the fixed color bar.
    focal = [center[d]-.12*scale*up[d] for d in range(3)]
    distance = 8.*max(half)
    return dict(position=[focal[d]+distance*direction[d] for d in range(3)],
                focal_point=focal, view_up=[0., 1., 0.], parallel_scale=scale)


def setup_m12_view(name, item, piece, local_window=None):
    enhanced = name == 'spanwise_slice_weak'
    base = 'spanwise_slice' if enhanced else name.split('.')[0]
    planar = base in ('velocity_slice', 'temperature_slice', 'spanwise_slice')
    if base == 'spanwise_slice':
        bounds, size, up = [0., 300., 1., 1., 0., 90.], [5120, 1536], [0., 0., 1.]
    elif planar and local_window is not None:
        bounds, size, up = [100.*local_window, 100.*(local_window+1), 0., 20., 45., 45.], [5120, 1024], [0., 1., 0.]
    elif planar:
        bounds, size, up = [0., 1100., 0., 150., 45., 45.], [4096, 1024], [0., 1., 0.]
    else:
        local = local_window is not None or base == 'instantaneous_streamlines'
        if base == 'instantaneous_streamlines':
            # Keep the y=5 seed layer inside the view, not on its clipping plane.
            bounds = [20., 90., 0., 8., 39., 51.]
        elif local:
            bounds = [20., 90., 0., 5., 20., 70.]
        else:
            bounds = [0., 1100., 0., 150., 0., 90.]
        size, up = ([3840, 2160] if local else [4096, 1024]), [0., 1., 0.]
    center = [.5*(bounds[2*d]+bounds[2*d+1]) for d in range(3)]
    length = [bounds[2*d+1]-bounds[2*d] for d in range(3)]
    view = pv.CreateView('RenderView')
    view.ViewSize = size
    item['view'] = view
    view.UseColorPaletteForBackground = 0
    view.Background = [1., 1., 1.]
    view.OrientationAxesVisibility = int(not planar)
    view.OrientationAxesLabelColor = [0., 0., 0.]
    view.RemoteRenderThreshold = 0.
    view.CameraParallelProjection = 1
    view.CameraFocalPoint = center
    view.CameraViewUp = up
    view.CameraPosition = [center[0], center[1]+(-1800. if base == 'spanwise_slice' else (900. if not planar else 0.)),
                           center[2]+(0. if base == 'spanwise_slice' else (1200. if not planar else 1800.))]
    height = 90. if base == 'spanwise_slice' else length[1]+(length[2] if not planar else 0.)
    view.CameraParallelScale = .62*max(height, length[0]/(size[0]/size[1]))
    if not planar and local:
        camera = m12_oblique_camera(bounds, size, streamlines=base == 'instantaneous_streamlines')
        view.CameraPosition = camera['position']
        view.CameraFocalPoint = camera['focal_point']
        view.CameraViewUp = camera['view_up']
        view.CameraParallelScale = camera['parallel_scale']
    if planar and (local_window is not None or base == 'spanwise_slice'):
        # Leave an annotation strip below the equal-aspect physical window.
        direction = 2 if base == 'spanwise_slice' else 1
        shift = .14*view.CameraParallelScale
        focal, camera = list(view.CameraFocalPoint), list(view.CameraPosition)
        focal[direction] -= shift
        camera[direction] -= shift
        view.CameraFocalPoint, view.CameraPosition = focal, camera
    view.UpdateVTKObjects()
    item['actor'].GetProperty().SetLighting(not planar)
    client = view.GetClientSideObject()
    client.GetRenderer().AddActor(item['actor'])
    if not planar:
        # Four constant reference vertices, not downloaded flow/isosurface data.
        wall = vtkPlaneSource()
        wall.SetOrigin(bounds[0], 0., bounds[4])
        wall.SetPoint1(bounds[0], 0., bounds[5])
        wall.SetPoint2(bounds[1], 0., bounds[4])
        wall.SetXResolution(1)
        wall.SetYResolution(1)
        mapper, actor = vtkOpenGLPolyDataMapper(), vtkActor()
        mapper.SetInputConnection(wall.GetOutputPort())
        actor.SetMapper(mapper)
        actor.GetProperty().SetColor(.94, .94, .94)
        actor.GetProperty().LightingOff()
        actor.GetProperty().EdgeVisibilityOn()
        actor.GetProperty().SetEdgeColor(.55, .55, .55)
        client.GetRenderer().AddActor(actor)
        item['context_actors'] = [actor]
        item['context_sources'] = [wall]
        prop = item['actor'].GetProperty()
        prop.LightingOn()
        prop.SetAmbient(.25)
        prop.SetDiffuse(.75)
        prop.SetSpecular(.15)
        prop.SetSpecularPower(25.)
        item['presentation'] = dict(physical_aspect=True, wall_reference_y=0.,
            orientation_axes=True, display_only_clip=True, oblique=local,
            wall_blowing_x=[20., 60.])
    # Clip only the display. The shared Q extraction and complete-domain
    # trajectories are unchanged, and no host geometry filters are introduced.
    if local_window is not None or base in ('spanwise_slice', 'instantaneous_streamlines'):
        for d in range(3):
            if length[d] == 0.:
                continue
            for side in (0, 1):
                plane = vtkPlane()
                origin, normal = list(center), [0., 0., 0.]
                origin[d] = bounds[2*d+side]
                normal[d] = 1. if side == 0 else -1.
                plane.SetOrigin(*origin)
                plane.SetNormal(*normal)
                item['mapper'].AddClippingPlane(plane)
    clip = [value+(-1. if d % 2 == 0 else 1.) for d, value in enumerate(bounds)]
    client.SetMaxClipBounds(clip)
    client.SetLockBounds(True)
    if planar:
        color = {'velocity_slice': 'u_Uinf', 'temperature_slice': 'T_Tinf', 'spanwise_slice': 'w_Uinf'}[base]
        if enhanced:
            color = 'w_Uinf_weak'
        selected_range = [metadata(piece, 'color_min'), metadata(piece, 'color_max')]
        item['plane'] = {'origin': [metadata(piece, 'plane_origin'+str(d)) for d in range(3)],
                         'normal': [metadata(piece, 'plane_normal'+str(d)) for d in range(3)]}
    else:
        color, selected_range = 'speed', [0., 1.1]
    lut = pv.GetColorTransferFunction(color)
    lut.AutomaticRescaleRangeMode = 'Never'
    lut.ApplyPreset('Cool to Warm (Extended)', False)
    lut.RescaleTransferFunction(*selected_range)
    legend = pv.GetScalarBar(lut, view)
    legend.Visibility = 1
    legend.Title = {'u_Uinf': 'u / U_inf', 'T_Tinf': 'T / T_inf', 'w_Uinf': 'w / U_inf',
                    'w_Uinf_weak': 'w / U_inf (enhanced)', 'speed': 'Speed / U_inf'}[color]
    legend.ComponentTitle = ''
    legend.WindowLocation = 'Any Location'
    legend.Orientation = 'Horizontal'
    legend.Position = [.65, .03]
    legend.ScalarBarLength = .28
    legend.ScalarBarThickness = 24
    legend.TitleFontSize, legend.LabelFontSize = 28, 24
    legend.TitleColor = legend.LabelColor = [0., 0., 0.]
    legend.UseCustomLabels = 1
    legend.CustomLabels = [selected_range[0]+(selected_range[1]-selected_range[0])*i/4 for i in range(5)]
    legend.AddRangeLabels = 0
    legend.AutomaticLabelFormat = 0
    legend.LabelFormat = '{:.2e}' if enhanced else '{:.3g}'
    caption = f'x: {bounds[0]:g}..{bounds[1]:g}   '+\
                    (f'z: {bounds[4]:g}..{bounds[5]:g}   y=1' if base == 'spanwise_slice' else
                     f'y: {bounds[2]:g}..{bounds[3]:g}   z: {bounds[4]:g}..{bounds[5]:g}')
    if not planar:
        caption += '\nWall: y=0; blowing/suction: x=20..60'
    if base == 'instantaneous_streamlines':
        caption += '\nDisplay band contains 32 seed sites at x=54\nAll 256 seeds integrated globally'
    label = pv.Text(Text=caption)
    display = pv.Show(label, view)
    display.WindowLocation = 'Lower Left Corner' if planar else 'Upper Left Corner'
    display.FontSize = 24
    display.Color = [0., 0., 0.]
    if 'streamlines' in base:
        prop.SetLineWidth(3.)
        prop.SetRenderLinesAsTubes(True)
        item['presentation'].update(streamline_style='shader-tubes', line_width_pixels=3.,
                                    trajectory_selection='all; display-window clipping only',
            seed_layers=[.5, 1., 2., 5.], upper_seed_display_margin=3.,
            seed_sites_in_display_band=32)
    item.update(view=view, legend=legend, lut=lut, color=color, color_range=selected_range,
                physical_bounds=bounds, image_size=size, label=label, window=local_window,
                caption=caption, enhanced=enhanced)
    item['coordinate_display_bounds']=list(bounds)
    item['coordinate_planar']=planar
    item['coordinate_window_fixed']=local_window is not None or base in ('spanwise_slice','instantaneous_streamlines')


def capture_image(view, size=None):
    manager = servermanager.ParaViewPipelineController()
    settings = servermanager.misc.SaveScreenshot()
    manager.PreInitializeProxy(settings)
    settings.View = view
    settings.SaveAllViews = 0
    settings.UpdateDefaultsAndVisibilities('frame.jpeg')
    manager.PostInitializeProxy(settings)
    settings.ImageResolution = size or image_size
    settings.UpdateVTKObjects()
    return settings.SMProxy.CaptureImage(), int(settings.Format.Quality), int(settings.Format.Progressive)


def catalyst_execute(info):
    global pending_frame
    if runtime_handler is not None:
        runtime_handler.execute(info, globals())
        return
    started = perf_counter()
    step, time = int(info.timestep), float(info.time)
    sources[product_names[0]].UpdatePipeline(time)
    first = local_piece(sources[product_names[0]].GetClientSideObject().GetOutputDataObject(0))
    if streamline_views:
        render_streamline_candidate(first, step, time)
        retire_resident_inputs()
        return
    complete = bool(metadata(first, 'frame_complete'))

    def group_member(name):
        source = sources[name]
        source.UpdatePipeline(time)
        return bool(metadata(local_piece(source.GetClientSideObject().GetOutputDataObject(0)), 'group_member'))

    names = [name for name in product_names if dispatch.scene_due(name) and group_member(name)]
    if profile == 'm12_diagnostics' and 'velocity_slice' in names:
        names += [name for name in ('temperature_slice', 'spanwise_slice') if dispatch.enabled(name, 'image')]
        sources['spanwise_slice'].UpdatePipeline(time)
        spanwise = local_piece(sources['spanwise_slice'].GetClientSideObject().GetOutputDataObject(0))
        if metadata(spanwise, 'weak_half_range') > 0. and dispatch.enabled('spanwise_slice_weak', 'image'):
            names.append('spanwise_slice_weak')
    statistics = None
    if wall_profile and first.GetFieldData().GetArray('mean_requested') is not None:
        covered = metadata(first, 'mean_covered')
        statistics = {key: metadata(first, key) for key in (
            'statistics_duration', 'statistics_window_start', 'statistics_window_end')}
        duration = statistics['statistics_duration']
        if covered not in (0, 1) or not all(isfinite(value) for value in statistics.values()) or duration < 0. or \
                statistics['statistics_window_end'] <= statistics['statistics_window_start'] or bool(covered) != (duration > 0.):
            raise RuntimeError('Invalid device wall mean window/coverage')
        if covered:
            names += ['mean_'+name for name in product_names if dispatch.enabled('mean_'+name, 'image')]
    if profile in ('all', 'streamlines') and metadata(first, 'mean_covered'):
        if profile=='streamlines':
            statistics = {key: metadata(first, key) for key in (
                'statistics_duration', 'statistics_window_start', 'statistics_window_end')}
            span = statistics['statistics_window_end']-statistics['statistics_window_start']
            duration = statistics['statistics_duration']
            if not all(isfinite(value) for value in statistics.values()) or duration<=0. or span<=0. or \
                    abs(span-duration)>64*sys.float_info.epsilon*max(1.,abs(span),abs(duration)):
                raise RuntimeError('Invalid resident mean streamline coverage')
        names += [name for name in ('mean_reynolds_streamlines', 'mean_favre_streamlines')
                  if dispatch.scene_due(name) and group_member(name)]
    elif profile in ('all', 'streamlines') and dispatch.independent() and complete:
        for name in ('mean_reynolds_streamlines', 'mean_favre_streamlines'):
            if dispatch.scene_due(name):
                dispatch.report_uncovered(name)
    products = {}
    for name in names:
        source = sources[name]
        source.UpdatePipeline(time)
        piece = local_piece(source.GetClientSideObject().GetOutputDataObject(0))
        if profile=='sbli_2d' and name in WALL_COLUMNS:
            points=int(metadata(piece,'curve_points'))
            products[name]=render_sbli_wall_curve(name,{},step,time,points,0)
            dispatch.report(name,'image',products[name]['image'])
            continue
        try:
            points, cells = dispatch.collective_call(controller, lambda: update_geometry(name, piece))
        except dispatch.ProductFailure as exc:
            products[name] = dict(image=dispatch.disable(name, 'image', step, time, exc),
                                  local_points=0, local_cells=0)
            continue
        item = render_objects[name]
        products[name] = render_product(name, item, step, time, points, cells)
        if profile == 'm12_diagnostics' and name in ('q_surface', 'velocity_slice', 'temperature_slice'):
            windows = range(3) if name != 'q_surface' else (0,)
            for window in windows:
                key = name + ('.local' if name == 'q_surface' else f'.x{window*100}_{(window+1)*100}')
                if not dispatch.enabled(key, 'image'):
                    continue
                clone = render_objects.get(key)
                if clone is None:
                    mapper, actor = vtkOpenGLPolyDataMapper(), vtkActor()
                    mapper.ScalarVisibilityOff()
                    actor.SetMapper(mapper)
                    clone = {'mapper': mapper, 'actor': actor}
                    render_objects[key] = clone
                    try:
                        dispatch.collective_call(controller,
                            lambda: setup_m12_view(key, clone, piece, local_window=window))
                    except dispatch.ProductFailure as exc:
                        dispatch.disable(key, 'image', step, time, exc)
                        continue
                clone['mapper'].SetInputData(item['poly'])
                clone['local_bounds'] = item['local_bounds']
                clone['coordinate_actual_bounds']=item['coordinate_actual_bounds']
                if 'actual_ranges' in item:
                    clone['actual_ranges'] = item['actual_ranges']
                products[key] = render_product(key, clone, step, time, points, cells)
        if piece.GetFieldData().GetArray('streamline_seed_count') is not None:
            products[name]['seeding'] = {
                'layout': {0: 'line16', 1: 'tgv-stratified', 2: 'bl-layered64', 3: 'bl-layered256',4:'sbli-layered16'}[
                    int(metadata(piece, 'streamline_seed_layout'))],
                'seeds': int(metadata(piece, 'streamline_seed_count')),
                'direction_trajectories': int(metadata(piece, 'streamline_particle_count'))}
            if profile == 'm12_diagnostics':
                products[name]['termination_counts'] = {reason: int(metadata(piece, 'termination_'+reason))
                    for reason in ('step_budget', 'arc_length', 'domain_exit', 'sub_minimum_remaining')}
                products[name]['integration_step_limit'] = int(metadata(piece, 'streamline_step_limit'))
        if profile == 'm12_diagnostics':
            if name in product_names:
                if name == 'velocity_slice':
                    continue
                dispatch.report(name, 'image', products[name]['image'])
        else:
            dispatch.report(name, 'image', products[name]['image'])
    if profile == 'm12_diagnostics' and 'velocity_slice' in names:
        dispatch.report('velocity_slice', 'image', products['velocity_slice']['image'])
    record = {'step': step, 'time': time, 'processing_backend': 'device',
        'rendering_pipeline': pipeline, 'profile':profile, 'geometry_host_bytes': 0,
        'local_points': products[names[0]]['local_points'] if names else 0,
        'local_cells': products[names[0]]['local_cells'] if names else 0,
        'products': products}
    if profile=='sbli_2d':
        record['wall_curve_host_bytes']=int(metadata(first,'curve_points'))*4*8
    if statistics is not None:
        record['statistics'] = statistics
    adaptive=dispatch.adaptive_receipts(names)
    if adaptive:
        record['adaptive_outputs']=adaptive
    if pending_frame is None:
        pending_frame = record
    else:
        if (pending_frame['step'], pending_frame['time']) != (step, time):
            raise RuntimeError('Unfinished product frame before next completed step')
        pending_frame['products'].update(products)
        if statistics is not None:
            pending_frame['statistics'] = statistics
        if adaptive:
            pending_frame.setdefault('adaptive_outputs', {}).update(adaptive)
    if complete:
        try:
            (output / f'mesh_step{step:08d}_rank{rank}.json').write_text(json.dumps(pending_frame, indent=2))
        except OSError as exc:
            print('ASTR_INSITU_DIAGNOSTIC_WRITE_FAILED ' + str(exc), flush=True)
        frames.append((step, time))
        pending_frame = None
    if timing:
        print('ASTR_INSITU_PIPELINE_TIMING ' + json.dumps({'rank': rank, 'step': step, 'seconds': {
            'python_execute_inclusive': perf_counter()-started}}, sort_keys=True), flush=True)
    retire_resident_inputs()
    for name in list(render_objects):
        if not dispatch.enabled(name, 'image'):
            release_render_product(name)


def retire_resident_inputs():
    # Screenshots are complete. Drop array references without freeing GL capacity.
    for item in render_objects.values():
        if 'mapper' not in item:
            continue
        item['mapper'].GetVBOs().ClearAllDataArrays()
        if pipeline in ('standard-device','compatible'):
            item['mapper'].SetInputData(vtkPolyData())
            item.pop('poly', None)
    bridge = ctypes.CDLL(None)
    bridge.astr_insitu_retire_resident_source.argtypes = [ctypes.c_size_t]
    bridge.astr_insitu_retire_resident_source.restype = None
    for source in sources.values():
        producer = source.GetClientSideObject()
        if producer.IsA('vtkConduitSource'):
            address = int(producer.GetAddressAsString('').split('=')[1], 16)
            bridge.astr_insitu_retire_resident_source(address)
    bridge.astr_insitu_retire_resident_views.argtypes = []
    bridge.astr_insitu_retire_resident_views.restype = None
    bridge.astr_insitu_retire_resident_views()


def render_streamline_candidate(first, step, time):
    index = int(metadata(first, 'pv_candidate'))
    candidate = streamline_views[index]
    kind = candidate['velocity']
    name = 'instantaneous_streamlines' if kind == 'instantaneous' else f'mean_{kind}_streamlines'
    source = sources[name]
    source.UpdatePipeline(time)
    piece = local_piece(source.GetClientSideObject().GetOutputDataObject(0))
    if kind != 'instantaneous' and not metadata(piece, 'mean_covered'):
        raise RuntimeError('Preview mean field has no saved coverage')
    points, cells = update_geometry(name, piece)
    item = render_objects[name]
    values = candidate['values']
    view = item['view']
    view.CameraPosition = values[0:3]
    view.CameraFocalPoint = values[3:6]
    view.CameraViewUp = values[6:9]
    view.CameraParallelScale = values[9]
    view.UpdateVTKObjects()
    view.GetClientSideObject().SetMaxClipBounds(values[10:16])
    item['coordinate_display_bounds']=list(values[10:16])
    item['coordinate_planar']=False
    item['coordinate_window_fixed']=True
    item['mapper'].RemoveAllClippingPlanes()
    center=[.5*(values[10+2*d]+values[11+2*d]) for d in range(3)]
    for d in range(3):
        for side in (0,1):
            plane=vtkPlane()
            origin,normal=list(center),[0.,0.,0.]
            origin[d]=values[10+2*d+side];normal[d]=1. if side==0 else -1.
            plane.SetOrigin(*origin);plane.SetNormal(*normal)
            item['mapper'].AddClippingPlane(plane)
    item['actor'].GetProperty().SetLineWidth(values[18])
    item['legend'].Visibility = 0
    retain_display_resources(item)
    lut = pv.GetColorTransferFunction('preview_'+candidate['id'])
    lut.AutomaticRescaleRangeMode = 'Never'
    lut.ApplyPreset('Cool to Warm (Extended)', False)
    lut.RescaleTransferFunction(*values[16:18])
    legend = pv.GetScalarBar(lut, view)
    legend.Visibility = 1
    legend.Title = ('' if kind == 'instantaneous' else kind.title()+' ') + candidate['color']
    legend.ComponentTitle = ''
    legend.WindowLocation = 'Upper Right Corner'
    legend.ScalarBarLength, legend.ScalarBarThickness = .45, 16
    legend.TitleFontSize, legend.LabelFontSize = 16, 14
    legend.TitleColor, legend.LabelColor = [0.,0.,0.], [0.,0.,0.]
    item.update(lut=lut, legend=legend, color=candidate['color'], color_range=values[16:18])
    key = 'preview.'+candidate['id'] if preview_source else name
    rendered = render_product(key, item, step, time, points, cells)
    reasons=('step_budget','arc_length','domain_exit','sub_minimum_remaining')
    directions=('forward','backward')
    layers=int(metadata(piece,'termination_layer_count'))
    statistics=None if kind=='instantaneous' else {field:metadata(piece,field) for field in
        ('statistics_duration','statistics_window_start','statistics_window_end')}
    integration=dict(method='RK45',initial_step=.1*2.*3.141592653589793/32.,
        minimum_step=.01*2.*3.141592653589793/32.,maximum_step=.5*2.*3.141592653589793/32.,
        local_error=1e-8,arc_length_per_direction=3.141592653589793,
        step_limit=int(metadata(piece,'streamline_step_limit')),periodic_wrap=False)
    if candidate['seeds'].startswith('bl-layered'):
        integration.update(initial_step=.5,minimum_step=.01,maximum_step=5.,arc_length_per_direction=1200.)
    record = dict(step=step, time=time, candidate=candidate, processing_backend='device',
        rendering_pipeline=pipeline, geometry_host_bytes=0, product=name, rendering=rendered,
        source=preview_source, **seed_projection(candidate),
        physical_display_bounds=values[10:16],
        local_trajectory_bounds=None if points==0 else [metadata(piece,'bound'+str(d)) for d in range(6)],
        trajectory_storage_id=int(metadata(piece,'trajectory_storage_id')),
        trajectory_identity=dict(source=preview_source,step=step,time=time,velocity=kind,seeds=candidate['seeds'],
            statistics=statistics,integration=integration),
        display_identity=dict(color=candidate['color'],values=values,image_size=image_size),
        actual_color_range=None if metadata(piece,'actual_color_empty') else
            [metadata(piece,'actual_color_min'),metadata(piece,'actual_color_max')],
        actual_color_scope='All vertices of the complete trajectories, before display clipping',
        visible_line_count=None, visible_line_count_reason='Seed sites are not a visibility or occlusion count',
        termination_counts={reason:int(metadata(piece,'termination_'+reason)) for reason in reasons},
        termination_by_direction={direction:{reason:int(metadata(piece,'termination_'+direction+'_'+reason))
            for reason in reasons} for direction in directions},
        termination_by_layer=[{direction:{reason:int(metadata(piece,f'termination_layer{layer}_{direction}_{reason}'))
            for reason in reasons} for direction in directions} for layer in range(layers)],
        termination_scope='Global particle counts replicated per rank; do not sum rank reports',
        budget_note='step_budget is not a physical domain exit')
    if statistics is not None:
        record['statistics']=statistics
    try:
        (output / f'{key}.step{step:08d}.rank{rank:08d}.json').write_text(json.dumps(record,indent=2))
    except OSError as exc:
        print('ASTR_INSITU_DIAGNOSTIC_WRITE_FAILED ' + str(exc), flush=True)
    frames.append((step,time))
    if dispatch.independent():
        dispatch.report(name,'image',rendered['image'])


@dispatch.isolate_image
def render_sbli_wall_curve(name,item,step,time,points,cells):
    def encode():
        if rank==0:
            from sbli_products import wall_values,encode_wall_curve
            data=wall_values()
            encode_wall_curve(name,data,step,time,output,write_eps)
    dispatch.collective_call(controller,encode)
    return dict(image='published',local_points=points,local_cells=0,
                image_formats=['jpeg','eps'] if write_eps else ['jpeg'],
                curve_data=f'{name}.step{step:08d}.csv',
                normalization=WALL_COLUMNS[name][2])


@dispatch.isolate_image
def render_product(name, item, step, time, points, cells):
    os.environ['ASTR_INSITU_PIXEL_PRODUCT']=name
    os.environ['ASTR_INSITU_PIXEL_STEP']=str(step)
    view = item['view']
    if runtime_handler is None:
        local_count,total_count=vtkTypeInt64Array(),vtkTypeInt64Array()
        local_count.InsertNextValue(cells);total_count.SetNumberOfTuples(1)
        controller.AllReduce(local_count,total_count,vtkCommunicator.SUM_OP)
        global_cells=int(total_count.GetValue(0))
        bounds=item['coordinate_display_bounds']
        scope='explicit physical display window'
        if not item['coordinate_window_fixed'] and item['coordinate_actual_bounds'] is not None:
            bounds=item['coordinate_actual_bounds']
            scope='global physical product bounds before display clipping'
        from render_coordinates import update_static_coordinates
        dispatch.collective_call(controller,lambda:update_static_coordinates(item,ctypes.CDLL(None),bounds,
            planar=item['coordinate_planar'],plane=item.get('plane'),empty=global_cells==0))
        item['coordinate_annotation']['bounds_role']=scope
    output_directory = item.get('directory', output)
    frame_name = f'frame.step{step:012d}' if runtime_handler is not None else f'{name}.step{step:08d}'
    frame_eps = item.get('write_eps', write_eps)
    if item.get('enhanced'):
        low, high = item['color_range']
        actual = item['actual_ranges'][0]
        item['label'].Text = (item['caption'] + f'\nEnhanced; step={step}; t={time:.6g}; '
            f'range=[{low:.3e}, {high:.3e}]\nActual=[{actual[0]:.3e}, {actual[1]:.3e}]; '
            'independent scale; compare structure, not color amplitude')
    render_start = perf_counter()
    dispatch.collective_call(controller, lambda: pv.Render(view))
    window = vtkPVProcessWindow.GetRenderWindow()
    window.MakeCurrent()
    identity = dispatch.collective_call(controller, lambda: verify_device_binding(window))
    render_seconds = perf_counter() - render_start
    capture_start = perf_counter()
    error = ''
    try:
        size = item.get('image_size', image_size)
        image, quality, progressive = capture_image(view, size)
    except Exception as exc:
        error = 'Collective screenshot failed: ' + str(exc)
    collective_error(error)
    capture_seconds = perf_counter() - capture_start
    error = ''
    failure = None
    encoding_seconds = publication_seconds = 0.
    if rank == 0:
        try:
            encoding_start = perf_counter()
            if image is None or tuple(image.GetDimensions()) != (*size, 1):
                raise RuntimeError('Missing collective image')
            eps = io.BytesIO() if frame_eps else None
            if profile in ('m12_diagnostics','sbli_2d','runtime_catalog'):
                scalars = image.GetPointData().GetScalars()
                rgb = vtk_to_numpy(scalars).reshape(size[1], size[0], scalars.GetNumberOfComponents())[::-1, :, :3]
                raw = Image.fromarray(rgb.copy(), 'RGB')
                encoded = io.BytesIO()
                dpi=item.get('dpi',384 if profile=='sbli_2d' else 300)
                raw.save(encoded, format='JPEG', quality=item.get('jpeg_quality',95), dpi=(dpi,dpi))
                jpeg = encoded.getvalue()
                if frame_eps:
                    raw.save(eps, format='EPS')
            else:
                writer = vtkJPEGWriter()
                writer.SetInputData(image)
                writer.SetQuality(quality)
                writer.SetProgressive(progressive)
                writer.WriteToMemoryOn()
                writer.Write()
                if writer.GetErrorCode() or writer.GetResult() is None:
                    raise RuntimeError('Image encoding failed')
                jpeg = vtk_to_numpy(writer.GetResult()).tobytes()
                if frame_eps:
                    with Image.open(io.BytesIO(jpeg)) as decoded:
                        decoded.convert('RGB').save(eps, format='EPS')
            encoding_seconds = perf_counter() - encoding_start
            publication_start = perf_counter()
            failure = publish_pair(output_directory / f'{frame_name}.jpeg', jpeg,
                                   eps.getvalue() if frame_eps else None)
            publication_seconds = perf_counter() - publication_start
        except Exception as exc:
            error = str(exc)
    collective_error(error)
    status, total = vtkIntArray(), vtkIntArray()
    status.InsertNextValue(failure['errno'] if failure else 0)
    total.SetNumberOfTuples(1)
    controller.AllReduce(status, total, vtkCommunicator.MAX_OP)
    code = total.GetValue(0)
    if code:
        if code not in RECOVERABLE_ERRNOS:
            collective_error('Unexpected recoverable image errno')
        phases = ('stage_jpeg', 'stage_eps', 'publish_jpeg', 'publish_eps')
        status.SetValue(0, phases.index(failure['phase'])+1 if failure else 0)
        controller.AllReduce(status, total, vtkCommunicator.MAX_OP)
        receipt = {'status': 'missing', 'product': name, 'step': step, 'time': time,
            'errno': code, 'phase': phases[total.GetValue(0)-1], 'reason': os.strerror(code),
            'geometry': 'device-resident; no geometry file'}
        error = ''
        try:
            with (output_directory / f'missing.{frame_name}.rank{rank:08d}.json').open('x') as stream:
                json.dump(receipt, stream, indent=2)
                stream.flush()
                os.fsync(stream.fileno())
        except Exception as exc:
            error = 'Cannot record missing in-situ image: ' + str(exc)
        if error:
            print('ASTR_INSITU_DIAGNOSTIC_WRITE_FAILED ' + error, flush=True)
        if rank == 0:
            print('ASTR_INSITU_IMAGE_MISSING ' + json.dumps(receipt), flush=True)
        if runtime_handler is None:
            receipt = dispatch.disable(name, 'image', step, time, receipt)
    if timing:
        print('ASTR_INSITU_PIPELINE_TIMING ' + json.dumps({'rank': rank, 'step': step, 'product': name, 'seconds': {
            'render_inclusive': render_seconds,
            'screenshot_capture_inclusive': capture_seconds,
            'image_encoding': encoding_seconds,
            'image_publication': publication_seconds}}, sort_keys=True), flush=True)
    result = {**identity, 'color_field': item['color'], 'color_range': item['color_range'],
        'scalar_bar_visible': bool(item['legend'].Visibility), 'scalar_bar_label_color': [0., 0., 0.],
        'local_points': points, 'local_cells': cells, 'image': 'published' if code == 0 else receipt,
        'lighting_enabled': bool(item['actor'].GetProperty().GetLighting()),
        'image_formats': ['jpeg', 'eps'] if frame_eps else ['jpeg']}
    if 'plane' in item:
        result['plane']=item['plane']
    if 'actual_range' in item:
        low,high=item['actual_range']
        result['actual_range']=[low,high]
        result['outside_fixed_color_range']=low<item['color_range'][0] or high>item['color_range'][1]
    if profile in ('boundary_layer', 'm12_diagnostics','sbli_diagnostics','sbli_2d'):
        result['physical_bounds']=item['physical_bounds']
        result['local_geometry_bounds']=item['local_bounds']
        result['camera'] = dict(position=list(view.CameraPosition), focal_point=list(view.CameraFocalPoint),
                                view_up=list(view.CameraViewUp), parallel_scale=float(view.CameraParallelScale))
    if profile == 'm12_diagnostics':
        result.update(image_size=size, jpeg_quality=95, dpi=300,
                      global_cells=global_cells, empty=global_cells == 0)
        if write_eps:
            result['eps_source'] = 'original screenshot RGB'
        if 'presentation' in item:
            result['presentation'] = item['presentation']
            if 'streamlines' in name:
                result['render_lines_as_tubes'] = bool(item['actor'].GetProperty().GetRenderLinesAsTubes())
        if 'actual_ranges' in item:
            window = 0 if item.get('window') is None else item['window']+1
            actual = item['actual_ranges'][window]
            outside = actual[0] < item['color_range'][0] or actual[1] > item['color_range'][1]
            result.update(actual_range=actual, outside_fixed_color_range=outside)
            if outside and rank == 0:
                print(f'ASTR_INSITU_COLOR_RANGE_WARNING step={step} product={name} actual={actual}', flush=True)
        if item.get('enhanced'):
            result.update(auxiliary=True, source_product='spanwise_slice',
                shared_device_geometry=item['shared_device_geometry'],
                comparison_scope='spatial structure only; independently scaled', weak_trigger_fraction=.01)
        elif name == 'spanwise_slice':
            result['weak_display'] = dict(eligible=item['weak_half_range']>0.,
                half_range=item['weak_half_range'], trigger_fraction=.01)
    if profile=='air5_walls':
        field=name.removeprefix('mean_')
        result['field_unit']=({'pressure':'Pa','temperature':'K','vibrational_temperature':'K',
            'wall_shear_x':'Pa','wall_heat_into_gas':'W/m^2'}).get(field,'1')
        result['physical_bounds']=item['physical_bounds']
    if runtime_handler is None:
        result.update(coordinates=item['coordinate_annotation'],global_cells=global_cells,empty=global_cells==0)
    return result


def release_render_product(name, final=False):
    item = render_objects.pop(name)
    view = item.get('view')
    if view is None:
        if pipeline in ('standard-device','compatible') and 'mapper' in item:
            item['mapper'].SetInputData(vtkPolyData())
            item.pop('poly',None)
        return  # A failed setup has never attached this mapper to a render window.
    window = vtkPVProcessWindow.GetRenderWindow()
    window.MakeCurrent()
    if 'mapper' in item:
        item['mapper'].ReleaseGraphicsResources(window)
    if view is not None and 'actor' in item:
        view.GetClientSideObject().GetRenderer().RemoveActor(item['actor'])
        for actor in item.get('coordinate_actors', ()):
            actor.ReleaseGraphicsResources(window)
            view.GetClientSideObject().GetRenderer().RemoveViewProp(actor)
        for actor in item.get('context_actors', ()):
            actor.GetMapper().ReleaseGraphicsResources(window)
            view.GetClientSideObject().GetRenderer().RemoveActor(actor)
    # Transfer functions can be shared by sibling views. ParaView owns their
    # session lifetime; retire only this product's view and scalar bar here.
    if (final or item.get('exclusive_lut')) and 'legend' in item and 'lut' in item:
        for resource in retain_display_resources(item).values():
            pv.Delete(resource)
    elif 'legend' in item:
        pv.Delete(item['legend'])
    if view is not None:
        pv.Delete(view)
    if 'label' in item:
        pv.Delete(item['label'])


def catalyst_finalize():
    for name in list(render_objects):
        release_render_product(name, final=True)
    for source in sources.values():
        pv.Delete(source)
    try:
        (output / f'lifecycle_rank{rank}.json').write_text(json.dumps({'frames': frames, 'finalized': True}))
    except OSError as exc:
        print('ASTR_INSITU_DIAGNOSTIC_WRITE_FAILED ' + str(exc), flush=True)
