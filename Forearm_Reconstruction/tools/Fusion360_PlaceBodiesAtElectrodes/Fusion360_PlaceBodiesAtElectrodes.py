# Author: Antigravity EIT Research Team
# Description: Autodesk Fusion 360 script that copies one or more user-selected
#              bodies to every electrode position in an EIT configuration CSV
#              (electrode_id, x, y, z, nx, ny, nz, board_id), oriented along the
#              electrode surface normals.
#
# Dialog options:
#   - Source bodies        : one or more solid bodies to copy (e.g. an electrode holder/socket)
#   - Reference face       : (optional) planar face on the source whose plane/normal defines
#                            the contact/mirror plane and outward normal of the source model.
#   - Axis point           : (optional) point (vertex, sketch point, construction point, or
#                            circular edge center) on the source that will be aligned onto each
#                            electrode's normal axis line.
#   - Source normal axis   : axis of the source model that should point along the electrode
#                            normal (used when no reference face is selected).
#   - Normal offset        : moves every copy along its electrode normal (+ = outward).
#   - Spin about normal    : rotates every copy about its electrode normal.
#   - Flip                 : mirrors each copy along its normal (reflection through the
#                            contact plane), or rotates it 180 deg if "Rotate 180" is chosen.
#   - Color by board       : applies the 4 board colors used by Fusion360_ImportElectrodes.
#
# In-plane orientation convention: the source model's "up" (design +Z projected onto the
# contact plane, or +Y if the normal is along Z) is aligned with the forearm long axis
# (Z, or Y when AXIS_ORIENTATION = Y_UP) projected onto each electrode's tangent plane.
#
# Supports Parametric (Design History, via a BaseFeature) and Direct Modeling.

import csv
import math
import os
import traceback

import adsk.core
import adsk.fusion

CMD_ID = 'EIT_PlaceBodiesAtElectrodes'
CMD_NAME = 'Place Bodies at EIT Electrodes'
DEFAULT_DIR = r"C:\Users\hugo\OneDrive - Uppsala universitet\EIT\Forearm_Reconstruction\configs"

BOARD_SPECS = {
    1: ("EIT_Board_1_Blue",  (35, 110, 225)),
    2: ("EIT_Board_2_Red",   (225, 45, 35)),
    3: ("EIT_Board_3_Green", (40, 180, 65)),
    4: ("EIT_Board_4_Gold",  (240, 170, 15)),
}

_app = None
_ui = None
_handlers = []


# ==============================================================================
# Entry / exit
# ==============================================================================
def run(context):
    global _app, _ui
    try:
        _app = adsk.core.Application.get()
        _ui = _app.userInterface

        design = adsk.fusion.Design.cast(_app.activeProduct)
        if not design:
            _ui.messageBox('Open a Fusion 360 design containing the body to copy first.', CMD_NAME)
            return

        cmd_def = _ui.commandDefinitions.itemById(CMD_ID)
        if cmd_def:
            cmd_def.deleteMe()
        cmd_def = _ui.commandDefinitions.addButtonDefinition(
            CMD_ID, CMD_NAME, 'Copy selected bodies to all electrode positions of a config CSV.')

        on_created = CommandCreatedHandler()
        cmd_def.commandCreated.add(on_created)
        _handlers.append(on_created)

        cmd_def.execute()
        adsk.autoTerminate(False)  # keep script alive while the dialog is open
    except:
        if _ui:
            _ui.messageBox('Failed:\n{}'.format(traceback.format_exc()), CMD_NAME)


def stop(context):
    try:
        cmd_def = _ui.commandDefinitions.itemById(CMD_ID) if _ui else None
        if cmd_def:
            cmd_def.deleteMe()
    except:
        pass


# ==============================================================================
# Command dialog
# ==============================================================================
class CommandCreatedHandler(adsk.core.CommandCreatedEventHandler):
    def notify(self, args):
        try:
            cmd = args.command
            cmd.isRepeatable = False
            inputs = cmd.commandInputs

            sel = inputs.addSelectionInput('bodies', 'Source bodies', 'Select the body/bodies to copy')
            sel.addSelectionFilter('SolidBodies')
            sel.setSelectionLimits(1, 0)

            ref = inputs.addSelectionInput('ref_face', 'Reference face (optional)',
                                           'Planar face defining the contact/mirror plane and normal')
            ref.addSelectionFilter('PlanarFaces')
            ref.setSelectionLimits(0, 1)

            pt_sel = inputs.addSelectionInput(
                'axis_point',
                'Axis point (optional)',
                'Point (vertex, sketch/construction point, or circular edge) to place on the electrode normal axis line'
            )
            pt_sel.addSelectionFilter('Vertices')
            pt_sel.addSelectionFilter('SketchPoints')
            pt_sel.addSelectionFilter('ConstructionPoints')
            pt_sel.addSelectionFilter('CircularEdges')
            pt_sel.setSelectionLimits(0, 1)

            axis_dd = inputs.addDropDownCommandInput('src_axis', 'Source normal axis',
                                                     adsk.core.DropDownStyles.TextListDropDownStyle)
            for i, name in enumerate(['+Z', '-Z', '+Y', '-Y', '+X', '-X']):
                axis_dd.listItems.add(name, i == 0)
            axis_dd.tooltip = 'Used when no reference face is selected.'

            orig_dd = inputs.addDropDownCommandInput('src_origin', 'Source origin',
                                                     adsk.core.DropDownStyles.TextListDropDownStyle)
            orig_dd.listItems.add('Bodies bounding-box center', True)
            orig_dd.listItems.add('Design origin (0, 0, 0)', False)
            orig_dd.tooltip = 'Contact reference point on the source body when no reference face is selected.'

            default_csv = os.path.join(DEFAULT_DIR, 'config_hcp_rhombic_lattice_shifted.csv')
            if not os.path.isfile(default_csv):
                default_csv = ''
            inputs.addStringValueInput('csv_path', 'Config CSV', default_csv)
            inputs.addBoolValueInput('browse', 'Browse CSV...', False, '', False)

            frame_dd = inputs.addDropDownCommandInput('frame', 'CSV axis orientation',
                                                      adsk.core.DropDownStyles.TextListDropDownStyle)
            frame_dd.listItems.add('Z_UP (CAD Z = CSV Z)', True)
            frame_dd.listItems.add('Y_UP (CAD Y = CSV Z)', False)

            inputs.addValueInput('offset', 'Normal offset', 'mm', adsk.core.ValueInput.createByString('0 mm'))
            inputs.addValueInput('spin', 'Spin about normal', 'deg', adsk.core.ValueInput.createByString('0 deg'))

            inputs.addBoolValueInput('flip', 'Flip along normal', True, '', False)
            flip_dd = inputs.addDropDownCommandInput('flip_mode', 'Flip mode',
                                                     adsk.core.DropDownStyles.TextListDropDownStyle)
            flip_dd.listItems.add('Mirror (reflect through contact plane)', True)
            flip_dd.listItems.add('Rotate 180 deg', False)
            flip_dd.isEnabled = False

            inputs.addBoolValueInput('color_board', 'Color by board', True, '', True)
            inputs.addBoolValueInput('hide_src', 'Hide source bodies', True, '', True)
            inputs.addBoolValueInput('preview', 'Live preview', True, '', False)

            for handler_cls, event in ((InputChangedHandler, cmd.inputChanged),
                                       (ValidateHandler, cmd.validateInputs),
                                       (PreviewHandler, cmd.executePreview),
                                       (ExecuteHandler, cmd.execute),
                                       (DestroyHandler, cmd.destroy)):
                h = handler_cls()
                event.add(h)
                _handlers.append(h)
        except:
            _ui.messageBox('Failed:\n{}'.format(traceback.format_exc()), CMD_NAME)


def get_cmd_inputs(args):
    if hasattr(args, 'command') and args.command:
        return args.command.commandInputs
    if hasattr(args, 'firingEvent') and args.firingEvent and hasattr(args.firingEvent, 'sender'):
        sender = adsk.core.Command.cast(args.firingEvent.sender)
        if sender:
            return sender.commandInputs
    return args.inputs


class InputChangedHandler(adsk.core.InputChangedEventHandler):
    def notify(self, args):
        try:
            changed = args.input
            inputs = get_cmd_inputs(args)
            if changed.id == 'browse':
                dlg = _ui.createFileDialog()
                dlg.isMultiSelectEnabled = False
                dlg.title = 'Select EIT Electrode Configuration CSV'
                dlg.filter = 'CSV Files (*.csv)|*.csv|All Files (*.*)|*.*'
                cur = inputs.itemById('csv_path').value
                start_dir = os.path.dirname(cur) if cur else DEFAULT_DIR
                if os.path.isdir(start_dir):
                    dlg.initialDirectory = start_dir
                if dlg.showOpen() == adsk.core.DialogResults.DialogOK:
                    inputs.itemById('csv_path').value = dlg.filename
            elif changed.id == 'flip':
                inputs.itemById('flip_mode').isEnabled = changed.value
            elif changed.id in ('ref_face', 'axis_point'):
                has_face = inputs.itemById('ref_face').selectionCount > 0
                has_pt = inputs.itemById('axis_point').selectionCount > 0
                inputs.itemById('src_axis').isEnabled = not has_face
                inputs.itemById('src_origin').isEnabled = not (has_face or has_pt)
        except:
            _ui.messageBox('Failed:\n{}'.format(traceback.format_exc()), CMD_NAME)


class ValidateHandler(adsk.core.ValidateInputsEventHandler):
    def notify(self, args):
        inputs = get_cmd_inputs(args)
        args.areInputsValid = (inputs.itemById('bodies').selectionCount > 0 and
                               os.path.isfile(inputs.itemById('csv_path').value))


class PreviewHandler(adsk.core.CommandEventHandler):
    def notify(self, args):
        try:
            inputs = args.command.commandInputs
            if inputs.itemById('preview').value:
                place_bodies(inputs, is_preview=True)
        except:
            pass  # never break the dialog on preview errors


class ExecuteHandler(adsk.core.CommandEventHandler):
    def notify(self, args):
        try:
            summary = place_bodies(args.command.commandInputs, is_preview=False)
            if summary:
                _ui.messageBox(summary, CMD_NAME)
        except:
            _ui.messageBox('Failed:\n{}'.format(traceback.format_exc()), CMD_NAME)


class DestroyHandler(adsk.core.CommandEventHandler):
    def notify(self, args):
        adsk.terminate()


# ==============================================================================
# Core logic
# ==============================================================================
def place_bodies(inputs, is_preview):
    design = adsk.fusion.Design.cast(_app.activeProduct)
    root = design.rootComponent

    csv_path = inputs.itemById('csv_path').value
    electrodes = read_config_csv(csv_path)
    if not electrodes:
        raise RuntimeError('No valid electrode rows found in:\n{}'.format(csv_path))

    sel = inputs.itemById('bodies')
    sources = [adsk.fusion.BRepBody.cast(sel.selection(i).entity) for i in range(sel.selectionCount)]
    sources = [b for b in sources if b]

    y_up = inputs.itemById('frame').selectedItem.index == 1
    offset = inputs.itemById('offset').value          # internal units: cm
    spin = inputs.itemById('spin').value              # internal units: rad
    flip = inputs.itemById('flip').value
    flip_mirror = inputs.itemById('flip_mode').selectedItem.index == 0
    color_board = inputs.itemById('color_board').value

    # ---- Source frame (origin O_s, normal Z_s, up Y_s, X_s = Y_s x Z_s) ----
    ref_sel = inputs.itemById('ref_face')
    pt_sel = inputs.itemById('axis_point')
    axis_pt = extract_point3d(pt_sel.selection(0).entity) if pt_sel.selectionCount > 0 else None

    if ref_sel.selectionCount > 0:
        face = adsk.fusion.BRepFace.cast(ref_sel.selection(0).entity)
        c = face.centroid
        face_pt = (c.x, c.y, c.z)
        ok, n = face.evaluator.getNormalAtPoint(face.pointOnFace)
        z_s = normalize((n.x, n.y, n.z))
        if axis_pt is not None:
            # Project axis_pt onto the reference face plane along z_s so the reference face
            # remains the contact/mirror plane while axis_pt lies directly on the normal axis line.
            o_s = project_point_to_plane(axis_pt, face_pt, z_s)
        else:
            o_s = face_pt
    else:
        z_s = {0: (0, 0, 1), 1: (0, 0, -1), 2: (0, 1, 0),
               3: (0, -1, 0), 4: (1, 0, 0), 5: (-1, 0, 0)}[inputs.itemById('src_axis').selectedItem.index]
        if axis_pt is not None:
            o_s = axis_pt
        elif inputs.itemById('src_origin').selectedItem.index == 0:
            o_s = bodies_bbox_center(sources)
        else:
            o_s = (0.0, 0.0, 0.0)
    y_s = tangent_up(z_s, (0.0, 0.0, 1.0), fallback=(0.0, 1.0, 0.0))
    x_s = cross(y_s, z_s)

    # ---- Target container ----
    cfg_name = os.path.splitext(os.path.basename(csv_path))[0]
    occ = root.occurrences.addNewComponent(adsk.core.Matrix3D.create())
    comp = occ.component
    comp.name = 'Placed_{}_{}'.format(sources[0].name if len(sources) == 1 else 'Bodies', cfg_name)

    is_param = design.designType == adsk.fusion.DesignTypes.ParametricDesignType
    tbm = adsk.fusion.TemporaryBRepManager.get()

    # Precompute canonical (or genuinely B-Rep mirrored) transient source bodies at origin (+X, +Y, +Z)
    canon_axes = ((1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0))
    canon_orig = (0.0, 0.0, 0.0)
    prepared_sources = []
    mirror_fallback = False
    for src in sources:
        if flip and flip_mirror:
            mir_body = create_mirrored_transient_body(comp, tbm, is_param, src, (x_s, y_s, z_s), o_s)
            if mir_body is not None:
                prepared_sources.append((mir_body, canon_axes, canon_orig, src, 'canon'))
            else:
                mirror_fallback = True
                prepared_sources.append((src, (x_s, y_s, z_s), o_s, src, 'rot180'))
        elif flip:
            prepared_sources.append((src, (x_s, y_s, z_s), o_s, src, 'rot180'))
        else:
            prepared_sources.append((src, (x_s, y_s, z_s), o_s, src, 'normal'))

    base_feat = None
    if is_param:
        base_feat = comp.features.baseFeatures.add()
        base_feat.startEdit()

    board_apps = setup_board_appearances(design) if (color_board and not is_preview) else {}
    arm_axis = (0.0, 1.0, 0.0) if y_up else (0.0, 0.0, 1.0)

    created = []
    try:
        for e in electrodes:
            if y_up:
                p = (e['x'], e['z'], e['y'])
                n_t = (e['nx'], e['nz'], e['ny'])
            else:
                p = (e['x'], e['y'], e['z'])
                n_t = (e['nx'], e['ny'], e['nz'])
            z_t = normalize(n_t, fallback=(1.0, 0.0, 0.0))
            y_t = tangent_up(z_t, arm_axis, fallback=(1.0, 0.0, 0.0) if not y_up else (0.0, 0.0, 1.0))
            x_t = cross(y_t, z_t)
            if abs(spin) > 1e-12:
                cs, sn = math.cos(spin), math.sin(spin)
                x_t, y_t = (add(scale(x_t, cs), scale(y_t, sn)), add(scale(y_t, cs), scale(x_t, -sn)))
            o_t = add(p, scale(z_t, offset))

            for geom_src, s_axes, s_orig, orig_src, mode in prepared_sources:
                if mode == 'rot180':
                    dst_axes = (scale(x_t, -1.0), y_t, scale(z_t, -1.0))
                else:
                    dst_axes = (x_t, y_t, z_t)
                m = frame_map(s_axes, s_orig, dst_axes, o_t)
                body, ok = transformed_copy(tbm, geom_src, m)
                if not ok:
                    continue

                new_body = comp.bRepBodies.add(body, base_feat) if base_feat else comp.bRepBodies.add(body)
                if new_body:
                    suffix = '' if len(sources) == 1 else '_{}'.format(orig_src.name)
                    new_body.name = 'E{:02d}_B{}{}'.format(e['id'], e['board'], suffix)
                    created.append((new_body, e['board'], orig_src))
    finally:
        if base_feat:
            base_feat.finishEdit()

    if is_preview:
        return None

    for body, board, src in created:
        try:
            if color_board and board in board_apps:
                body.appearance = board_apps[board]
            elif src.appearance:
                body.appearance = src.appearance
        except:
            pass

    if inputs.itemById('hide_src').value:
        for src in sources:
            try:
                src.isLightBulbOn = False
            except:
                pass

    msg = ('Placed {} bodies ({} source x {} electrodes).\n\n'
           'Config: {}\nComponent: {}\nOffset: {:.2f} mm | Spin: {:.1f} deg | Flip: {}'
           .format(len(created), len(sources), len(electrodes), cfg_name, comp.name,
                   offset * 10.0, math.degrees(spin),
                   ('Mirror' if flip_mirror else 'Rotate 180') if flip else 'Off'))
    if mirror_fallback:
        msg += '\n\nNote: Fusion rejected the reflection for at least one body; ' \
               'those copies were rotated 180 deg instead.'
    return msg


def extract_point3d(entity):
    """Extracts world-space (x, y, z) tuple from a SketchPoint, BRepVertex,
    ConstructionPoint, or circular/arc BRepEdge."""
    if entity is None:
        return None
    sp = adsk.fusion.SketchPoint.cast(entity)
    if sp and sp.worldGeometry:
        p = sp.worldGeometry
        return (p.x, p.y, p.z)
    v = adsk.fusion.BRepVertex.cast(entity)
    if v and v.geometry:
        p = v.geometry
        return (p.x, p.y, p.z)
    cp = adsk.fusion.ConstructionPoint.cast(entity)
    if cp and cp.geometry:
        p = cp.geometry
        return (p.x, p.y, p.z)
    edge = adsk.fusion.BRepEdge.cast(entity)
    if edge and edge.geometry:
        geom = edge.geometry
        if hasattr(geom, 'center') and geom.center:
            c = geom.center
            return (c.x, c.y, c.z)
        if edge.pointOnEdge:
            p = edge.pointOnEdge
            return (p.x, p.y, p.z)
    return None


def project_point_to_plane(pt, plane_pt, plane_normal):
    """Orthogonally projects pt onto the plane passing through plane_pt with unit normal plane_normal."""
    diff = (plane_pt[0] - pt[0], plane_pt[1] - pt[1], plane_pt[2] - pt[2])
    d = dot(diff, plane_normal)
    return add(pt, scale(plane_normal, d))


def bodies_bbox_center(bodies):
    """Returns the combined world-space bounding-box midpoint (x, y, z) of the given BRepBodies."""
    min_x = min_y = min_z = float('inf')
    max_x = max_y = max_z = float('-inf')
    for b in bodies:
        bb = b.boundingBox
        if not bb:
            continue
        min_x = min(min_x, bb.minPoint.x); min_y = min(min_y, bb.minPoint.y); min_z = min(min_z, bb.minPoint.z)
        max_x = max(max_x, bb.maxPoint.x); max_y = max(max_y, bb.maxPoint.y); max_z = max(max_z, bb.maxPoint.z)
    if min_x == float('inf'):
        return (0.0, 0.0, 0.0)
    return (0.5 * (min_x + max_x), 0.5 * (min_y + max_y), 0.5 * (min_z + max_z))


def create_mirrored_transient_body(comp, tbm, is_param, src, src_axes, src_origin):
    """Creates a true B-Rep mirrored transient copy of src reflected across its contact plane
    (src_origin, normal = src_axes[2]), placed in canonical space ((0,0,0), (+X,+Y,+Z)).
    Uses Fusion's native MirrorFeature across comp.xYConstructionPlane so TemporaryBRepManager
    only ever applies pure right-handed (det = +1) rigid transforms."""
    canon_axes = ((1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0))
    m_to_xy = frame_map(src_axes, src_origin, canon_axes, (0.0, 0.0, 0.0))
    tmp_brep, ok = transformed_copy(tbm, src, m_to_xy)
    if not ok:
        return None

    tmp_bf = None
    tmp_body = None
    mir_feat = None
    try:
        if is_param:
            tmp_bf = comp.features.baseFeatures.add()
            tmp_bf.startEdit()
            tmp_body = comp.bRepBodies.add(tmp_brep, tmp_bf)
            tmp_bf.finishEdit()
        else:
            tmp_body = comp.bRepBodies.add(tmp_brep)

        entities = adsk.core.ObjectCollection.create()
        entities.add(tmp_body)
        mir_feats = comp.features.mirrorFeatures
        mir_in = mir_feats.createInput(entities, comp.xYConstructionPlane)
        if hasattr(mir_in, 'isCombine'):
            mir_in.isCombine = False
        mir_feat = mir_feats.add(mir_in)
        if mir_feat and mir_feat.bodies.count > 0:
            mir_transient = tbm.copy(mir_feat.bodies.item(0))
            return mir_transient
    except:
        pass
    finally:
        try:
            if is_param:
                if mir_feat:
                    mir_feat.deleteMe()
                if tmp_bf:
                    tmp_bf.deleteMe()
            else:
                if mir_feat:
                    for i in range(mir_feat.bodies.count - 1, -1, -1):
                        mir_feat.bodies.item(i).deleteMe()
                if tmp_body and tmp_body.isValid:
                    tmp_body.deleteMe()
        except:
            pass

    # Fallback: try direct reflection matrix via TemporaryBRepManager
    m_refl = frame_map(src_axes, src_origin, ((1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, -1.0)), (0.0, 0.0, 0.0))
    refl_brep, ok = transformed_copy(tbm, src, m_refl)
    return refl_brep if ok else None


def transformed_copy(tbm, src, matrix):
    """Temporary copy of src transformed by matrix. Returns (body, ok); ok is False if the
    transform failed or produced an invalid (e.g. inside-out) body."""
    try:
        body = tbm.copy(src)
        if not body or not tbm.transform(body, matrix):
            return None, False
        try:
            if body.volume <= 0:  # reflected body came out inside-out
                return None, False
        except:
            pass
        return body, True
    except:
        return None, False


def frame_map(src_axes, src_origin, dst_axes, dst_origin):
    """Matrix mapping source frame (orthonormal, right-handed) onto destination frame.
    Destination axes may be left-handed (gives a reflection)."""
    xs, ys, zs = src_axes
    xd, yd, zd = dst_axes
    # M = D * S^T  (rotation/reflection part), t = O_d - M * O_s
    R = [[xd[i] * xs[j] + yd[i] * ys[j] + zd[i] * zs[j] for j in range(3)] for i in range(3)]
    t = [dst_origin[i] - sum(R[i][j] * src_origin[j] for j in range(3)) for i in range(3)]
    m = adsk.core.Matrix3D.create()
    m.setWithArray([R[0][0], R[0][1], R[0][2], t[0],
                    R[1][0], R[1][1], R[1][2], t[1],
                    R[2][0], R[2][1], R[2][2], t[2],
                    0.0, 0.0, 0.0, 1.0])
    return m


# ==============================================================================
# Helpers
# ==============================================================================
def read_config_csv(path):
    electrodes = []
    if not path or not os.path.isfile(path):
        return electrodes
    with open(path, 'r', encoding='utf-8') as f:
        for row in csv.reader(f):
            if not row or row[0].strip().startswith('#'):
                continue
            try:
                electrodes.append({
                    'id': int(float(row[0])), 'x': float(row[1]), 'y': float(row[2]), 'z': float(row[3]),
                    'nx': float(row[4]), 'ny': float(row[5]), 'nz': float(row[6]),
                    'board': int(float(row[7])),
                })
            except (ValueError, IndexError):
                continue  # header or malformed row
    return electrodes


def add(a, b):
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def scale(a, s):
    return (a[0] * s, a[1] * s, a[2] * s)


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def normalize(v, fallback=(0.0, 0.0, 1.0)):
    n = math.sqrt(dot(v, v))
    return fallback if n < 1e-9 else (v[0] / n, v[1] / n, v[2] / n)


def tangent_up(normal, up_hint, fallback):
    """Project up_hint onto the plane perpendicular to normal (use fallback if parallel)."""
    t = add(up_hint, scale(normal, -dot(up_hint, normal)))
    if math.sqrt(dot(t, t)) < 1e-6:
        t = add(fallback, scale(normal, -dot(fallback, normal)))
    return normalize(t)


def setup_board_appearances(design):
    """Create or reuse the 4 board color appearances (same names as Fusion360_ImportElectrodes)."""
    app_map = {}
    mat_lib = None
    try:
        mat_lib = _app.materialLibraries.itemByName('Fusion 360 Appearance Library')
    except:
        pass
    for b_id, (name, rgb) in BOARD_SPECS.items():
        existing = design.appearances.itemByName(name)
        if existing:
            app_map[b_id] = existing
            continue
        new_app = None
        if mat_lib:
            for base in ('Plastic - Matte (White)', 'Paint - Enamel Glossy (White)', 'Powder Coat - Rough (White)'):
                try:
                    base_app = mat_lib.appearances.itemByName(base)
                    if base_app:
                        new_app = design.appearances.addByCopy(base_app, name)
                        break
                except:
                    pass
        if new_app:
            try:
                col = new_app.appearanceProperties.itemByName('Color')
                if col:
                    col.value = adsk.core.Color.create(rgb[0], rgb[1], rgb[2], 255)
            except:
                pass
            app_map[b_id] = new_app
    return app_map
