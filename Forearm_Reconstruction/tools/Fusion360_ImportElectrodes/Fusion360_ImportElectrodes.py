# Author: Antigravity EIT Research Team
# Description: Autodesk Fusion 360 Script to import 64-electrode EIT configurations
#              from CSV files and generate 3D solid electrode bodies oriented along
#              surface normals, color-coded by measurement board (Boards 1-4), with
#              interactive dialog controls and live 3D preview for electrode & pin dimensions.
#
# Supports both Parametric Modeling (Design History) via BaseFeature and Direct Modeling.

import csv
import math
import os
import traceback

import adsk.core
import adsk.fusion

# ==============================================================================
# DEFAULT HARDWARE & CAD PARAMETERS
# ==============================================================================
CMD_ID   = 'EIT_ImportElectrodesDialog'
CMD_NAME = 'Import EIT Electrodes'

DEFAULT_ELECTRODE_DIAMETER_MM  = 8.0   # Electrode contact diameter (mm)
DEFAULT_ELECTRODE_THICKNESS_MM = 3.0   # Contact disc outward thickness (mm)
DEFAULT_EMBED_DEPTH_MM         = 0.5   # Depth embedded into phantom surface (mm)

DEFAULT_CREATE_PIN             = True  # Whether to generate a wire/solder pin on the back
DEFAULT_PIN_DIAMETER_MM        = 2.0   # Pin diameter (mm)
DEFAULT_PIN_LENGTH_MM          = 5.0   # Pin length (mm)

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
# Entry / Exit
# ==============================================================================
def run(context):
    global _app, _ui
    try:
        _app = adsk.core.Application.get()
        _ui = _app.userInterface

        # Ensure an active design exists; create one if none is open
        doc = _app.activeDocument
        if not doc or not _app.activeProduct:
            doc = _app.documents.add(adsk.core.DocumentTypes.FusionDesignDocumentType)

        design = adsk.fusion.Design.cast(_app.activeProduct)
        if not design:
            _ui.messageBox('No active Fusion 360 Design found.', CMD_NAME)
            return

        cmd_def = _ui.commandDefinitions.itemById(CMD_ID)
        if cmd_def:
            cmd_def.deleteMe()
        cmd_def = _ui.commandDefinitions.addButtonDefinition(
            CMD_ID,
            CMD_NAME,
            'Import EIT electrode positions from CSV and generate customizable 3D electrode & pin bodies.'
        )

        on_created = CommandCreatedHandler()
        cmd_def.commandCreated.add(on_created)
        _handlers.append(on_created)

        cmd_def.execute()
        adsk.autoTerminate(False)  # Keep script running while dialog is open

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
# Command Dialog & Event Handlers
# ==============================================================================
def find_default_csv():
    preferred = os.path.join(DEFAULT_DIR, 'config_hcp_rhombic_lattice_shifted.csv')
    if os.path.isfile(preferred):
        return preferred
    fallback = os.path.join(DEFAULT_DIR, 'config_hcp_rhombic_lattice.csv')
    if os.path.isfile(fallback):
        return fallback
    if os.path.isdir(DEFAULT_DIR):
        for fname in sorted(os.listdir(DEFAULT_DIR)):
            if fname.lower().endswith('.csv'):
                return os.path.join(DEFAULT_DIR, fname)
    return ''


class CommandCreatedHandler(adsk.core.CommandCreatedEventHandler):
    def notify(self, args):
        try:
            cmd = args.command
            cmd.isRepeatable = False
            inputs = cmd.commandInputs

            # 1. CSV File & Coordinate Orientation
            inputs.addStringValueInput('csv_path', 'Config CSV', find_default_csv())
            inputs.addBoolValueInput('browse', 'Browse CSV...', False, '', False)

            frame_dd = inputs.addDropDownCommandInput(
                'frame', 'CSV axis orientation', adsk.core.DropDownStyles.TextListDropDownStyle
            )
            frame_dd.listItems.add('Z_UP (CAD Z = CSV Z)', True)
            frame_dd.listItems.add('Y_UP (CAD Y = CSV Z)', False)

            # 2. Electrode Disc Dimensions
            grp_elec = inputs.addGroupCommandInput('grp_elec', 'Electrode Disc Dimensions')
            grp_elec.isExpanded = True
            elec_in = grp_elec.children
            elec_in.addValueInput(
                'elec_diam',
                'Electrode diameter',
                'mm',
                adsk.core.ValueInput.createByString(f'{DEFAULT_ELECTRODE_DIAMETER_MM} mm')
            )
            elec_in.addValueInput(
                'elec_thick',
                'Outward thickness',
                'mm',
                adsk.core.ValueInput.createByString(f'{DEFAULT_ELECTRODE_THICKNESS_MM} mm')
            )
            embed_input = elec_in.addValueInput(
                'embed_depth',
                'Embed depth (inward)',
                'mm',
                adsk.core.ValueInput.createByString(f'{DEFAULT_EMBED_DEPTH_MM} mm')
            )
            embed_input.tooltip = (
                'Distance the contact face extends inward into the phantom surface along -normal '
                '(use negative values to offset outward from the surface).'
            )

            # 3. Back Wire / Solder Pin Dimensions
            grp_pin = inputs.addGroupCommandInput('grp_pin', 'Wire / Solder Pin Dimensions')
            grp_pin.isExpanded = True
            pin_in = grp_pin.children
            pin_in.addBoolValueInput('create_pin', 'Create back pin', True, '', DEFAULT_CREATE_PIN)
            pin_diam_in = pin_in.addValueInput(
                'pin_diam',
                'Pin diameter',
                'mm',
                adsk.core.ValueInput.createByString(f'{DEFAULT_PIN_DIAMETER_MM} mm')
            )
            pin_len_in = pin_in.addValueInput(
                'pin_len',
                'Pin length',
                'mm',
                adsk.core.ValueInput.createByString(f'{DEFAULT_PIN_LENGTH_MM} mm')
            )
            pin_diam_in.isEnabled = DEFAULT_CREATE_PIN
            pin_len_in.isEnabled = DEFAULT_CREATE_PIN

            # 4. Display & Live Preview Options
            inputs.addBoolValueInput('color_board', 'Color by board (1–4)', True, '', True)
            inputs.addBoolValueInput('fit_view', 'Fit view on finish', True, '', True)
            inputs.addBoolValueInput('preview', 'Live 3D preview', True, '', True)

            for handler_cls, event in (
                (InputChangedHandler, cmd.inputChanged),
                (ValidateHandler, cmd.validateInputs),
                (PreviewHandler, cmd.executePreview),
                (ExecuteHandler, cmd.execute),
                (DestroyHandler, cmd.destroy),
            ):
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
            all_inputs = get_cmd_inputs(args)
            if changed.id == 'browse':
                dlg = _ui.createFileDialog()
                dlg.isMultiSelectEnabled = False
                dlg.title = 'Select EIT Electrode Configuration CSV'
                dlg.filter = 'CSV Files (*.csv)|*.csv|All Files (*.*)|*.*'
                cur = all_inputs.itemById('csv_path').value
                start_dir = os.path.dirname(cur) if cur else DEFAULT_DIR
                if os.path.isdir(start_dir):
                    dlg.initialDirectory = start_dir
                if dlg.showOpen() == adsk.core.DialogResults.DialogOK:
                    all_inputs.itemById('csv_path').value = dlg.filename
            elif changed.id == 'create_pin':
                use_pin = changed.value
                all_inputs.itemById('pin_diam').isEnabled = use_pin
                all_inputs.itemById('pin_len').isEnabled = use_pin
        except:
            _ui.messageBox('Failed:\n{}'.format(traceback.format_exc()), CMD_NAME)


class ValidateHandler(adsk.core.ValidateInputsEventHandler):
    def notify(self, args):
        try:
            all_inputs = get_cmd_inputs(args)
            csv_ok = os.path.isfile(all_inputs.itemById('csv_path').value)

            elec_diam_in = all_inputs.itemById('elec_diam')
            elec_thick_in = all_inputs.itemById('elec_thick')
            embed_in = all_inputs.itemById('embed_depth')
            if not (elec_diam_in.isValidExpression and elec_thick_in.isValidExpression and embed_in.isValidExpression):
                args.areInputsValid = False
                return

            diam_ok = elec_diam_in.value > 1e-4
            total_disc_height = elec_thick_in.value + embed_in.value  # internal units: cm
            height_ok = total_disc_height > 1e-4

            pin_ok = True
            if all_inputs.itemById('create_pin').value:
                pin_diam_in = all_inputs.itemById('pin_diam')
                pin_len_in = all_inputs.itemById('pin_len')
                if not (pin_diam_in.isValidExpression and pin_len_in.isValidExpression):
                    pin_ok = False
                else:
                    pin_ok = (pin_diam_in.value > 1e-4) and (pin_len_in.value > 1e-4)

            args.areInputsValid = bool(csv_ok and diam_ok and height_ok and pin_ok)
        except:
            args.areInputsValid = False


class PreviewHandler(adsk.core.CommandEventHandler):
    def notify(self, args):
        try:
            inputs = args.command.commandInputs
            if inputs.itemById('preview').value:
                generate_electrodes(inputs, is_preview=True)
        except:
            pass  # Do not interrupt interactive editing on transient preview errors


class ExecuteHandler(adsk.core.CommandEventHandler):
    def notify(self, args):
        try:
            summary = generate_electrodes(args.command.commandInputs, is_preview=False)
            if summary:
                _ui.messageBox(summary, 'EIT Electrode Import Complete')
        except:
            _ui.messageBox('Failed:\n{}'.format(traceback.format_exc()), 'Import Error')


class DestroyHandler(adsk.core.CommandEventHandler):
    def notify(self, args):
        adsk.terminate()


# ==============================================================================
# Core Electrode & Pin Generation
# ==============================================================================
def read_electrodes_csv(csv_path):
    """Reads electrode configuration CSV: electrode_id, x, y, z, nx, ny, nz, board_id (coords in cm)."""
    electrodes = []
    if not csv_path or not os.path.isfile(csv_path):
        return electrodes

    with open(csv_path, 'r', encoding='utf-8') as f:
        reader = csv.reader(f)
        for row in reader:
            if not row or row[0].strip().startswith('#'):
                continue
            try:
                electrodes.append({
                    'id': int(float(row[0].strip())),
                    'x': float(row[1].strip()),
                    'y': float(row[2].strip()),
                    'z': float(row[3].strip()),
                    'nx': float(row[4].strip()),
                    'ny': float(row[5].strip()),
                    'nz': float(row[6].strip()),
                    'board': int(float(row[7].strip())),
                })
            except (ValueError, IndexError):
                continue
    return electrodes


def generate_electrodes(inputs, is_preview):
    design = adsk.fusion.Design.cast(_app.activeProduct)
    root_comp = design.rootComponent

    csv_path = inputs.itemById('csv_path').value
    electrodes = read_electrodes_csv(csv_path)
    if not electrodes:
        if not is_preview:
            raise RuntimeError(f'No valid electrode coordinates found in:\n{csv_path}')
        return None

    cfg_base_name = os.path.splitext(os.path.basename(csv_path))[0]

    # Read parameters (Fusion internal length unit is cm)
    y_up = (inputs.itemById('frame').selectedItem.index == 1)
    elec_diam = inputs.itemById('elec_diam').value
    elec_thick = inputs.itemById('elec_thick').value
    embed_depth = inputs.itemById('embed_depth').value
    create_pin = inputs.itemById('create_pin').value
    pin_diam = inputs.itemById('pin_diam').value
    pin_len = inputs.itemById('pin_len').value
    color_board = inputs.itemById('color_board').value
    fit_view = inputs.itemById('fit_view').value

    radius = elec_diam / 2.0
    pin_radius = pin_diam / 2.0

    # Create dedicated component in root component
    new_occ = root_comp.occurrences.addNewComponent(adsk.core.Matrix3D.create())
    comp = new_occ.component
    comp.name = f'Electrodes_{cfg_base_name}'

    board_apps = setup_board_appearances(design) if color_board else {}

    is_parametric = (design.designType == adsk.fusion.DesignTypes.ParametricDesignType)
    base_feature = None
    if is_parametric:
        base_feature = comp.features.baseFeatures.add()
        base_feature.startEdit()

    temp_brep = adsk.fusion.TemporaryBRepManager.get()
    created_bodies = []
    created_count = 0

    try:
        for e in electrodes:
            if y_up:
                px, py, pz = e['x'], e['z'], e['y']
                nx, ny, nz = e['nx'], e['nz'], e['ny']
            else:
                px, py, pz = e['x'], e['y'], e['z']
                nx, ny, nz = e['nx'], e['ny'], e['nz']

            n_len = math.sqrt(nx * nx + ny * ny + nz * nz)
            if n_len < 1e-6:
                nx, ny, nz = 1.0, 0.0, 0.0
            else:
                nx, ny, nz = nx / n_len, ny / n_len, nz / n_len

            pt_base = adsk.core.Point3D.create(
                px - nx * embed_depth,
                py - ny * embed_depth,
                pz - nz * embed_depth
            )
            pt_top = adsk.core.Point3D.create(
                px + nx * elec_thick,
                py + ny * elec_thick,
                pz + nz * elec_thick
            )

            cyl_body = temp_brep.createCylinderOrCone(pt_base, radius, pt_top, radius)

            if create_pin and cyl_body and pin_radius > 0 and pin_len > 0:
                try:
                    pt_pin_top = adsk.core.Point3D.create(
                        px + nx * (elec_thick + pin_len),
                        py + ny * (elec_thick + pin_len),
                        pz + nz * (elec_thick + pin_len)
                    )
                    pin_body = temp_brep.createCylinderOrCone(pt_top, pin_radius, pt_pin_top, pin_radius)
                    if pin_body:
                        temp_brep.booleanOperation(cyl_body, pin_body, adsk.fusion.BooleanTypes.UnionBooleanType)
                except:
                    pass

            if is_parametric and base_feature:
                new_body = comp.bRepBodies.add(cyl_body, base_feature)
            else:
                new_body = comp.bRepBodies.add(cyl_body)

            if new_body:
                new_body.name = f"Electrode_{e['id']:02d}_Board_{e['board']}"
                created_bodies.append((new_body, e['board']))
                created_count += 1
    finally:
        if is_parametric and base_feature:
            base_feature.finishEdit()

    if color_board:
        for b_body, b_id in created_bodies:
            app_to_apply = board_apps.get(b_id)
            if app_to_apply:
                try:
                    b_body.appearance = app_to_apply
                except:
                    pass

    if is_preview:
        return None

    if fit_view:
        vp = _app.activeViewport
        if vp:
            vp.fit()

    pin_summary = (
        f'Pin: Ø {pin_diam * 10:.2f} mm × {pin_len * 10:.2f} mm'
        if create_pin else 'Pin: Disabled'
    )
    return (
        f'Successfully created {created_count} electrode bodies!\n\n'
        f'Configuration: {cfg_base_name}\n'
        f'Component: {comp.name}\n'
        f'Disc: Ø {elec_diam * 10:.2f} mm | Outward: {elec_thick * 10:.2f} mm | Embed: {embed_depth * 10:.2f} mm\n'
        f'{pin_summary}\n'
        f'Color Coding:\n'
        f'  - Board 1: Blue\n'
        f'  - Board 2: Red\n'
        f'  - Board 3: Green\n'
        f'  - Board 4: Gold'
    )


def setup_board_appearances(design):
    """Creates or maps 4 distinctive color appearances for measurement boards 1-4."""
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
            base_names = ['Plastic - Matte (White)', 'Paint - Enamel Glossy (White)', 'Powder Coat - Rough (White)']
            for b_name in base_names:
                try:
                    base_app = mat_lib.appearances.itemByName(b_name)
                    if base_app:
                        new_app = design.appearances.addByCopy(base_app, name)
                        break
                except:
                    pass

        if new_app:
            try:
                col_prop = new_app.appearanceProperties.itemByName('Color')
                if col_prop:
                    col_prop.value = adsk.core.Color.create(rgb[0], rgb[1], rgb[2], 255)
            except:
                pass
            app_map[b_id] = new_app

    return app_map
