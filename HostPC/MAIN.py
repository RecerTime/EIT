import html
import sys

from PyQt6 import QtCore, QtGui
from PyQt6.QtWidgets import (
    QApplication,
    QCheckBox,
    QDoubleSpinBox,
    QFileDialog,
    QGroupBox,
    QLabel,
    QMainWindow,
    QMessageBox,
)

from ModbusManager import ModbusManager
from AD_coherent import MAX_WAVE_AMP_V
from interface import Ui_MainWindow
from Qlog import Qlog
from control import Control


class MyWindow(QMainWindow, Ui_MainWindow):

    sig_serial_open = QtCore.pyqtSignal(str, int)
    sig_serial_close = QtCore.pyqtSignal()
    sig_set_pattern_csv = QtCore.pyqtSignal(str)
    sig_use_default_pattern = QtCore.pyqtSignal()
    sig_set_use_stepper = QtCore.pyqtSignal(bool)
    sig_set_boards = QtCore.pyqtSignal(int)
    sig_set_elec_per_board = QtCore.pyqtSignal(int)
    sig_set_electrode_limits = QtCore.pyqtSignal(bool, float, float, float)
    sig_start_measurement = QtCore.pyqtSignal()

    def __init__(self, parent=None):
        super(MyWindow, self).__init__(parent)
        self.setupUi(self)

        self.widget.arrowVisible(True)

        self.logger = Qlog()

        self._serial_connected = False
        self._excluded_electrodes: list[int] = []

        self._setup_limit_controls()

        self._scan_serial_ports()
        self.serial_list_cb.installEventFilter(self)
        self.serial_start_btn.clicked.connect(self._toggle_serial)

        self.button_pathselect.clicked.connect(self.savelog)

        self.worker_thread = QtCore.QThread()
        self.control = Control(self.logger)
        self.control.moveToThread(self.worker_thread)
        self.worker_thread.start()

        self.sig_serial_open.connect(self.control.serial_open)
        self.sig_serial_close.connect(self.control.serial_close)
        self.sig_set_pattern_csv.connect(self.control.set_pattern_csv)
        self.sig_use_default_pattern.connect(self.control.set_default_pattern)
        self.sig_set_use_stepper.connect(self.control.set_use_stepper)
        self.sig_set_boards.connect(self.control.set_measurement_boards)
        self.sig_set_elec_per_board.connect(self.control.set_elec_per_board)
        self.sig_set_electrode_limits.connect(self.control.set_electrode_limits)
        self.sig_start_measurement.connect(self.control.start_measurement)

        self.control.sig_serial_done.connect(self._on_serial_connected)
        self.control.sig_pattern_loaded.connect(self._on_pattern_loaded)
        self.control.sig_electrode_excluded.connect(self._on_electrode_excluded)
        self.control.sig_excluded_reset.connect(self._on_excluded_reset)

        self.Initanalog.clicked.connect(self.control.ad_init)
        self.Deinitanalog.clicked.connect(self.control.ad_deinit)
        self.start_btn.clicked.connect(self._on_start_clicked)

        self.button_pattern_pathselect.clicked.connect(self._select_pattern_file)
        self.textbox_pattern_filepath.editingFinished.connect(self._on_pattern_path_edited)
        self.radioButton_pattern_csv.toggled.connect(self._on_pattern_mode_toggled)
        self.radioButton_motor_on.toggled.connect(self._on_stepper_toggled)
        self.spinBox_boards.valueChanged.connect(self._on_boards_changed)
        self.spinBox_elec_per_board.valueChanged.connect(self._on_elec_per_board_changed)

        # Sync initial GUI values with Control defaults
        self.radioButton_motor_off.setChecked(not self.control.use_stepper)
        self.radioButton_motor_on.setChecked(self.control.use_stepper)
        self.spinBox_boards.setValue(self.control.measurement_boards)
        self.spinBox_elec_per_board.setValue(self.control.elec_per_board)
        self.widget.setConfig(self.control.measurement_boards, self.control.elec_per_board)

        # Sync initial electrode limit controls with Qad defaults
        self._sync_limits_from_ad()
        self.check_limits_enabled.toggled.connect(self._on_limits_changed)
        self.spin_ref_max.valueChanged.connect(self._on_limits_changed)
        self.spin_rms_min.valueChanged.connect(self._on_limits_changed)
        self.spin_rms_max.valueChanged.connect(self._on_limits_changed)

        self.control.UIupdate.connect(self.sigCommand_handle)
        self.control.sig_log.connect(self.log)
        self.control.sig_ad_status.connect(self._on_ad_status)

    def _setup_limit_controls(self):
        """Build pre-measurement bad-electrode limit controls cleanly below Hardware Configuration."""
        self.setMinimumSize(QtCore.QSize(850, 810))
        self.setMaximumSize(QtCore.QSize(850, 810))
        self.resize(850, 810)

        # Expand logbox and tighten Hardware Configuration box to make room without overlaps
        self.logbox.setGeometry(QtCore.QRect(52, 395, 307, 355))
        self.groupBox_hw_config.setGeometry(QtCore.QRect(390, 462, 415, 96))
        self.label_boards.setGeometry(QtCore.QRect(16, 26, 180, 26))
        self.spinBox_boards.setGeometry(QtCore.QRect(210, 26, 80, 26))
        self.label_elec_per_board.setGeometry(QtCore.QRect(16, 60, 180, 26))
        self.spinBox_elec_per_board.setGeometry(QtCore.QRect(210, 60, 80, 26))

        self.start_btn.setGeometry(QtCore.QRect(390, 710, 110, 40))
        self.progressBar.setGeometry(QtCore.QRect(515, 710, 290, 40))

        self.groupBox_limits = QGroupBox("Bad-Electrode Limits (Auto-Exclude)", parent=self.centralwidget)
        self.groupBox_limits.setGeometry(QtCore.QRect(390, 566, 415, 134))
        group_font = QtGui.QFont("Segoe UI", 10)
        self.groupBox_limits.setFont(group_font)

        self.check_limits_enabled = QCheckBox("Enable live bad-electrode exclusion", parent=self.groupBox_limits)
        self.check_limits_enabled.setGeometry(QtCore.QRect(14, 24, 380, 22))
        self.check_limits_enabled.setChecked(True)

        lbl_ref = QLabel("Ref Max (V):", parent=self.groupBox_limits)
        lbl_ref.setGeometry(QtCore.QRect(14, 52, 92, 24))

        self.spin_ref_max = QDoubleSpinBox(parent=self.groupBox_limits)
        self.spin_ref_max.setGeometry(QtCore.QRect(110, 52, 86, 24))
        self.spin_ref_max.setRange(0.0, MAX_WAVE_AMP_V)
        self.spin_ref_max.setDecimals(3)
        self.spin_ref_max.setSingleStep(0.01)
        self.spin_ref_max.setSpecialValueText("Off")
        self.spin_ref_max.setToolTip(
            f"Max allowed drive reference voltage (0–{MAX_WAVE_AMP_V:.1f} V) at highest frequency. Set 0 to disable."
        )

        lbl_hint = QLabel(f"(0 = Off, max {MAX_WAVE_AMP_V:.1f} V)", parent=self.groupBox_limits)
        lbl_hint.setGeometry(QtCore.QRect(204, 52, 200, 24))
        lbl_hint.setStyleSheet("color: #666666; font-size: 9pt;")

        lbl_rms_min = QLabel("RMS Min (mV):", parent=self.groupBox_limits)
        lbl_rms_min.setGeometry(QtCore.QRect(14, 82, 94, 24))

        max_rms_mv = MAX_WAVE_AMP_V * 1e3
        self.spin_rms_min = QDoubleSpinBox(parent=self.groupBox_limits)
        self.spin_rms_min.setGeometry(QtCore.QRect(110, 82, 86, 24))
        self.spin_rms_min.setRange(0.0, max_rms_mv)
        self.spin_rms_min.setDecimals(3)
        self.spin_rms_min.setSingleStep(0.01)
        self.spin_rms_min.setSpecialValueText("Off")
        self.spin_rms_min.setToolTip(
            f"Min allowed differential RMS (0–{max_rms_mv:.0f} mV) at highest frequency. Set 0 to disable."
        )

        lbl_rms_max = QLabel("RMS Max (mV):", parent=self.groupBox_limits)
        lbl_rms_max.setGeometry(QtCore.QRect(204, 82, 102, 24))

        self.spin_rms_max = QDoubleSpinBox(parent=self.groupBox_limits)
        self.spin_rms_max.setGeometry(QtCore.QRect(310, 82, 90, 24))
        self.spin_rms_max.setRange(0.0, max_rms_mv)
        self.spin_rms_max.setDecimals(3)
        self.spin_rms_max.setSingleStep(0.05)
        self.spin_rms_max.setSpecialValueText("Off")
        self.spin_rms_max.setToolTip(
            f"Max allowed differential RMS (0–{max_rms_mv:.0f} mV) at highest frequency. Set 0 to disable."
        )

        self.label_excluded_status = QLabel("Excluded: None", parent=self.groupBox_limits)
        self.label_excluded_status.setGeometry(QtCore.QRect(14, 109, 386, 20))
        self.label_excluded_status.setStyleSheet("color: #444444; font-size: 9pt;")

    def _sync_limits_from_ad(self):
        ad = self.control.ad
        enabled = bool(getattr(ad, "limits_enabled", True))
        ref_max = float(getattr(ad, "ref_max_v", 0.16) or 0.0)
        rms_min = float(getattr(ad, "rms_min_mv", 0.0) or 0.0)
        rms_max = float(getattr(ad, "rms_max_mv", 1.0) or 0.0)

        self.check_limits_enabled.setChecked(enabled)
        self.spin_ref_max.setValue(ref_max)
        self.spin_rms_min.setValue(rms_min)
        self.spin_rms_max.setValue(rms_max)
        self._update_limit_spinbox_enabled(enabled)

    def _update_limit_spinbox_enabled(self, enabled: bool):
        self.spin_ref_max.setEnabled(enabled)
        self.spin_rms_min.setEnabled(enabled)
        self.spin_rms_max.setEnabled(enabled)

    def _emit_current_limits(self):
        self.spin_ref_max.interpretText()
        self.spin_rms_min.interpretText()
        self.spin_rms_max.interpretText()
        enabled = self.check_limits_enabled.isChecked()
        self._update_limit_spinbox_enabled(enabled)
        self.sig_set_electrode_limits.emit(
            enabled,
            float(self.spin_ref_max.value()),
            float(self.spin_rms_min.value()),
            float(self.spin_rms_max.value()),
        )

    def _on_limits_changed(self, *_):
        self._emit_current_limits()

    def _on_start_clicked(self):
        self._emit_current_limits()
        self.sig_start_measurement.emit()

    def _on_excluded_reset(self):
        self._excluded_electrodes.clear()
        self.label_excluded_status.setText("Excluded: None")
        self.label_excluded_status.setStyleSheet("color: #444444; font-size: 9pt;")
        self.statusbar.clearMessage()

    def _on_electrode_excluded(self, elec: int, reason: str):
        if elec not in self._excluded_electrodes:
            self._excluded_electrodes.append(elec)
            self._excluded_electrodes.sort()

        plain_msg = (
            f"[ELECTRODE REMOVED] Electrode {elec} excluded from remaining measurements ({reason})"
        )
        self.logbox.append(
            f'<span style="color:#C62828; font-weight:bold;">{html.escape(plain_msg)}</span>'
        )
        if self.logger.log_path is not None:
            self.logger.writeLog(plain_msg)

        excl_list = ", ".join(str(e) for e in self._excluded_electrodes)
        self.label_excluded_status.setText(
            f"Excluded ({len(self._excluded_electrodes)}): [{excl_list}]"
        )
        self.label_excluded_status.setStyleSheet(
            "color: #C62828; font-weight: bold; font-size: 9pt;"
        )
        self.statusbar.showMessage(f"Removed Electrode {elec}: {reason}", 10000)

    def _on_ad_status(self, initialized):
        if initialized:
            self.led_ad.setColor("green")
        else:
            self.led_ad.setColor("red")

    def log(self, msg):
        self.logbox.append(msg)
        if self.logger.log_path is not None:
            self.logger.writeLog(msg)

    def savelog(self):
        logpath = QFileDialog.getExistingDirectory(self, 'Save File')
        self.textbox_filepath.setText(logpath)
        self.logger.selectDir(logpath)
        self.log('Set log path to "' + logpath + '"')

    def _select_pattern_file(self):
        import os
        default_dir = os.path.abspath(os.path.join(
            os.path.dirname(__file__), '..', 'Forearm_Reconstruction', 'electrode_placements', 'patterns'
        ))
        start_dir = default_dir if os.path.isdir(default_dir) else ''
        filepath, _ = QFileDialog.getOpenFileName(self, 'Select Pattern CSV File', start_dir, 'CSV Files (*.csv);;All Files (*)')
        if filepath:
            self.textbox_pattern_filepath.setText(filepath)
            self.sig_set_pattern_csv.emit(filepath)

    def _on_pattern_path_edited(self):
        if self.radioButton_pattern_csv.isChecked():
            filepath = self.textbox_pattern_filepath.text().strip()
            if filepath:
                self.sig_set_pattern_csv.emit(filepath)

    def _on_pattern_mode_toggled(self, use_csv: bool):
        if use_csv:
            filepath = self.textbox_pattern_filepath.text().strip()
            if filepath:
                self.sig_set_pattern_csv.emit(filepath)
            else:
                self.led_pattern.setColor("black")
        else:
            self.sig_use_default_pattern.emit()

    def _on_pattern_loaded(self, ok: bool, count: int):
        if ok:
            self.led_pattern.setColor("green")
        else:
            self.led_pattern.setColor("red")

    def _on_stepper_toggled(self, checked: bool):
        self.sig_set_use_stepper.emit(checked)

    def _on_boards_changed(self, boards: int):
        self.sig_set_boards.emit(boards)
        self.widget.setConfig(boards, self.spinBox_elec_per_board.value())

    def _on_elec_per_board_changed(self, elec_per_board: int):
        self.sig_set_elec_per_board.emit(elec_per_board)
        self.widget.setConfig(self.spinBox_boards.value(), elec_per_board)

    def controlcmd(self, in1, in2, out1, out2):
        self.widget.setActiveElectrodes(in1, in2, out1, out2)

    def sigCommand_handle(self, cnt, motor1_pos, motor2_pos, inj_up, inj_down, meas_up, meas_down, percent, row, column, rms):
        self.controlcmd(inj_up, inj_down, meas_up, meas_down)
        self.progressBar.setValue(percent)

    def _scan_serial_ports(self):
        self.serial_list_cb.clear()
        ports = ModbusManager.scan_ports()
        self.serial_list_cb.addItems(ports)

    def _toggle_serial(self):
        if self._serial_connected:
            self.sig_serial_close.emit()
            return
        port = self.serial_list_cb.currentText()
        baudrate_text = self.serial_baudrate_tb.text()
        try:
            baudrate = int(baudrate_text)
            if baudrate <= 0:
                raise ValueError
        except ValueError:
            QMessageBox.warning(self, "Error", f"Invalid baud rate: {baudrate_text}")
            return
        self.sig_serial_open.emit(port, baudrate)

    def _on_serial_connected(self, connected):
        self._serial_connected = connected
        if connected:
            self.serial_led.setColor("green")
            self.serial_start_btn.setText("Stop")
        else:
            self.serial_led.setColor("red")
            self.serial_start_btn.setText("Start")

    def eventFilter(self, obj, event):
        if obj == self.serial_list_cb and event.type() == QtCore.QEvent.Type.MouseButtonPress:
            self._scan_serial_ports()
        return super().eventFilter(obj, event)


if __name__ == "__main__":
    app = QApplication(sys.argv)
    window = MyWindow()
    window.show()
    sys.exit(app.exec())
