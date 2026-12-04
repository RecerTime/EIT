import sys

from PyQt6 import QtCore
from PyQt6.QtWidgets import QApplication, QMainWindow, QFileDialog, QMessageBox

from ModbusManager import ModbusManager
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

    def __init__(self, parent=None):
        super(MyWindow, self).__init__(parent)
        self.setupUi(self)

        self.widget.arrowVisible(True)

        self.logger = Qlog()

        self._serial_connected = False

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

        self.control.sig_serial_done.connect(self._on_serial_connected)
        self.control.sig_pattern_loaded.connect(self._on_pattern_loaded)

        self.Initanalog.clicked.connect(self.control.ad_init)
        self.Deinitanalog.clicked.connect(self.control.ad_deinit)
        self.start_btn.clicked.connect(self.control.start_measurement)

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

        self.control.UIupdate.connect(self.sigCommand_handle)
        self.control.sig_log.connect(self.log)
        self.control.sig_ad_status.connect(self._on_ad_status)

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
