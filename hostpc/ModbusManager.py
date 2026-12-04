

import serial.tools.list_ports
from pymodbus.client import ModbusSerialClient
from PyQt6.QtCore import QObject, pyqtSignal


class ModbusManager(QObject):
    sig_log = pyqtSignal(str)
    sig_connected = pyqtSignal(bool)

    def __init__(self, motor_addr=101, crosspoint_addrs=None, parent=None):
        super().__init__(parent)
        self.motor_addr = motor_addr
        self.crosspoint_addrs = crosspoint_addrs if crosspoint_addrs is not None else [0, 1, 2, 3]
        self.client = None

    @staticmethod
    def scan_ports():
        return [port.device for port in serial.tools.list_ports.comports()]

    def open(self, port, baudrate):
        self.client = ModbusSerialClient(
            port=port,
            baudrate=baudrate,
            parity='N',
            stopbits=1,
            bytesize=8,
            timeout=1,
            retries=3
        )
        if self.client.connect():
            self.sig_connected.emit(True)
            self.sig_log.emit(f"Modbus serial connected on {port} @ {baudrate}")
            return True
        else:
            self.sig_log.emit(f"Failed to connect to {port}")
            return False

    def close(self):
        if self.client:
            self.client.close()
        self.client = None
        self.sig_connected.emit(False)
        self.sig_log.emit("Modbus serial disconnected")

    def motorSetPos(self, addr, m1_pos, m1_speed, m2_pos, m2_speed):
        values = [int(m1_pos), int(m1_speed), int(m2_pos), int(m2_speed)]
        result = self.client.write_registers(0x00, values, device_id=addr)
        return result

    def motorReset(self, addr):
        return self.motorSetPos(addr, 0, 0, 0, 0)

    def motorGetStatus(self, addr):
        result = self.client.read_holding_registers(0x04, count=1, device_id=addr)
        if not result.isError():
            return result.registers[0]
        self.sig_log.emit(f"motorGetStatus error: {result}")
        return None

    def CrossPointConnect(self, addr, X, Y):
        value = (int(X) << 8) | int(Y)
        result = self.client.write_register(0x0000, value, device_id=addr)
        return result

    def CrossPointReset(self, addr):
        result = self.client.write_register(0x0000, 0xFFFF, device_id=addr)
        return result