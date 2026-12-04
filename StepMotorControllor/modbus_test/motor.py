import argparse
import logging
from pymodbus.client import ModbusSerialClient

# 配置日志只输出核心信息
logging.basicConfig(level=logging.INFO, format='%(levelname)s: %(message)s')


class ModbusDriver:
    """底层通信驱动"""

    def __init__(self, port, baudrate, slave_id):
        self.slave_id = slave_id
        self.client = ModbusSerialClient(
            port=port,
            baudrate=baudrate,
            timeout=0.5,
            retries=0
        )

    def connect(self):
        if not self.client.connect():
            logging.error(f"无法连接到串口: {self.client.params.port}")
            return False
        return True

    def disconnect(self):
        self.client.close()

    def write_multiple_registers(self, start_address, values):
        if not self.client.connected:
            return False
        result = self.client.write_registers(address=start_address, values=values, device_id=self.slave_id)
        if result.isError():
            logging.error(f"写入失败: {result}")
            return False
        return True


class DualMotorController:
    """业务逻辑层"""

    def __init__(self, driver: ModbusDriver, base_address=0x00):
        self.driver = driver
        self.base_address = base_address

    def set_motors(self, m1_pos: int, m1_vel: int, m2_pos: int, m2_vel: int):
        # 边界检查
        for name, val in [("M1位置", m1_pos), ("M1速度", m1_vel),
                          ("M2位置", m2_pos), ("M2速度", m2_vel)]:
            if not (0 <= val <= 65535):
                logging.error(f"{name} 的值 {val} 越界 (0-65535)")
                return False

        payload = [m1_pos, m1_vel, m2_pos, m2_vel]
        logging.info(f"发送 -> M1(位置:{m1_pos}, 速度:{m1_vel}) | M2(位置:{m2_pos}, 速度:{m2_vel})")
        return self.driver.write_multiple_registers(self.base_address, payload)


def main():
    # ==========================================
    # 命令行参数解析配置
    # ==========================================
    parser = argparse.ArgumentParser(description="双电机 Modbus 控制终端工具")

    # 必填参数（位置和速度）
    parser.add_argument("m1_pos", type=int, help="电机1 目标位置 (0-65535)")
    parser.add_argument("m1_vel", type=int, help="电机1 目标速度 (0-65535)")
    parser.add_argument("m2_pos", type=int, help="电机2 目标位置 (0-65535)")
    parser.add_argument("m2_vel", type=int, help="电机2 目标速度 (0-65535)")

    # 可选参数（串口配置，带默认值）
    parser.add_argument("-p", "--port", type=str, default="COM3", help="串口号，默认 COM3 (Linux下如 /dev/ttyUSB0)")
    parser.add_argument("-b", "--baudrate", type=int, default=115200, help="波特率，默认 115200")
    parser.add_argument("-s", "--slave", type=int, default=1, help="Modbus 从站地址，默认 1")
    parser.add_argument("-a", "--address", type=int, default=0, help="寄存器起始地址，默认 0")

    # 解析终端输入的参数
    args = parser.parse_args()

    # ==========================================
    # 执行流程
    # ==========================================
    driver = ModbusDriver(port=args.port, baudrate=args.baudrate, slave_id=args.slave)
    motor_ctrl = DualMotorController(driver=driver, base_address=args.address)

    if driver.connect():
        try:
            success = motor_ctrl.set_motors(
                m1_pos=args.m1_pos,
                m1_vel=args.m1_vel,
                m2_pos=args.m2_pos,
                m2_vel=args.m2_vel
            )
            if success:
                logging.info("指令执行成功！")
        finally:
            driver.disconnect()


if __name__ == '__main__':
    main()