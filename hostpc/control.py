import time
import traceback
import csv
from typing import Optional

from PyQt6.QtCore import QObject, pyqtSignal

#from AD import Qad
from AD_coherent import Qad

from MeasurementTimer import MeasurementTimer
from ModbusManager import ModbusManager

class Control(QObject):
    measurement_boards = 2
    elec_per_board = 16
    use_stepper = True

    UIupdate = pyqtSignal(int, int, int, int, int, int, int, int, int, int, float)
    # count, motor1_pos, motor2_pos, inj_up, inj_down, meas_up, meas_down, percent, row, column, rms

    sig_log = pyqtSignal(str)
    sig_ad_status = pyqtSignal(bool)
    sig_serial_done = pyqtSignal(bool)
    sig_pattern_loaded = pyqtSignal(bool, int)

    def __init__(self, logger, parent=None, csv_filepath: Optional[str] = None):
        super().__init__(parent)
        self.logger = logger

        self.csv_filepath: Optional[str] = csv_filepath
        self.base_measure_total: int = 0
        self.measure_total: int = 0
        self.measuremet_dicts: dict[tuple[int, int], list[tuple[int, int]]] = {}
        self.using_csv: bool = False

        self.modbus = ModbusManager(motor_addr=101, crosspoint_addrs=[0, 1, 2, 3])
        self.modbus.sig_log.connect(self.sig_log)
        self.modbus.sig_connected.connect(self.sig_serial_done)

        self.ad = Qad()
        self.ad.sig_msg.connect(self.sig_log)

        self.position_up   = [666, 666, 666, 333, 0]
        self.position_down = [0, 666, 333, 333, 0]

        if not self.csv_measuremet(csv_filepath):
            self.default_measuremet()

    def csv_measuremet(self, csv_filepath: Optional[str]) -> bool:
        if not csv_filepath:
            return False

        try:
            measure_total = 0
            measuremet_dicts: dict[tuple[int, int], list[tuple[int, int]]] = {}
            with open(csv_filepath, mode="r", newline="", encoding="utf-8") as f:
                reader = csv.DictReader(f)
                for row in reader:
                    stim_key = (int(row["src_elec"]), int(row["snk_elec"]))
                    meas_pair = (int(row["meas_pos_elec"]), int(row["meas_neg_elec"]))
                    measuremet_dicts.setdefault(stim_key, []).append(meas_pair)
                    measure_total += 1

            if measure_total == 0:
                return False

            self.csv_filepath = csv_filepath
            self.measuremet_dicts = measuremet_dicts
            self.base_measure_total = measure_total
            self.measure_total = measure_total * len(self.position_up) if self.use_stepper else measure_total
            self.using_csv = True
            return True
        except Exception as e:
            self.sig_log.emit(f"Failed to load control CSV '{csv_filepath}': {e}")
            return False

    def set_pattern_csv(self, csv_filepath: str):
        ok = self.csv_measuremet(csv_filepath)
        self.sig_pattern_loaded.emit(ok, self.measure_total if ok else 0)
        if ok:
            self.sig_log.emit(f"Loaded control CSV ({self.measure_total} measurements): {csv_filepath}")

    def set_default_pattern(self):
        self.csv_filepath = None
        self.default_measuremet()
        self.sig_log.emit(f"Switched to default pattern ({self.measure_total} measurements)")

    def set_use_stepper(self, enabled: bool):
        self.use_stepper = bool(enabled)
        if self.base_measure_total > 0:
            self.measure_total = self.base_measure_total * len(self.position_up) if self.use_stepper else self.base_measure_total
        self.sig_log.emit(f"use_stepper set to {self.use_stepper}")

    def set_measurement_boards(self, boards: int):
        self.measurement_boards = max(1, int(boards))
        if not self.using_csv:
            self.default_measuremet()
        self.sig_log.emit(f"measurement_boards set to {self.measurement_boards}")

    def set_elec_per_board(self, elec_per_board: int):
        self.elec_per_board = max(1, int(elec_per_board))
        if not self.using_csv:
            self.default_measuremet()
        self.sig_log.emit(f"elec_per_board set to {self.elec_per_board}")

    def _elec_to_board_pin(self, elec: int) -> tuple[int, int]:
        if self.use_stepper:
            return (elec - 1) // self.elec_per_board, (elec - 1) % self.elec_per_board
        return (elec - 1) % self.measurement_boards, (elec - 1) // self.measurement_boards

    def default_measuremet(self):
        n_boards = max(1, int(self.measurement_boards))
        n_epb = max(1, int(self.elec_per_board))
        total_elec = n_boards * n_epb

        if total_elec >= 32:
            # Optimal 45 deg (+2 step) cross-layer injection and 337.5 deg (-1 step) cross-layer measurement
            # Upper ring: 1..16 (Board 1 / addr 0), Lower ring: 17..32 (Board 2 / addr 1)
            injseq_up = list(range(1, 17))
            injseq_down = list(range(19, 33)) + list(range(17, 19))
            measureseq_up = list(range(1, 17))
            measureseq_down = [32] + list(range(17, 32))
        else:
            half = max(1, total_elec // 2)
            upper = list(range(1, half + 1))
            lower = list(range(half + 1, 2 * half + 1))
            inj_shift = 2 % half
            meas_shift = (-1) % half
            injseq_up = upper
            injseq_down = lower[inj_shift:] + lower[:inj_shift]
            measureseq_up = upper
            measureseq_down = lower[meas_shift:] + lower[:meas_shift]

        self.measuremet_dicts = {}
        self.measure_total = 0
        for up, down in zip(injseq_up, injseq_down):
            stim_key = (up, down)
            self.measuremet_dicts[stim_key] = []
            for meas_up, meas_down in zip(measureseq_up, measureseq_down):
                if meas_up in (up, down) or meas_down in (up, down):
                    continue
                self.measuremet_dicts[stim_key].append((meas_up, meas_down))
                self.measure_total += 1

        if self.use_stepper:
            self.measure_total *= len(self.position_up)

        self.base_measure_total = self.measure_total // len(self.position_up) if (self.use_stepper and len(self.position_up) > 0) else self.measure_total
        self.using_csv = False
    
    def ad_init(self):
        self.ad.adinit()
        self.sig_ad_status.emit(True)

    def ad_deinit(self):
        self.ad.addeinit()
        self.sig_ad_status.emit(False)

    def serial_open(self, port, baudrate):
        ok = self.modbus.open(port, baudrate)
        self.sig_serial_done.emit(ok)

    def serial_close(self):
        self.modbus.close()
        self.sig_serial_done.emit(False)

    def start_measurement(self):
        if self.modbus.client is None:
            self.sig_log.emit("Error: Serial port not connected")
            return
        if not self.ad.is_initialized:
            self.sig_log.emit("Error: ad not initialized")
            return

        timer = MeasurementTimer(
            measure_total=self.measure_total,
            measurement_boards=self.measurement_boards,
            logger=self.logger,
            ad=self.ad,
        )

        try:
            cnt = 0
            positions = list(zip(self.position_up, self.position_down)) if self.use_stepper else [(0, 0)]

            with timer.csv_header():
                if self.using_csv and self.csv_filepath:
                    self.logger.writeMeasurementRow([self.csv_filepath])

                header_row = []
                for k in range(len(self.ad.exc_freqs)):
                    header_row.extend([f"freq{k}", f"rms{k}", f"ref{k}", f"phase{k}"])
                if header_row:
                    self.logger.writeMeasurementRow(header_row)

            last_motor_pos = None
            for pos_idx, (pos_up, pos_down) in enumerate(positions, start=1):
                self.sig_log.emit(f"Starting measurements for position {pos_idx}/{len(positions)}: (up={pos_up}, down={pos_down})")
                with timer.csv_header():
                    if pos_idx > 1:
                        self.logger.writeBlockGap(5)
                    if self.use_stepper:
                        self.logger.writePositionHeader(pos_idx, pos_up, pos_down)

                pending_stepper_s = 0.0
                if self.use_stepper and (pos_up, pos_down) != last_motor_pos:
                    t_step0 = time.perf_counter()
                    #Lower motor speed = faster movement??
                    self.modbus.motorSetPos(101, pos_up, 25, pos_down, 25)
                    t_deadline = t_step0 + 60.0
                    while self.modbus.motorGetStatus(101) != 0xFFFF:
                        if time.perf_counter() > t_deadline:
                            self.sig_log.emit(f"Warning: Stepper move to ({pos_up}, {pos_down}) timed out after 60s; continuing.")
                            break
                        time.sleep(0.1)
                    last_motor_pos = (pos_up, pos_down)
                    pending_stepper_s = time.perf_counter() - t_step0

                total_stims = len(self.measuremet_dicts)
                for stim_idx, ((inj_src, inj_snk), meas_list) in enumerate(self.measuremet_dicts.items(), start=1):
                    timer.begin_stim()
                    total_pairs = len(meas_list)
                    for pair_idx, (meas_pos, meas_neg) in enumerate(meas_list, start=1):
                        cnt += 1
                        percent = int(cnt / self.measure_total * 100) if self.measure_total else 0
                        timer.begin_row(cnt, pos_idx, stim_idx, pair_idx, inj_src, inj_snk, meas_pos, meas_neg)
                        if pending_stepper_s > 0.0 and timer._cur_row is not None:
                            timer._cur_row["stepper_s"] += pending_stepper_s
                            pending_stepper_s = 0.0

                        with timer.stage("modbus_reset"):
                            for addr in range(self.measurement_boards):
                                self.modbus.CrossPointReset(addr)

# TODO: Try set inject crosspoint only at injection change
                        with timer.stage("modbus_connect"):
                            src_board, src_pin = self._elec_to_board_pin(inj_src)
                            pos_board, pos_pin = self._elec_to_board_pin(meas_pos)
                            snk_board, snk_pin = self._elec_to_board_pin(inj_snk)
                            neg_board, neg_pin = self._elec_to_board_pin(meas_neg)
                            self.modbus.CrossPointConnect(src_board, src_pin, 1 - 1)
                            self.modbus.CrossPointConnect(pos_board, pos_pin, 7 - 1)
                            self.modbus.CrossPointConnect(snk_board, snk_pin, 3 - 1)
                            self.modbus.CrossPointConnect(neg_board, neg_pin, 5 - 1)

                        if meas_pos in (inj_src, inj_snk) or meas_neg in (inj_src, inj_snk):
                            result: list = []
                        else:
                            result = self.ad.adgetResult()
                            timer.record_ad_timing(self.ad)

                            with timer.stage("ui_emit"):
                                self.UIupdate.emit(
                                    cnt, pos_up, pos_down,
                                    inj_src, inj_snk, meas_pos, meas_neg,
                                    percent, stim_idx, pair_idx,
                                    float(result[1]) if len(result) > 1 else 0.0
                                )

                        with timer.stage("csv_write"):
                            self.logger.writeMeasurementRow(result)

                        pos_str = f"Pos {pos_idx}/{len(positions)} ({pos_up}, {pos_down}) | " if self.use_stepper else ""
                        timing_str = timer.format_row_inline()
                        with timer.stage("ui_emit"):
                            self.sig_log.emit(
                                f"[{cnt}/{self.measure_total} ({percent}%)] "
                                f"{pos_str}"
                                f"Stim {stim_idx}/{total_stims} (Inj+ {inj_src}, Inj- {inj_snk}) | "
                                f"Pair {pair_idx}/{total_pairs} (Meas+ {meas_pos}, Meas- {meas_neg}) | "
                                f"{timing_str}"
                            )
                        timer.finish_row()

                    with timer.csv_flush():
                        self.logger.flush()

                    stim_msg = timer.format_stim_progress(stim_idx, total_stims, cnt)
                    if stim_msg:
                        self.sig_log.emit(stim_msg)

            # Ensure all CSV rows are flushed to disk before post-scan motor homing
            with timer.csv_flush():
                self.logger.flush()

            if self.use_stepper:
                home_pos = (999, 0)
                if last_motor_pos != home_pos:
                    self.sig_log.emit(f"Returning rings to park position (up={home_pos[0]}, down={home_pos[1]})")
                    self.modbus.motorSetPos(101, home_pos[0], 25, home_pos[1], 25)
                    t_deadline = time.perf_counter() + 60.0
                    while self.modbus.motorGetStatus(101) != 0xFFFF:
                        if time.perf_counter() > t_deadline:
                            self.sig_log.emit("Warning: Post-scan motor return timed out after 60s.")
                            break
                        time.sleep(0.1)
        except Exception as e:
            self.sig_log.emit(f"Measurement error: {e}\n{traceback.format_exc()}")
        finally:
            with timer.csv_flush():
                self.logger.flush()
            report_text = timer.finalize_and_save()
            if report_text:
                self.sig_log.emit(report_text)