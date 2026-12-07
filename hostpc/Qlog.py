import csv
import json
import time
from pathlib import Path
from datetime import datetime


class Qlog:
    def __init__(self):
        self.base_dir = None     # The folder you pass to selectDir()
        self.current_dir = None  # The timestamped sub-folder
        self.log_path = None     # Path to log.txt
        self.csv_path = None     # Path to data.csv

        self._csv_file = None
        self._csv_writer = None
        self.resetTimingStats()

    def resetTimingStats(self):
        self.csv_serialize_s = 0.0
        self.csv_write_s = 0.0
        self.csv_flush_s = 0.0
        self.log_write_s = 0.0
        self.csv_rows_written = 0
        self.log_lines_written = 0

    def selectDir(self, folder_path: str):
        """
        Creates a subfolder inside folder_path named with current date/time,
        and inside that folder creates log.txt and data.csv.
        """
        # Base directory (user provided)
        self.base_dir = Path(folder_path)
        self.base_dir.mkdir(parents=True, exist_ok=True)

        self.creatfiles()

    def creatfiles(self):
        # Subfolder named by current time and date
        timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
        self.current_dir = self.base_dir / timestamp
        self.current_dir.mkdir(parents=True, exist_ok=True)

        # File paths
        self.log_path = self.current_dir / "log.txt"
        self.csv_path = self.current_dir / "data.csv"

        # Ensure log file exists
        self.log_path.touch(exist_ok=True)

        # Open the CSV once and keep it open; callers write into the
        # buffer and flush() pushes it to disk.
        if self._csv_file is not None:
            self._csv_file.close()
        self._csv_file = open(self.csv_path, "w", newline="", encoding="utf-8")
        self._csv_writer = csv.writer(self._csv_file)
        self.resetTimingStats()

    def writePositionHeader(self, pos_idx: int, pos_up, pos_down):
        """
        Write a one-cell header row identifying the electrode rack
        position block that follows: "Position {pos_idx}: {pos_up},{pos_down}".
        """
        if self._csv_writer is None:
            raise RuntimeError("csv file is not open. Call selectDir() first.")

        t0 = time.perf_counter()
        self._csv_writer.writerow([f"Position {pos_idx}: {pos_up},{pos_down}"])
        self.csv_write_s += time.perf_counter() - t0
        self.csv_rows_written += 1

    @staticmethod
    def _serialize_cell(v):
        """
        Serialize one measurement result into a single CSV cell string.
        v may be "" (skipped cell), a plain scalar, or a dict such as
        ad.Qad.adgetResult()'s {'rms', 'freq', 'amp', 'phase_diff'}
        (whose 'freq'/'amp'/'phase_diff' fields are numpy arrays).
        Dicts are serialized as JSON (arrays converted via .tolist()) so
        the cell can be parsed back with json.loads().
        """
        if v is None or (isinstance(v, str) and v == ""):
            return ""
        if isinstance(v, dict):
            clean = {k: (val.tolist() if hasattr(val, 'tolist') else val) for k, val in v.items()}
            return json.dumps(clean)
        return str(v)

    def writeMeasurementRow(self, values: list):
        """
        Write one row of measurement results (one injection pattern).
        Skipped measurement points should already be "" in values.
        """
        if self._csv_writer is None:
            raise RuntimeError("csv file is not open. Call selectDir() first.")

        t_ser0 = time.perf_counter()
        cells = [self._serialize_cell(v) for v in values]
        self.csv_serialize_s += time.perf_counter() - t_ser0

        t_wr0 = time.perf_counter()
        self._csv_writer.writerow(cells)
        self.csv_write_s += time.perf_counter() - t_wr0
        self.csv_rows_written += 1

    def writeBlockGap(self, n: int = 5):
        """
        Write n blank rows to separate position blocks.
        """
        if self._csv_writer is None:
            raise RuntimeError("csv file is not open. Call selectDir() first.")

        t0 = time.perf_counter()
        for _ in range(n):
            self._csv_writer.writerow([])
        self.csv_write_s += time.perf_counter() - t0
        self.csv_rows_written += n

    def flush(self):
        """
        Push the buffered CSV writes to disk without closing the file.
        """
        if self._csv_file:
            t0 = time.perf_counter()
            self._csv_file.flush()
            self.csv_flush_s += time.perf_counter() - t0

    def writeLog(self, text: str):
        """
        Append a line of text to log.txt.
        """
        if self.log_path is None:
            raise RuntimeError("log_path is not set. Call selectDir() first.")

        t0 = time.perf_counter()
        with self.log_path.open("a", encoding="utf-8") as f:
            f.write(text + "\n")
        self.log_write_s += time.perf_counter() - t0
        self.log_lines_written += 1

    def saveTimingReport(self, summary: dict, per_row_records: list[dict]):
        """
        Write timing_summary.json and timing_per_row.csv alongside data.csv and log.txt
        without altering data.csv format.
        """
        if self.current_dir is None:
            return None, None

        summary_path = self.current_dir / "timing_summary.json"
        per_row_path = self.current_dir / "timing_per_row.csv"

        with summary_path.open("w", encoding="utf-8") as f:
            json.dump(summary, f, indent=2)

        if per_row_records:
            fieldnames = list(per_row_records[0].keys())
            with per_row_path.open("w", newline="", encoding="utf-8") as f:
                writer = csv.DictWriter(f, fieldnames=fieldnames)
                writer.writeheader()
                writer.writerows(per_row_records)

        return summary_path, per_row_path





