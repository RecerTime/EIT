import csv
import json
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

    def writePositionHeader(self, pos_idx: int, pos_up, pos_down):
        """
        Write a one-cell header row identifying the electrode rack
        position block that follows: "Position {pos_idx}: {pos_up},{pos_down}".
        """
        if self._csv_writer is None:
            raise RuntimeError("csv file is not open. Call selectDir() first.")

        self._csv_writer.writerow([f"Position {pos_idx}: {pos_up},{pos_down}"])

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

        self._csv_writer.writerow([self._serialize_cell(v) for v in values])

    def writeBlockGap(self, n: int = 5):
        """
        Write n blank rows to separate position blocks.
        """
        if self._csv_writer is None:
            raise RuntimeError("csv file is not open. Call selectDir() first.")

        for _ in range(n):
            self._csv_writer.writerow([])

    def flush(self):
        """
        Push the buffered CSV writes to disk without closing the file.
        """
        if self._csv_file:
            self._csv_file.flush()

    def writeLog(self, text: str):
        """
        Append a line of text to log.txt.
        """
        if self.log_path is None:
            raise RuntimeError("log_path is not set. Call selectDir() first.")

        with self.log_path.open("a", encoding="utf-8") as f:
            f.write(text + "\n")





