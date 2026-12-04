import time
from contextlib import contextmanager
from typing import Optional

import numpy as np


class MeasurementTimer:
    """Collects per-stage, per-row, and per-frequency timing metrics during an EIT scan
    and formats live progress readouts plus an end-of-run summary report."""

    def __init__(self, measure_total: int, measurement_boards: int, logger=None, ad=None):
        self.measure_total = int(measure_total)
        self.measurement_boards = int(measurement_boards)
        self.logger = logger
        self.ad = ad

        if self.logger is not None and hasattr(self.logger, "resetTimingStats"):
            self.logger.resetTimingStats()

        self.t_run0 = time.perf_counter()
        self.t_stim0 = self.t_run0
        self.csv_header_s = 0.0
        self.csv_flush_s = 0.0
        self.per_row_timings: list[dict] = []
        self.freq_totals: dict[float, dict[str, float]] = {}
        self.freq_counts: dict[float, int] = {}
        self.inj_same_count = 0
        self._prev_inj: Optional[tuple[int, int]] = None

        self._cur_row: Optional[dict] = None
        self._t_row0: float = 0.0

    @contextmanager
    def csv_header(self):
        t0 = time.perf_counter()
        try:
            yield
        finally:
            self.csv_header_s += time.perf_counter() - t0

    @contextmanager
    def csv_flush(self):
        t0 = time.perf_counter()
        try:
            yield
        finally:
            self.csv_flush_s += time.perf_counter() - t0

    def begin_stim(self):
        self.t_stim0 = time.perf_counter()

    def begin_row(
        self,
        meas_idx: int,
        pos_idx: int,
        stim_idx: int,
        pair_idx: int,
        inj_src: int,
        inj_snk: int,
        meas_pos: int,
        meas_neg: int,
    ):
        self._t_row0 = time.perf_counter()
        if self._prev_inj == (inj_src, inj_snk):
            self.inj_same_count += 1
        self._prev_inj = (inj_src, inj_snk)

        self._cur_row = {
            "meas_idx": meas_idx,
            "pos_idx": pos_idx,
            "stim_idx": stim_idx,
            "pair_idx": pair_idx,
            "inj_src": inj_src,
            "inj_snk": inj_snk,
            "meas_pos": meas_pos,
            "meas_neg": meas_neg,
            "stepper_s": 0.0,
            "modbus_reset_s": 0.0,
            "modbus_connect_s": 0.0,
            "mux_settle_s": 0.0,
            "awg_config_s": 0.0,
            "tone_settle_s": 0.0,
            "adc_capture_s": 0.0,
            "usb_transfer_s": 0.0,
            "dsp_demod_s": 0.0,
            "csv_write_s": 0.0,
            "ui_emit_s": 0.0,
        }

    @contextmanager
    def stage(self, name: str):
        t0 = time.perf_counter()
        try:
            yield
        finally:
            dt = time.perf_counter() - t0
            if self._cur_row is not None:
                key = f"{name}_s"
                self._cur_row[key] = self._cur_row.get(key, 0.0) + dt

    def record_ad_timing(self, ad=None):
        ad_obj = ad if ad is not None else self.ad
        if self._cur_row is None or ad_obj is None:
            return
        ad_t = getattr(ad_obj, "last_timing", {}) or {}
        for k in (
            "mux_settle_s",
            "awg_config_s",
            "tone_settle_s",
            "adc_capture_s",
            "usb_transfer_s",
            "dsp_demod_s",
        ):
            self._cur_row[k] += float(ad_t.get(k, 0.0))

        for pf in ad_t.get("per_freq", []):
            fk = float(pf["freq_hz"])
            acc = self.freq_totals.setdefault(
                fk,
                {
                    "awg_config_s": 0.0,
                    "tone_settle_s": 0.0,
                    "adc_capture_s": 0.0,
                    "usb_transfer_s": 0.0,
                    "dsp_demod_s": 0.0,
                },
            )
            for k_sub in acc:
                acc[k_sub] += float(pf.get(k_sub, 0.0))
            self.freq_counts[fk] = self.freq_counts.get(fk, 0) + 1

    def format_row_inline(self) -> str:
        if self._cur_row is None:
            return ""
        r = self._cur_row
        elapsed_ms = (time.perf_counter() - self._t_row0) * 1000.0
        mb_ms = (r["modbus_reset_s"] + r["modbus_connect_s"]) * 1000.0
        setl_ms = (r["mux_settle_s"] + r["tone_settle_s"]) * 1000.0
        acq_ms = (r["adc_capture_s"] + r["usb_transfer_s"] + r["awg_config_s"]) * 1000.0
        dsp_ms = r["dsp_demod_s"] * 1000.0
        csv_ms = r["csv_write_s"] * 1000.0
        return (
            f"{elapsed_ms:.1f}ms "
            f"(mb={mb_ms:.1f}, setl={setl_ms:.1f}, acq={acq_ms:.1f}, dsp={dsp_ms:.1f}, csv={csv_ms:.2f})"
        )

    def finish_row(self):
        if self._cur_row is None:
            return
        r = self._cur_row
        row_total_s = time.perf_counter() - self._t_row0
        stage_keys = (
            "stepper_s",
            "modbus_reset_s",
            "modbus_connect_s",
            "mux_settle_s",
            "awg_config_s",
            "tone_settle_s",
            "adc_capture_s",
            "usb_transfer_s",
            "dsp_demod_s",
            "csv_write_s",
            "ui_emit_s",
        )
        accounted_s = sum(r[k] for k in stage_keys)
        other_s = max(0.0, row_total_s - accounted_s)

        self.per_row_timings.append(
            {
                "meas_idx": r["meas_idx"],
                "pos_idx": r["pos_idx"],
                "stim_idx": r["stim_idx"],
                "pair_idx": r["pair_idx"],
                "inj_src": r["inj_src"],
                "inj_snk": r["inj_snk"],
                "meas_pos": r["meas_pos"],
                "meas_neg": r["meas_neg"],
                "total_ms": round(row_total_s * 1000.0, 3),
                "stepper_ms": round(r["stepper_s"] * 1000.0, 3),
                "modbus_reset_ms": round(r["modbus_reset_s"] * 1000.0, 3),
                "modbus_connect_ms": round(r["modbus_connect_s"] * 1000.0, 3),
                "mux_settle_ms": round(r["mux_settle_s"] * 1000.0, 3),
                "awg_config_ms": round(r["awg_config_s"] * 1000.0, 3),
                "tone_settle_ms": round(r["tone_settle_s"] * 1000.0, 3),
                "adc_capture_ms": round(r["adc_capture_s"] * 1000.0, 3),
                "usb_transfer_ms": round(r["usb_transfer_s"] * 1000.0, 3),
                "dsp_demod_ms": round(r["dsp_demod_s"] * 1000.0, 3),
                "csv_write_ms": round(r["csv_write_s"] * 1000.0, 3),
                "ui_emit_ms": round(r["ui_emit_s"] * 1000.0, 3),
                "other_ms": round(other_s * 1000.0, 3),
            }
        )
        self._cur_row = None

    def format_stim_progress(self, stim_idx: int, total_stims: int, cnt: int, every_n: int = 10) -> Optional[str]:
        if stim_idx % every_n != 0 and stim_idx != total_stims:
            return None
        elapsed_s = time.perf_counter() - self.t_run0
        rate_ms = (elapsed_s / cnt) * 1000.0 if cnt > 0 else 0.0
        rem_s = (elapsed_s / cnt) * max(0, self.measure_total - cnt) if cnt > 0 else 0.0
        stim_dt_s = time.perf_counter() - self.t_stim0
        return (
            f"[Timing] Stim {stim_idx}/{total_stims} done in {stim_dt_s:.2f}s | "
            f"Elapsed: {elapsed_s:.1f}s | Avg: {rate_ms:.1f} ms/meas | ETA: {rem_s / 60.0:.2f} min"
        )

    def finalize_and_save(self) -> Optional[str]:
        total_wall_s = time.perf_counter() - self.t_run0
        n_rows = len(self.per_row_timings)
        if n_rows == 0 or total_wall_s <= 0:
            return None

        stage_defs = [
            ("stepper_ms", "Stepper motor move & wait"),
            ("modbus_reset_ms", f"Modbus CrossPointReset (x{self.measurement_boards} boards)"),
            ("modbus_connect_ms", "Modbus CrossPointConnect (x4 pins)"),
            ("mux_settle_ms", "AD mux_settle sleep"),
            ("awg_config_ms", "AD AWG configure & cold stop"),
            ("tone_settle_ms", "AD tone_settle sleep (all freqs)"),
            ("adc_capture_ms", "AD ADC hardware frame capture"),
            ("usb_transfer_ms", "AD USB buffer read & Python copy"),
            ("dsp_demod_ms", "AD DSP demodulation (DFT/DLIA)"),
            ("csv_write_ms", "CSV row serialize & write"),
            ("ui_emit_ms", "Qt UI & log signal emit"),
            ("other_ms", "Loop / Python overhead"),
        ]

        stages_summary = {}
        lines = [
            "",
            "=" * 88,
            f"MEASUREMENT TIMING SUMMARY ({n_rows}/{self.measure_total} rows in {total_wall_s:.2f} s = {total_wall_s / 60.0:.2f} min)",
            "=" * 88,
            f"{'Stage':<36} {'Total(s)':>9} {'Share':>7} {'Mean(ms)':>9} {'Med(ms)':>9} {'P95(ms)':>9} {'Max(ms)':>9}",
            "-" * 88,
        ]

        sum_rows_s = 0.0
        for key, label in stage_defs:
            arr = np.array([r[key] for r in self.per_row_timings], dtype=float)
            tot_s = float(arr.sum()) / 1000.0
            sum_rows_s += tot_s
            pct = 100.0 * tot_s / total_wall_s
            mean_v = float(arr.mean())
            med_v = float(np.median(arr))
            p95_v = float(np.percentile(arr, 95))
            max_v = float(arr.max())
            stages_summary[key] = {
                "label": label,
                "total_s": round(tot_s, 4),
                "pct_of_wall": round(pct, 2),
                "mean_ms": round(mean_v, 3),
                "median_ms": round(med_v, 3),
                "p95_ms": round(p95_v, 3),
                "max_ms": round(max_v, 3),
            }
            lines.append(
                f"{label:<36} {tot_s:>9.3f} {pct:>6.2f}% {mean_v:>9.2f} {med_v:>9.2f} {p95_v:>9.2f} {max_v:>9.2f}"
            )

        csv_bookend_s = self.csv_header_s + self.csv_flush_s
        untracked_wall_s = max(0.0, total_wall_s - sum_rows_s - csv_bookend_s)
        lines.append(
            f"{'CSV header + final disk flush':<36} {csv_bookend_s:>9.3f} {100.0 * csv_bookend_s / total_wall_s:>6.2f}%"
            f" {'-':>9} {'-':>9} {'-':>9} {'-':>9}"
        )
        if untracked_wall_s >= 0.001:
            lines.append(
                f"{'Outer setup / teardown':<36} {untracked_wall_s:>9.3f} {100.0 * untracked_wall_s / total_wall_s:>6.2f}%"
                f" {'-':>9} {'-':>9} {'-':>9} {'-':>9}"
            )

        tot_arr = np.array([r["total_ms"] for r in self.per_row_timings], dtype=float)
        lines.append("-" * 88)
        lines.append(
            f"{'TOTAL PER MEASUREMENT':<36} {total_wall_s:>9.3f} {'100.00%':>7} "
            f"{float(tot_arr.mean()):>9.2f} {float(np.median(tot_arr)):>9.2f} "
            f"{float(np.percentile(tot_arr, 95)):>9.2f} {float(tot_arr.max()):>9.2f}"
        )

        per_freq_summary = []
        if self.freq_totals:
            lines.append("-" * 88)
            lines.append(
                f"{'Per-Frequency AD Breakdown':<24} {'Settle(ms)':>11} {'Capture(ms)':>12} "
                f"{'USB+Copy(ms)':>13} {'DSP(ms)':>10} {'AWG(ms)':>10} {'Total(ms)':>11}"
            )
            for fk in sorted(self.freq_totals.keys()):
                c = max(1, self.freq_counts.get(fk, 1))
                ft = self.freq_totals[fk]
                setl_m = 1000.0 * ft["tone_settle_s"] / c
                cap_m = 1000.0 * ft["adc_capture_s"] / c
                usb_m = 1000.0 * ft["usb_transfer_s"] / c
                dsp_m = 1000.0 * ft["dsp_demod_s"] / c
                awg_m = 1000.0 * ft["awg_config_s"] / c
                tot_m = setl_m + cap_m + usb_m + dsp_m + awg_m
                per_freq_summary.append(
                    {
                        "freq_hz": round(fk, 3),
                        "mean_tone_settle_ms": round(setl_m, 3),
                        "mean_adc_capture_ms": round(cap_m, 3),
                        "mean_usb_transfer_ms": round(usb_m, 3),
                        "mean_dsp_demod_ms": round(dsp_m, 3),
                        "mean_awg_config_ms": round(awg_m, 3),
                        "mean_total_ms": round(tot_m, 3),
                    }
                )
                lines.append(
                    f"  f = {fk:>8.2f} Hz        {setl_m:>11.2f} {cap_m:>12.2f} "
                    f"{usb_m:>13.2f} {dsp_m:>10.2f} {awg_m:>10.2f} {tot_m:>11.2f}"
                )

        qlog_csv_ser_s = float(getattr(self.logger, "csv_serialize_s", 0.0)) if self.logger else 0.0
        qlog_csv_wr_s = float(getattr(self.logger, "csv_write_s", 0.0)) if self.logger else 0.0
        qlog_csv_fl_s = float(getattr(self.logger, "csv_flush_s", 0.0)) if self.logger else 0.0
        qlog_log_wr_s = float(getattr(self.logger, "log_write_s", 0.0)) if self.logger else 0.0
        qlog_log_n = int(getattr(self.logger, "log_lines_written", 0)) if self.logger else 0

        mb_reset_tot = stages_summary["modbus_reset_ms"]["total_s"]
        mb_conn_tot = stages_summary["modbus_connect_ms"]["total_s"]
        est_mb_save_s = (self.inj_same_count / n_rows) * (0.5 * mb_conn_tot + 0.5 * mb_reset_tot)

        lines.append("-" * 88)
        lines.append(
            f"File I/O details : data.csv serialize={qlog_csv_ser_s:.3f}s, write={qlog_csv_wr_s:.3f}s, "
            f"flush={qlog_csv_fl_s:.3f}s | log.txt append={qlog_log_wr_s:.3f}s ({qlog_log_n} lines on GUI thread)"
        )
        lines.append(
            f"Mux optimization : {self.inj_same_count}/{n_rows} rows ({100.0 * self.inj_same_count / n_rows:.1f}%) kept the same "
            f"(inj_src, inj_snk); skipping redundant drive-mux writes could save ~{est_mb_save_s:.1f}s."
        )

        ad_cfg = {}
        if self.ad is not None:
            ad_cfg = {
                "driver": type(self.ad).__module__,
                "sample_rate_hz": getattr(self.ad, "sample_rate", None),
                "n_samples": getattr(self.ad, "n_samples", None),
                "n_averages": getattr(self.ad, "n_averages", 1),
                "mux_settle_s": getattr(self.ad, "mux_settle_s", 0.0),
                "tone_settle_s": getattr(self.ad, "tone_settle_s", 0.0),
                "exc_freqs_hz": [round(float(f), 3) for f in getattr(self.ad, "exc_freqs", [])],
            }

        summary_payload = {
            "n_measurements_completed": n_rows,
            "n_measurements_planned": self.measure_total,
            "total_wall_s": round(total_wall_s, 4),
            "total_wall_min": round(total_wall_s / 60.0, 3),
            "mean_row_ms": round(float(tot_arr.mean()), 3),
            "median_row_ms": round(float(np.median(tot_arr)), 3),
            "ad_config": ad_cfg,
            "stages": stages_summary,
            "csv_header_s": round(self.csv_header_s, 4),
            "csv_flush_s": round(self.csv_flush_s, 4),
            "qlog_io": {
                "csv_serialize_s": round(qlog_csv_ser_s, 4),
                "csv_write_s": round(qlog_csv_wr_s, 4),
                "csv_flush_s": round(qlog_csv_fl_s, 4),
                "log_write_s": round(qlog_log_wr_s, 4),
                "log_lines_written": qlog_log_n,
            },
            "unchanged_injection_rows": self.inj_same_count,
            "per_frequency_mean_ms": per_freq_summary,
        }

        if self.logger is not None and hasattr(self.logger, "saveTimingReport"):
            try:
                s_path, r_path = self.logger.saveTimingReport(summary_payload, self.per_row_timings)
                if s_path is not None:
                    lines.append(f"Saved timing files: {s_path.name}, {r_path.name}")
            except Exception as exc:
                lines.append(f"Warning: could not write timing CSV/JSON ({exc})")

        lines.append("=" * 88)
        return "\n".join(lines)
