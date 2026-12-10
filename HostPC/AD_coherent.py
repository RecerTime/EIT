import cmath
import math
import statistics
import time
from ctypes import byref, c_bool, c_double, c_int, c_ubyte, cdll, create_string_buffer, sizeof

import numpy as np
from dwfconstants import (
    AnalogOutNodeCarrier,
    DwfAnalogOutIdleOffset,
    DwfParamOnClose,
    DwfStateDone,
    acqmodeRecord,
    acqmodeSingle,
    funcSine,
    trigsrcNone,
)
from PyQt6.QtCore import QObject, pyqtSignal
from scipy import signal

ACQ_TIMEOUT = 2.0  # Single-frame acquisition timeout (s)

# Hard hardware-safety & physics operating bounds
MAX_WAVE_AMP_V = 0.6      # Matches XTR305 1 mA/V -> <= 0.6 mA_pk total current limit
MAX_FREQ_HZ = 10_000.0    # Stay within the alpha-dispersion regime (<= 10 kHz)
DEFAULT_SAMPLE_RATE_HZ = 250_000
MIN_SAMPLE_RATE_HZ = 25_000     # > 2 * MAX_FREQ_HZ for clean Nyquist margin
MAX_SAMPLE_RATE_HZ = 5_000_000  # Keeps >= 1 full cycle of ~473 Hz inside 16384 samples
DEFAULT_N_SAMPLES = 16384
# Exact DFT bin indices at 250 kS/s / 16384 pts (df = 15.258789 Hz),
# chosen >= 20 Hz away from all 50 Hz mains harmonics and <= 10 kHz:
#   31 -> 473.02 Hz, 67 -> 1022.34 Hz, 326 -> 4974.37 Hz, 654 -> 9979.25 Hz
DEFAULT_COHERENT_BINS = (31, 67, 326, 654)
DEFAULT_TARGET_FREQS_HZ = tuple(
    k * (float(DEFAULT_SAMPLE_RATE_HZ) / int(DEFAULT_N_SAMPLES))
    for k in DEFAULT_COHERENT_BINS
)


def snap_to_coherent_freq(freq_hz, sample_rate=DEFAULT_SAMPLE_RATE_HZ, n_samples=DEFAULT_N_SAMPLES, max_freq_hz=MAX_FREQ_HZ):
    """Snap a requested frequency (Hz) to an exact integer-cycle DFT bin within (0, min(max_freq_hz, fs/2))."""
    if freq_hz <= 0 or freq_hz > max_freq_hz:
        raise ValueError(f"Requested frequency {freq_hz} Hz is outside allowed (0, {max_freq_hz}] Hz range.")
    df = float(sample_rate) / int(n_samples)
    max_bin = min(int(math.floor(max_freq_hz / df)), (int(n_samples) // 2) - 1)
    if max_bin < 1:
        raise ValueError("Sample rate / buffer length cannot fit any positive coherent frequency bin.")
    bin_idx = max(1, min(max_bin, int(round(float(freq_hz) / df))))
    return bin_idx * df


def build_default_coherent_freqs(sample_rate=DEFAULT_SAMPLE_RATE_HZ, n_samples=DEFAULT_N_SAMPLES):
    """Return the default 4 integer-cycle coherent frequencies in the alpha-dispersion band."""
    if float(sample_rate) == float(DEFAULT_SAMPLE_RATE_HZ) and int(n_samples) == int(DEFAULT_N_SAMPLES):
        df = float(sample_rate) / int(n_samples)
        freqs = [k * df for k in DEFAULT_COHERENT_BINS]
    else:
        freqs = [
            snap_to_coherent_freq(f_target, sample_rate=sample_rate, n_samples=n_samples, max_freq_hz=MAX_FREQ_HZ)
            for f_target in DEFAULT_TARGET_FREQS_HZ
        ]
    for f in freqs:
        if f <= 0 or f > MAX_FREQ_HZ or f >= 0.5 * sample_rate:
            raise ValueError(f"Default coherent frequency {f} Hz exceeds hardware limits.")
    return freqs


class Qad(QObject):
    """Coherent stepped-sine fork of AD.Qad.

    Improvements over AD.py within the <= 0.6 mA_pk and <= 10 kHz hardware bounds:
      1. Stepped single-tone hardware sine (funcSine at full wave_amp <= 0.6 V, giving
         4x/+12 dB higher per-tone current without exceeding the 0.6 mA_pk matrix limit),
         paired with coherent bin-locked frequencies over a 65.536 ms window (250 kS/s,
         16384 samples) and phase-aligned complex multi-shot averaging.
      2. Explicit cold switching (AWG off between channel moves), mux & VCCS/electrode
         double-layer settling delays before sampling, synchronous acqmodeSingle frames
         (zero turn-on transient inside the DFT window), and DC mean subtraction before
         windowed DFT/DLIA demodulation.
    """

    sig_msg = pyqtSignal(str)
    window_cache = None

    def __init__( #time optimisation tests: sample_rate[250k, 500k, 1M, 2M, 4M], n_avgs[2, 1], tone_settle_s[0.006, 0.003, 0.0015],
        self,
        channel=0,
        sample_rate=DEFAULT_SAMPLE_RATE_HZ,
        n_samples=DEFAULT_N_SAMPLES,
        v_range=5.0,
        v_range2=5.0,
        wave_amp=0.6,
        wave_offset=0.0,
        freqs=None,
        snap_coherent=True,
        mux_settle_s=0.003,
        tone_settle_s=0.006,
        min_settle_cycles=3.0,
        n_averages=2,
        limits_enabled=True,
        ref_max_v=0.16,
        rms_min_mv=0.0,
        rms_max_mv=1.0,
        limit_freq_index=-1,
        dwf_lib=None,
        parent=None,
    ):
        super(Qad, self).__init__(parent)

        if wave_amp <= 0 or wave_amp > MAX_WAVE_AMP_V:
            raise ValueError(
                f"wave_amp={wave_amp} V violates hardware limit (0, {MAX_WAVE_AMP_V}] V (<= {MAX_WAVE_AMP_V} mA_pk)."
            )
        if sample_rate <= 0 or n_samples < 64:
            raise ValueError("sample_rate must be positive and n_samples >= 64.")
        if n_averages < 1:
            raise ValueError("n_averages must be >= 1.")

        self.dwf = dwf_lib if dwf_lib is not None else cdll.LoadLibrary('dwf.dll')
        self.hdwf = c_int()
        self.channel = int(channel)        # Measurement channel: 0->1+, 1->2+; reference is 1-channel
        self.sample_rate = float(sample_rate)
        self.n_samples = int(n_samples)
        self.v_range = float(v_range)      # AD3 channel peak-to-peak range setting (5.0 -> +/-2.5 V)
        self.v_range2 = float(v_range2)
        self.wave_amp = float(wave_amp)
        self.wave_offset = float(wave_offset)
        self.snap_coherent = bool(snap_coherent)
        self.mux_settle_s = max(0.0, float(mux_settle_s))
        self.tone_settle_s = max(0.0, float(tone_settle_s))
        self.min_settle_cycles = max(0.0, float(min_settle_cycles))
        self.n_averages = int(n_averages)

        self._requested_freqs = None if freqs is None else [float(f) for f in freqs]
        self.exc_freqs = self._resolve_freqs(self._requested_freqs, self.sample_rate, self.n_samples)
        self.exc_fs = self.sample_rate
        self.exc_n = self.n_samples
        self._use_single_mode = True
        self._last_data = {0: None, 1: None}
        self.last_timing = self._empty_timing()

        # Pre-measurement bad-electrode exclusion limits (0 or None disables an individual bound;
        # capped at hardware MAX_WAVE_AMP_V = 0.6 V / 600 mV)
        self.limits_enabled = bool(limits_enabled)
        self.ref_max_v = self._normalize_limit(ref_max_v, MAX_WAVE_AMP_V)
        self.rms_min_mv = self._normalize_limit(rms_min_mv, MAX_WAVE_AMP_V * 1e3)
        self.rms_max_mv = self._normalize_limit(rms_max_mv, MAX_WAVE_AMP_V * 1e3)
        self.limit_freq_index = int(limit_freq_index)

    @staticmethod
    def _normalize_limit(val, max_val=None):
        if val is None:
            return None
        val = float(val)
        if not (math.isfinite(val) and val > 0.0):
            return None
        if max_val is not None:
            val = min(val, float(max_val))
        return val

    def set_electrode_limits(
        self,
        enabled=None,
        ref_max_v=None,
        rms_min_mv=None,
        rms_max_mv=None,
        freq_index=None,
    ):
        """Configure pre-measurement Ref (V) and differential RMS (mV) limits for live electrode exclusion."""
        if enabled is not None:
            self.limits_enabled = bool(enabled)
        if ref_max_v is not None:
            self.ref_max_v = self._normalize_limit(ref_max_v, MAX_WAVE_AMP_V)
        if rms_min_mv is not None:
            self.rms_min_mv = self._normalize_limit(rms_min_mv, MAX_WAVE_AMP_V * 1e3)
        if rms_max_mv is not None:
            self.rms_max_mv = self._normalize_limit(rms_max_mv, MAX_WAVE_AMP_V * 1e3)
        if freq_index is not None:
            self.limit_freq_index = int(freq_index)

        ref_str = f"{self.ref_max_v:.4f} V" if self.ref_max_v is not None else "Off"
        rms_min_str = f"{self.rms_min_mv:.4f} mV" if self.rms_min_mv is not None else "Off"
        rms_max_str = f"{self.rms_max_mv:.4f} mV" if self.rms_max_mv is not None else "Off"
        state_str = "ENABLED" if self.limits_enabled else "DISABLED"
        self.log(
            f"Electrode limits {state_str}: Ref max={ref_str}, "
            f"RMS min={rms_min_str}, RMS max={rms_max_str}"
        )

    def set_sample_rate(self, sample_rate_hz):
        """Update the AD3 ADC sample rate (Hz) and re-snap coherent excitation frequencies.

        Can be called before or after adinit(); if the device is already open, reconfigures
        FDwfAnalogInFrequencySet immediately.
        """
        fs = float(sample_rate_hz)
        if not math.isfinite(fs) or fs < MIN_SAMPLE_RATE_HZ or fs > MAX_SAMPLE_RATE_HZ:
            raise ValueError(
                f"Sample rate {sample_rate_hz} Hz must be in [{MIN_SAMPLE_RATE_HZ}, {MAX_SAMPLE_RATE_HZ}] Hz."
            )

        self.sample_rate = fs
        if self.is_initialized:
            self.dwf.FDwfAnalogInFrequencySet(self.hdwf, c_double(self.sample_rate))
            actual_fs = c_double()
            self.dwf.FDwfAnalogInFrequencyGet(self.hdwf, byref(actual_fs))
            if actual_fs.value > 0:
                self.sample_rate = float(actual_fs.value)
            if not self._use_single_mode:
                self.dwf.FDwfAnalogInRecordLengthSet(
                    self.hdwf, c_double(self.n_samples / self.sample_rate)
                )

        self.exc_fs = self.sample_rate
        self.exc_freqs = self._resolve_freqs(self._requested_freqs, self.sample_rate, self.n_samples)
        frame_ms = 1000.0 * self.n_samples / self.sample_rate
        self.log(
            f"Sample rate set to {self.sample_rate:.2f} Hz ({frame_ms:.2f} ms/frame), "
            f"coherent_freqs={[round(f, 2) for f in self.exc_freqs]}"
        )

    def check_result_limits(self, result):
        """Evaluate one flat adgetResult() row [freq0, rms0, ref0, phase0, ...] against configured limits.

        Checks the monitored frequency (default highest frequency, index -1, matching the
        reconstruction pipeline). Returns a dict describing any limit violations.
        """
        verdict = {
            'enabled': self.limits_enabled,
            'violated': False,
            'ref_exceeded': False,
            'rms_low': False,
            'rms_high': False,
            'invalid': False,
            'freq_hz': 0.0,
            'rms_mv': 0.0,
            'ref_v': 0.0,
            'reasons': [],
        }
        if not self.limits_enabled or not result or len(result) < 4:
            return verdict

        n_freqs = len(result) // 4
        idx = self.limit_freq_index
        if idx < 0:
            idx = n_freqs + idx
        idx = max(0, min(n_freqs - 1, idx))

        base = idx * 4
        freq_hz = float(result[base])
        rms_v = float(result[base + 1])
        ref_v = float(result[base + 2])
        rms_mv = rms_v * 1e3

        verdict['freq_hz'] = freq_hz
        verdict['rms_mv'] = rms_mv
        verdict['ref_v'] = ref_v

        if not (math.isfinite(rms_v) and math.isfinite(ref_v)):
            verdict['invalid'] = True
            verdict['violated'] = True
            verdict['reasons'].append("non-finite measurement (NaN/Inf)")
            return verdict

        if self.ref_max_v is not None and ref_v > self.ref_max_v:
            verdict['ref_exceeded'] = True
            verdict['reasons'].append(f"ref={ref_v:.4f} V > {self.ref_max_v:.4f} V limit")

        if self.rms_min_mv is not None and rms_mv < self.rms_min_mv:
            verdict['rms_low'] = True
            verdict['reasons'].append(f"rms={rms_mv:.4f} mV < {self.rms_min_mv:.4f} mV limit")

        if self.rms_max_mv is not None and rms_mv > self.rms_max_mv:
            verdict['rms_high'] = True
            verdict['reasons'].append(f"rms={rms_mv:.4f} mV > {self.rms_max_mv:.4f} mV limit")

        verdict['violated'] = (
            verdict['ref_exceeded'] or verdict['rms_low'] or verdict['rms_high']
        )
        return verdict

    @staticmethod
    def select_faulty_electrodes(inj_pair, meas_pair, verdict, healthy_drive, healthy_meas):
        """Determine which electrode(s) to exclude given a limit-check verdict.

        - Drive-side faults (ref exceeded or non-finite) are attributed to inj_pair only so
          innocent measurement electrodes are not blamed for a bad drive contact.
        - Differential RMS faults (with healthy ref) are attributed to meas_pair.
        - If exactly one electrode in the offending pair has already been verified healthy
          in earlier measurements, only the unverified partner is excluded; otherwise both
          electrodes in the offending pair are excluded.

        Returns:
            (newly_excluded: list[tuple[int, str]], drive_ok: bool, meas_ok: bool)
        """
        if not verdict or not verdict.get('violated'):
            return [], True, True

        inj_src, inj_snk = int(inj_pair[0]), int(inj_pair[1])
        meas_pos, meas_neg = int(meas_pair[0]), int(meas_pair[1])
        freq_tag = f"{verdict['freq_hz']:.1f} Hz"
        detail = "; ".join(verdict['reasons'])

        if verdict.get('ref_exceeded') or verdict.get('invalid'):
            pair = [inj_src] if inj_src == inj_snk else [inj_src, inj_snk]
            unverified = [e for e in pair if e not in healthy_drive]
            culprits = unverified if len(unverified) == 1 else pair
            reason = f"{freq_tag} | {detail} (Inj {inj_src}-{inj_snk})"
            return [(e, reason) for e in culprits], False, False

        pair = [meas_pos] if meas_pos == meas_neg else [meas_pos, meas_neg]
        unverified = [e for e in pair if e not in healthy_meas]
        culprits = unverified if len(unverified) == 1 else pair
        reason = f"{freq_tag} | {detail} (Meas {meas_pos}-{meas_neg}, Inj {inj_src}-{inj_snk})"
        return [(e, reason) for e in culprits], True, False

    @staticmethod
    def _empty_timing():
        return {
            'ad_total_s': 0.0,
            'mux_settle_s': 0.0,
            'awg_config_s': 0.0,
            'tone_settle_s': 0.0,
            'adc_capture_s': 0.0,
            'usb_transfer_s': 0.0,
            'dsp_demod_s': 0.0,
            'per_freq': [],
        }

    def _resolve_freqs(self, req_freqs, sample_rate, n_samples):
        if req_freqs is None:
            resolved = build_default_coherent_freqs(sample_rate, n_samples)
        else:
            if len(req_freqs) == 0:
                raise ValueError("freqs must contain at least one frequency.")
            resolved = []
            for f in req_freqs:
                if f <= 0 or f > MAX_FREQ_HZ:
                    raise ValueError(
                        f"Frequency {f} Hz violates alpha-dispersion limit (0, {MAX_FREQ_HZ}] Hz."
                    )
                if self.snap_coherent:
                    resolved.append(snap_to_coherent_freq(f, sample_rate, n_samples, MAX_FREQ_HZ))
                else:
                    resolved.append(float(f))
        return resolved

    @property
    def is_initialized(self):
        return self.hdwf.value != 0

    def adinit(self):
        version = create_string_buffer(16)
        self.dwf.FDwfGetVersion(version)
        self.log('Analog Discovery SDK ver:' + str(version.value))
        self.dwf.FDwfParamSet(DwfParamOnClose, c_int(0))  # 0 = run, 1 = stop, 2 = shutdown
        self.dwf.FDwfDeviceOpen(c_int(-1), byref(self.hdwf))
        if self.hdwf.value == 0:
            raise RuntimeError('Failed to open Analog Discovery device')
        self.log('Analog Discovery device has been opened')

        self.dwf.FDwfDeviceAutoConfigureSet(self.hdwf, c_int(0))  # Disable auto-configure
        self.dwf.FDwfAnalogInReset(self.hdwf)
        self.log('Analog Discovery device has been reset')

        self.dwf.FDwfAnalogInFrequencySet(self.hdwf, c_double(self.sample_rate))
        actual_fs = c_double()
        self.dwf.FDwfAnalogInFrequencyGet(self.hdwf, byref(actual_fs))
        if actual_fs.value > 0:
            self.sample_rate = float(actual_fs.value)
            self.exc_fs = self.sample_rate
            self.exc_freqs = self._resolve_freqs(self._requested_freqs, self.sample_rate, self.n_samples)

        buf_min, buf_max = c_int(), c_int()
        self.dwf.FDwfAnalogInBufferSizeInfo(self.hdwf, byref(buf_min), byref(buf_max))
        self._use_single_mode = self.n_samples <= buf_max.value
        scope_buf = self.n_samples if self._use_single_mode else buf_max.value
        self.dwf.FDwfAnalogInBufferSizeSet(self.hdwf, c_int(scope_buf))

        self.dwf.FDwfAnalogInChannelEnableSet(self.hdwf, c_int(0), c_bool(True))
        self.dwf.FDwfAnalogInChannelEnableSet(self.hdwf, c_int(1), c_bool(True))
        self.dwf.FDwfAnalogInChannelRangeSet(self.hdwf, c_int(self.channel), c_double(self.v_range))
        self.dwf.FDwfAnalogInChannelRangeSet(self.hdwf, c_int(1 - self.channel), c_double(self.v_range2))

        if self._use_single_mode:
            self.dwf.FDwfAnalogInAcquisitionModeSet(self.hdwf, acqmodeSingle)
            self.dwf.FDwfAnalogInTriggerSourceSet(self.hdwf, trigsrcNone)
            self.dwf.FDwfAnalogInTriggerPositionSet(self.hdwf, c_double(0.0))
        else:
            self.dwf.FDwfAnalogInAcquisitionModeSet(self.hdwf, acqmodeRecord)
            self.dwf.FDwfAnalogInRecordLengthSet(self.hdwf, c_double(self.n_samples / self.sample_rate))
            self.dwf.FDwfAnalogInTriggerSourceSet(self.hdwf, trigsrcNone)
            self.dwf.FDwfAnalogInTriggerAutoTimeoutSet(self.hdwf, c_double(0.0))

        mode_str = 'single' if self._use_single_mode else 'record'
        self.log(
            f'Analog Discovery status ({mode_str}): fs={self.sample_rate:.2f} Hz, '
            f'samples={self.n_samples}, buffer={scope_buf}, coherent_freqs={[round(f, 2) for f in self.exc_freqs]}'
        )

        # Configure AWG1 for stepped pure hardware sine waves (keeps peak output <= wave_amp <= 0.6 V),
        # starting stopped at idle offset so crosspoint switching happens cold.
        ch = c_int(0)
        self.dwf.FDwfAnalogOutReset(self.hdwf, ch)
        self.dwf.FDwfAnalogOutNodeEnableSet(self.hdwf, ch, AnalogOutNodeCarrier, c_bool(True))
        self.dwf.FDwfAnalogOutNodeFunctionSet(self.hdwf, ch, AnalogOutNodeCarrier, funcSine)
        self.dwf.FDwfAnalogOutNodeFrequencySet(self.hdwf, ch, AnalogOutNodeCarrier, c_double(self.exc_freqs[0]))
        self.dwf.FDwfAnalogOutNodeAmplitudeSet(self.hdwf, ch, AnalogOutNodeCarrier, c_double(self.wave_amp))
        self.dwf.FDwfAnalogOutNodeOffsetSet(self.hdwf, ch, AnalogOutNodeCarrier, c_double(self.wave_offset))
        self.dwf.FDwfAnalogOutRunSet(self.hdwf, ch, c_double(0.0))
        self.dwf.FDwfAnalogOutTriggerSourceSet(self.hdwf, ch, trigsrcNone)
        self.dwf.FDwfAnalogOutIdleSet(self.hdwf, ch, DwfAnalogOutIdleOffset)
        self.dwf.FDwfAnalogOutConfigure(self.hdwf, ch, c_bool(False))
        self.log(
            f'Wavegen configured (stepped funcSine, cold switch): amp={self.wave_amp} V, '
            f'offset={self.wave_offset} V, n_averages={self.n_averages}'
        )

    def addeinit(self):
        if self.hdwf.value != 0:
            self.dwf.FDwfAnalogOutConfigure(self.hdwf, c_int(0), c_bool(False))
        self.dwf.FDwfDeviceCloseAll()
        self.hdwf = c_int(0)
        self.log('Analog Discovery device has been closed')

    def _set_awg_tone(self, freq_hz):
        t_cfg0 = time.perf_counter()
        ch = c_int(0)
        self.dwf.FDwfAnalogOutNodeFrequencySet(self.hdwf, ch, AnalogOutNodeCarrier, c_double(float(freq_hz)))
        self.dwf.FDwfAnalogOutConfigure(self.hdwf, ch, c_bool(True))
        awg_cfg_s = time.perf_counter() - t_cfg0

        settle = max(self.tone_settle_s, self.min_settle_cycles / float(freq_hz))
        t_settle0 = time.perf_counter()
        if settle > 0:
            time.sleep(settle)
        tone_settle_s = time.perf_counter() - t_settle0
        return awg_cfg_s, tone_settle_s

    def _stop_awg(self):
        t0 = time.perf_counter()
        self.dwf.FDwfAnalogOutConfigure(self.hdwf, c_int(0), c_bool(False))
        return time.perf_counter() - t0

    def _acquire_single_frame(self):
        """Capture one synchronous dual-channel frame of length self.n_samples (AWG assumed settled).
        Returns (adc_capture_s, usb_transfer_s)."""
        sts = c_ubyte()
        t_cap0 = time.perf_counter()
        self.dwf.FDwfAnalogInConfigure(self.hdwf, c_int(0), c_int(1))
        t0 = time.time()

        if self._use_single_mode:
            # Sleep once for the deterministic capture duration minus one Windows 15.6 ms
            # scheduler quantum, then poll tightly with sleep(0) so wakeup overshoot is ~0 ms.
            frame_duration_s = self.n_samples / self.sample_rate
            pre_sleep_s = frame_duration_s - 0.0165
            if pre_sleep_s > 0.0:
                time.sleep(pre_sleep_s)

            while True:
                self.dwf.FDwfAnalogInStatus(self.hdwf, c_int(1), byref(sts))
                if sts.value == DwfStateDone.value:
                    break
                if time.time() - t0 > ACQ_TIMEOUT:
                    raise TimeoutError('Analog Discovery single-mode acquisition timeout')
                time.sleep(0)
            adc_capture_s = time.perf_counter() - t_cap0

            t_usb0 = time.perf_counter()
            buf0 = (c_double * self.n_samples)()
            buf1 = (c_double * self.n_samples)()
            self.dwf.FDwfAnalogInStatusData(self.hdwf, c_int(0), buf0, c_int(self.n_samples))
            self.dwf.FDwfAnalogInStatusData(self.hdwf, c_int(1), buf1, c_int(self.n_samples))
            self._last_data[0] = list(buf0)
            self._last_data[1] = list(buf1)
            usb_transfer_s = time.perf_counter() - t_usb0
        else:
            buf0 = (c_double * self.n_samples)()
            buf1 = (c_double * self.n_samples)()
            received = 0
            c_avail, c_lost, c_corrupt = c_int(), c_int(), c_int()
            usb_acc_s = 0.0
            while received < self.n_samples:
                self.dwf.FDwfAnalogInStatus(self.hdwf, c_int(1), byref(sts))
                self.dwf.FDwfAnalogInStatusRecord(self.hdwf, byref(c_avail), byref(c_lost), byref(c_corrupt))
                if c_lost.value or c_corrupt.value:
                    self.log(f'Scope record lost={c_lost.value} corrupt={c_corrupt.value}')
                if c_avail.value > 0:
                    k = min(c_avail.value, self.n_samples - received)
                    if k > 0:
                        t_u0 = time.perf_counter()
                        self.dwf.FDwfAnalogInStatusData2(
                            self.hdwf, c_int(0), byref(buf0, received * sizeof(c_double)), c_int(0), c_int(k)
                        )
                        self.dwf.FDwfAnalogInStatusData2(
                            self.hdwf, c_int(1), byref(buf1, received * sizeof(c_double)), c_int(0), c_int(k)
                        )
                        usb_acc_s += time.perf_counter() - t_u0
                        received += k
                if received >= self.n_samples:
                    break
                if time.time() - t0 > ACQ_TIMEOUT:
                    raise TimeoutError('Analog Discovery record-mode acquisition timeout')
                time.sleep(0.0005)
            total_loop_s = time.perf_counter() - t_cap0
            t_copy0 = time.perf_counter()
            self._last_data[0] = list(buf0)
            self._last_data[1] = list(buf1)
            copy_s = time.perf_counter() - t_copy0
            adc_capture_s = max(0.0, total_loop_s - usb_acc_s)
            usb_transfer_s = usb_acc_s + copy_s

        return adc_capture_s, usb_transfer_s

    def adsingleAcquisition(self, freq_hz=None):
        """Acquire one settled single-tone frame (cold-started and stopped afterward) into self._last_data."""
        t_all0 = time.perf_counter()
        timing = self._empty_timing()
        tone = self.exc_freqs[0] if freq_hz is None else float(freq_hz)
        if tone <= 0 or tone > MAX_FREQ_HZ:
            raise ValueError(f"Frequency {tone} Hz violates alpha-dispersion limit (0, {MAX_FREQ_HZ}] Hz.")
        if self.mux_settle_s > 0:
            t_mux0 = time.perf_counter()
            time.sleep(self.mux_settle_s)
            timing['mux_settle_s'] = time.perf_counter() - t_mux0
        try:
            awg_s, setl_s = self._set_awg_tone(tone)
            cap_s, usb_s = self._acquire_single_frame()
            timing['awg_config_s'] += awg_s
            timing['tone_settle_s'] += setl_s
            timing['adc_capture_s'] += cap_s
            timing['usb_transfer_s'] += usb_s
        finally:
            timing['awg_config_s'] += self._stop_awg()
            timing['ad_total_s'] = time.perf_counter() - t_all0
            self.last_timing = timing

    def adgetResult(self, freqs=None, method='dft', window='blackmanharris'):
        """Acquire stepped single-tone coherent measurements across freqs and return flat list:
        [freq0, rms0, ref0, phase0, freq1, rms1, ref1, phase1, ...].
        Always stops the AWG before returning so switching boards switch cold."""
        t_all0 = time.perf_counter()
        timing = self._empty_timing()

        target_freqs = self.exc_freqs if freqs is None else self._resolve_freqs(
            [float(f) for f in freqs], self.sample_rate, self.n_samples
        )
        inv_sqrt2 = 1.0 / math.sqrt(2.0)
        row = []

        if self.mux_settle_s > 0:
            t_mux0 = time.perf_counter()
            time.sleep(self.mux_settle_s)
            timing['mux_settle_s'] = time.perf_counter() - t_mux0

        try:
            for f_hz in target_freqs:
                awg_s, setl_s = self._set_awg_tone(f_hz)
                f_cap_s = 0.0
                f_usb_s = 0.0
                f_dsp_s = 0.0

                z_meas_sum = 0.0j
                amp_ref_sum = 0.0
                for _ in range(self.n_averages):
                    cap_s, usb_s = self._acquire_single_frame()
                    f_cap_s += cap_s
                    f_usb_s += usb_s

                    t_dsp0 = time.perf_counter()
                    _, amp_m, amp_r, ph_deg = self.calcPhaseDiff([f_hz], method=method, window=window)
                    z_meas_sum += float(amp_m[0]) * cmath.exp(1j * math.radians(float(ph_deg[0])))
                    amp_ref_sum += float(amp_r[0])
                    f_dsp_s += time.perf_counter() - t_dsp0

                t_post0 = time.perf_counter()
                z_mean = z_meas_sum / self.n_averages
                amp_r_mean = amp_ref_sum / self.n_averages
                rm = abs(z_mean) * inv_sqrt2
                rr = amp_r_mean * inv_sqrt2
                ph = ((math.degrees(cmath.phase(z_mean)) + 180.0) % 360.0) - 180.0
                row.extend([float(f_hz), float(rm), float(rr), float(ph)])
                f_dsp_s += time.perf_counter() - t_post0

                timing['awg_config_s'] += awg_s
                timing['tone_settle_s'] += setl_s
                timing['adc_capture_s'] += f_cap_s
                timing['usb_transfer_s'] += f_usb_s
                timing['dsp_demod_s'] += f_dsp_s
                timing['per_freq'].append({
                    'freq_hz': float(f_hz),
                    'awg_config_s': awg_s,
                    'tone_settle_s': setl_s,
                    'adc_capture_s': f_cap_s,
                    'usb_transfer_s': f_usb_s,
                    'dsp_demod_s': f_dsp_s,
                })
        finally:
            timing['awg_config_s'] += self._stop_awg()
            timing['ad_total_s'] = time.perf_counter() - t_all0
            self.last_timing = timing

        return row

    def calcDLIA(self, data, freqs, fs=None, sos=None, order=4, fc=15.0, remove_dc=True):
        """Digital lock-in amplifier with optional DC subtraction: returns (freq, amp, phi_deg)."""
        fs = self.sample_rate if fs is None else fs
        data = np.asarray(data, dtype=float).ravel()
        if remove_dc and data.size > 0:
            data = data - np.mean(data)
        freq = np.atleast_1d(np.asarray(freqs, dtype=float)).ravel()
        if np.any(freq <= 0) or np.any(freq >= fs / 2):
            self.log('calcDLIA: some frequencies are outside (0, fs/2)')
        if sos is None:
            sos = signal.butter(order, fc, fs=fs, output='sos')

        w = 2 * np.pi * freq[:, None] * (np.arange(data.size) / fs)[None, :]
        X = signal.sosfilt(sos, data * np.cos(w), axis=-1)[:, -1]
        Y = signal.sosfilt(sos, data * np.sin(w), axis=-1)[:, -1]
        amp = 2 * np.hypot(X, Y)
        phi = np.degrees(np.arctan2(X, Y))
        return freq, amp, phi

    def calcWindowedDFT(self, data, freqs, fs=None, window='blackmanharris', remove_dc=True):
        """DC-subtracted windowed DFT correlation integral: returns (freq, amp, phi_deg)."""
        fs = self.sample_rate if fs is None else fs
        data = np.asarray(data, dtype=float).ravel()
        if remove_dc and data.size > 0:
            data = data - np.mean(data)
        freq = np.atleast_1d(np.asarray(freqs, dtype=float)).ravel()
        if np.any(freq <= 0) or np.any(freq >= fs / 2):
            self.log('calcWindowedDFT: some frequencies are outside (0, fs/2)')
        n = data.size

        if self.window_cache is None:
            self.window_cache =  np.ones(n) if window in (None, 'rect') else signal.get_window(window, n)

        w = self.window_cache
        wn = w / w.sum()

        ang = 2 * np.pi * freq[:, None] * (np.arange(n) / fs)[None, :]
        X = (wn[None, :] * data[None, :] * np.cos(ang)).sum(axis=-1)
        Y = (wn[None, :] * data[None, :] * np.sin(ang)).sum(axis=-1)
        amp = 2 * np.hypot(X, Y)
        phi = np.degrees(np.arctan2(X, Y))
        return freq, amp, phi

    def calcPhaseDiff(self, freqs, fs=None, method='dft', window='blackmanharris', remove_dc=True):
        """Return (freq, amp_m, amp_r, phase_diff_deg) from self._last_data."""
        data_meas = self._last_data[self.channel]
        data_ref = self._last_data[1 - self.channel]
        if method == 'dft':
            freq, amp_m, phi_m = self.calcWindowedDFT(data_meas, freqs, fs=fs, window=window, remove_dc=remove_dc)
            _, amp_r, phi_r = self.calcWindowedDFT(data_ref, freqs, fs=fs, window=window, remove_dc=remove_dc)
        elif method == 'dlia':
            freq, amp_m, phi_m = self.calcDLIA(data_meas, freqs, fs=fs, remove_dc=remove_dc)
            _, amp_r, phi_r = self.calcDLIA(data_ref, freqs, fs=fs, remove_dc=remove_dc)
        else:
            raise ValueError(f'unknown method: {method}')
        phase_diff = ((phi_m - phi_r + 180) % 360) - 180
        return freq, amp_m, amp_r, phase_diff

    def calcRMS(self, data):
        dcbias = statistics.mean(data)
        temp = [x - dcbias for x in data]
        sum_of_squares = sum(x ** 2 for x in temp)
        return math.sqrt(sum_of_squares / len(temp))

    def log(self, msg):
        self.sig_msg.emit(msg)
