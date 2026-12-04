import os
import re
import sys
import time
from dwfconstants import *
from ctypes import cdll, create_string_buffer, byref, c_int, c_double, c_byte
import statistics
import math
import numpy as np
from scipy import signal
from PyQt6.QtCore import QObject, pyqtSignal

EXCITATION_CSV = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'excitation.csv')
ACQ_TIMEOUT = 1.0   # Single acquisition timeout (s)


class Qad(QObject):

    sig_msg = pyqtSignal(str)

    def __init__(self,channel = 0, sample_rate = 1_000_000.0, n_samples = 16384, v_range = 5.0, v_range2 = 5.0, wave_amp = 0.6, wave_offset = 0, parent = None):
        super(Qad, self).__init__(parent)

        self.dwf = cdll.LoadLibrary('dwf.dll')
        self.hdwf = c_int()
        self.channel = channel  # Measurement channel: 0->1+, 1->2+; the other channel (1-channel) is the excitation reference channel
        self.sample_rate = sample_rate  # Sampling rate in Hz (1 MS/s)
        self.n_samples = n_samples  # Total acquisition samples in stream (Record) mode
        self.v_range = v_range  # Measurement channel (self.channel) range: ±5 V
        self.v_range2 = v_range2  # Excitation reference channel (1-self.channel) range: ±5 V
        self.wave_amp = wave_amp  # Scaling factor for normalized excitation amplitude (V)
        self.wave_offset = wave_offset
        self._exc, self.exc_fs, self.exc_n, self.exc_freqs = self._load_excitation()
        self._last_data = {0: None, 1: None}  # Dual-channel data from the most recent acquisition
        self.last_timing = self._empty_timing()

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

    @staticmethod
    def _load_excitation():
        # The header '# sf=100000 Hz, pts=100000, ...' gives the sampling rate and number of points; data is taken from column 2 (normalized to [-1, 1]).
        # Pure numeric lines like '# 73,0,0.2505594592' following '# freq_Hz,phase_deg,amplitude' provide the excitation
        # frequency components, collected into the freqs list (used by default in adgetResult, avoiding hardcoded frequencies elsewhere).
        vals = []
        freqs = []
        fs = n = None
        freq_line_re = re.compile(r'^[\d.eE+-]+,[\d.eE+-]+,[\d.eE+-]+$')
        with open(EXCITATION_CSV, encoding='utf-8') as f:
            for line in f:
                line = line.strip()
                if line.startswith('#'):
                    body = line[1:].strip()
                    m = re.search(r'sf=([\d.eE+]+)\s*Hz.*?pts=(\d+)', line)
                    if m:
                        fs, n = float(m.group(1)), int(m.group(2))
                    elif freq_line_re.match(body):
                        freqs.append(float(body.split(',')[0]))
                    continue
                if not line or line.startswith('time_s'):
                    continue
                vals.append(float(line.split(',')[1]))
        assert fs is not None, 'excitation.csv header has no sf=/pts='
        assert len(vals) == n, f'excitation.csv has {len(vals)} points, header says {n}'
        return (c_double * n)(*vals), fs, n, freqs

    @property
    def is_initialized(self):
        return self.hdwf.value != 0

    def adinit(self):
        version = create_string_buffer(16)
        self.dwf.FDwfGetVersion(version)
        self.log('Analog Discovery SDK ver:' + str(version.value))
        self.dwf.FDwfParamSet(DwfParamOnClose, c_int(0))  # 0 = run, 1 = stop, 2 = shutdown
        self.dwf.FDwfDeviceOpen(c_int(-1), byref(self.hdwf))
        self.log('Analog Discovery device has been opened')

        self.dwf.FDwfDeviceAutoConfigureSet(self.hdwf, c_int(0))  # disable auto configure
        self.dwf.FDwfAnalogInReset(self.hdwf)  # reset device
        self.log('Analog Discovery device has been reset')

        self.dwf.FDwfAnalogInFrequencySet(self.hdwf, c_double(self.sample_rate))  # set sample rate

        # In Record (stream) mode, BufferSize is the chunk size for internal streaming, which is independent of the
        # total number of acquired samples (self.n_samples, controlled by FDwfAnalogInRecordLengthSet). The maximum supported by hardware is used here to improve throughput.
        buf_min, buf_max = c_int(), c_int()
        self.dwf.FDwfAnalogInBufferSizeInfo(self.hdwf, byref(buf_min), byref(buf_max))
        self.dwf.FDwfAnalogInBufferSizeSet(self.hdwf, buf_max)
        self.log('Analog Discovery status: Sample rate: ' + str(self.sample_rate) + ' Hz, Record length: ' + str(self.n_samples) + ' points, stream buffer: ' + str(buf_max.value) + ' points')

        # Enable both channels simultaneously: self.channel is the measurement channel, 1-self.channel is the excitation reference channel;
        # Both channels share the same AnalogIn instance, sampling clock, and trigger, naturally synchronized sample-by-sample.
        self.dwf.FDwfAnalogInChannelEnableSet(self.hdwf, c_int(0), c_bool(True))
        self.dwf.FDwfAnalogInChannelEnableSet(self.hdwf, c_int(1), c_bool(True))
        self.dwf.FDwfAnalogInChannelRangeSet(self.hdwf, c_int(self.channel), c_double(self.v_range))
        self.dwf.FDwfAnalogInChannelRangeSet(self.hdwf, c_int(1 - self.channel), c_double(self.v_range2))
        # Triggered by AWG1, continuous acquisition in stream (Record) mode, disable auto-trigger
        self.dwf.FDwfAnalogInAcquisitionModeSet(self.hdwf, acqmodeRecord)
        self.dwf.FDwfAnalogInRecordLengthSet(self.hdwf, c_double(self.n_samples / self.sample_rate))
        self.dwf.FDwfAnalogInTriggerSourceSet(self.hdwf, trigsrcAnalogOut1)
        self.dwf.FDwfAnalogInTriggerAutoTimeoutSet(self.hdwf, c_double(0))
        self.log('Analog Discovery channels 1/2 have been configured (stream mode)')

        ch = c_int(0)

        # AWG buffer capacity is hardware-limited (actual size is dynamically queried via FDwfAnalogOutNodeDataInfo in adsingleAcquisition);
        # The excitation sequence is always streamed in Play mode (Frequency = data update rate), independent of the specific buffer size.
        ch = c_int(0)
        self.dwf.FDwfAnalogOutNodeEnableSet(self.hdwf, ch, AnalogOutNodeCarrier, c_bool(True))
        self.dwf.FDwfAnalogOutNodeFunctionSet(self.hdwf, ch, AnalogOutNodeCarrier, funcPlay)
        self.dwf.FDwfAnalogOutNodeFrequencySet(self.hdwf, ch, AnalogOutNodeCarrier, c_double(self.exc_fs))
        self.dwf.FDwfAnalogOutNodeAmplitudeSet(self.hdwf, ch, AnalogOutNodeCarrier, c_double(self.wave_amp))
        self.dwf.FDwfAnalogOutNodeOffsetSet(self.hdwf, ch, AnalogOutNodeCarrier, c_double(self.wave_offset))
        self.dwf.FDwfAnalogOutRunSet(self.hdwf, ch, c_double(0))  # Run continuously, stopped by host
        self.dwf.FDwfAnalogOutTriggerSourceSet(self.hdwf, ch, trigsrcPC)  # Start via PC trigger after prefilling
        self.dwf.FDwfAnalogOutIdleSet(self.hdwf, ch, DwfAnalogOutIdleOffset)  # Return to offset after stopping
        self.log(f"Wavegen configured (play mode): fs={self.exc_fs} Hz, amp={self.wave_amp} V, offset={self.wave_offset} V")

        #self.adsingleAcquisition()

    def addeinit(self):
        self.dwf.FDwfDeviceCloseAll()
        self.hdwf = c_int(0)
        self.log('Analog Discovery device has been closed')

    def adsingleAcquisition(self):
        t_all0 = time.perf_counter()
        timing = self._empty_timing()
        ch = c_int(0)
        node = AnalogOutNodeCarrier

        t_cfg0 = time.perf_counter()
        # Stop AWG to ensure starting from index 0 for this run
        self.dwf.FDwfAnalogOutConfigure(self.hdwf, ch, c_bool(False))

        # Scope waits for AWG1 trigger first; AWG is armed after configuration and starts on PC trigger after prefilling
        # (Tested: prefilling before Configure(start) gets cleared, leaving a gap at the start of output)
        self.dwf.FDwfAnalogInConfigure(self.hdwf, c_int(0), c_int(1))
        self.dwf.FDwfAnalogOutConfigure(self.hdwf, ch, c_bool(True))

        n_min, n_max = c_int(), c_int()
        self.dwf.FDwfAnalogOutNodeDataInfo(self.hdwf, ch, node, byref(n_min), byref(n_max))
        sent = min(n_max.value, self.exc_n)
        self.dwf.FDwfAnalogOutNodePlayData(self.hdwf, ch, node, self._exc, c_int(sent))
        self.dwf.FDwfDeviceTriggerPC(self.hdwf)  # AWG starts output and simultaneously triggers the scope
        timing['awg_config_s'] += time.perf_counter() - t_cfg0

        sts = c_ubyte()
        ao_sts = c_ubyte()
        free, lost, corrupted = c_int(), c_int(), c_int()
        buf = {0: (c_double * self.n_samples)(), 1: (c_double * self.n_samples)()}
        received = 0
        c_avail, c_lost, c_corrupt = c_int(), c_int(), c_int()
        usb_acc_s = 0.0
        awg_stream_s = 0.0
        t_cap0 = time.perf_counter()
        t0 = time.time()
        try:
            # Loop ends when scope collects n_samples; once AWG finishes sending data, continue only to drain scope
            while True:
                self.dwf.FDwfAnalogInStatus(self.hdwf, c_int(1), byref(sts))
                self.dwf.FDwfAnalogInStatusRecord(self.hdwf, byref(c_avail), byref(c_lost), byref(c_corrupt))
                if c_lost.value or c_corrupt.value:
                    self.log(f'Scope record lost={c_lost.value} corrupt={c_corrupt.value}')
                if c_avail.value > 0:
                    k = min(c_avail.value, self.n_samples - received)
                    if k > 0:
                        t_u0 = time.perf_counter()
                        for c in (0, 1):
                            self.dwf.FDwfAnalogInStatusData2(
                                self.hdwf, c_int(c),
                                byref(buf[c], received * sizeof(c_double)),
                                c_int(0), c_int(k))
                        usb_acc_s += time.perf_counter() - t_u0
                        received += k
                if received >= self.n_samples:
                    break
                if time.time() - t0 > ACQ_TIMEOUT:
                    raise TimeoutError('Analog Discovery acquisition timeout')
                if sent < self.exc_n:
                    t_awg0 = time.perf_counter()
                    self.dwf.FDwfAnalogOutStatus(self.hdwf, ch, byref(ao_sts))  # Refresh status before PlayStatus becomes valid
                    self.dwf.FDwfAnalogOutNodePlayStatus(self.hdwf, ch, node, byref(free), byref(lost), byref(corrupted))
                    # At startup, corrupted reports ~50-90 samples, but data is verified correct; only warn on lost
                    if lost.value:
                        self.log(f'AWG play underrun: lost={lost.value}')
                    k2 = min(free.value, self.exc_n - sent)
                    if k2 > 0:
                        chunk = (c_double * k2).from_buffer(self._exc, sent * sizeof(c_double))
                        self.dwf.FDwfAnalogOutNodePlayData(self.hdwf, ch, node, chunk, c_int(k2))
                        sent += k2
                    awg_stream_s += time.perf_counter() - t_awg0
                time.sleep(0.001)
            loop_s = time.perf_counter() - t_cap0
            timing['adc_capture_s'] = max(0.0, loop_s - usb_acc_s - awg_stream_s)
            timing['awg_config_s'] += awg_stream_s
        finally:
            t_stop0 = time.perf_counter()
            self.dwf.FDwfAnalogOutConfigure(self.hdwf, ch, c_bool(False))
            timing['awg_config_s'] += time.perf_counter() - t_stop0

        t_copy0 = time.perf_counter()
        self._last_data[0] = list(buf[0])
        self._last_data[1] = list(buf[1])
        timing['usb_transfer_s'] = usb_acc_s + (time.perf_counter() - t_copy0)
        timing['ad_total_s'] = time.perf_counter() - t_all0
        self.last_timing = timing

    def adgetResult(self, freqs=None, method='dft', window='hann'):
        """Acquire once and return flat list [freq0, rms0, ref0, phase0, freq1, rms1, ref1, phase1, ...]:
        rms_k and ref_k are the per-frequency RMS voltages (integrated over all 16384 samples via windowed DFT/DLIA)
        of the measurement channel and excitation reference channel at each excitation frequency component,
        and phase_k is the phase difference (deg) of the measurement channel relative to the reference channel.
        When freqs is omitted, self.exc_freqs parsed from excitation.csv is used."""
        t_all0 = time.perf_counter()
        self.adsingleAcquisition()
        timing = dict(self.last_timing)

        t_dsp0 = time.perf_counter()
        if freqs is None:
            freqs = self.exc_freqs
        freq, amp_m, amp_r, phase_diff = self.calcPhaseDiff(freqs, method=method, window=window)
        inv_sqrt2 = 1.0 / math.sqrt(2.0)
        rms_m = amp_m * inv_sqrt2
        rms_r = amp_r * inv_sqrt2
        row = []
        for f, rm, rr, ph in zip(freq, rms_m, rms_r, phase_diff):
            row.extend([float(f), float(rm), float(rr), float(ph)])
        timing['dsp_demod_s'] = time.perf_counter() - t_dsp0
        timing['ad_total_s'] = time.perf_counter() - t_all0
        self.last_timing = timing
        return row

    def calcDLIA(self, data, freqs, fs=None, sos=None, order=4, fc=15.0):
        """Digital lock-in amplifier: returns (freq, amp, phi_deg), where data = A*sin(2*pi*f*t + phi), with t=0 at the first sample.
        Takes the last sample point of the low-pass filter output; record length should exceed filter settling time.
        sos defaults to Butterworth (order, cutoff fc Hz; 4th-order 15 Hz gives ~ -66 dB at 100 Hz)."""
        fs = self.sample_rate if fs is None else fs
        data = np.asarray(data, dtype=float).ravel()
        freq = np.atleast_1d(np.asarray(freqs, dtype=float)).ravel()
        if np.any(freq <= 0) or np.any(freq >= fs / 2):
            self.log('calcDLIA: some frequencies are outside (0, fs/2)')
        if sos is None:
            sos = signal.butter(order, fc, fs=fs, output='sos')

        w = 2 * np.pi * freq[:, None] * (np.arange(data.size) / fs)[None, :]
        X = signal.sosfilt(sos, data * np.cos(w), axis=-1)[:, -1]
        Y = signal.sosfilt(sos, data * np.sin(w), axis=-1)[:, -1]
        # data = A*sin(w+p): X -> (A/2)*sin(p), Y -> (A/2)*cos(p)
        amp = 2 * np.hypot(X, Y)
        phi = np.degrees(np.arctan2(X, Y))
        return freq, amp, phi

    def calcWindowedDFT(self, data, freqs, fs=None, window='hann'):
        """Windowed single-frequency DFT (correlation integral): returns (freq, amp, phi_deg), using the same convention as calcDLIA
        (data = A*sin(2*pi*f*t + phi), with t=0 at the first sample). Difference from calcDLIA: instead of taking the final value
        after low-pass filtering, it takes a weighted average over the entire window, fully utilizing all sample points without settling time loss.
        It achieves higher precision for the same window length (variance achieves the Cramer-Rao lower bound under white noise) and requires shorter acquisition time for equivalent precision.
        When window is None or 'rect', no window is applied; otherwise scipy.signal.get_window is used."""
        fs = self.sample_rate if fs is None else fs
        data = np.asarray(data, dtype=float).ravel()
        freq = np.atleast_1d(np.asarray(freqs, dtype=float)).ravel()
        if np.any(freq <= 0) or np.any(freq >= fs / 2):
            self.log('calcWindowedDFT: some frequencies are outside (0, fs/2)')
        n = data.size
        w = np.ones(n) if window in (None, 'rect') else signal.get_window(window, n)
        wn = w / w.sum()

        ang = 2 * np.pi * freq[:, None] * (np.arange(n) / fs)[None, :]
        X = (wn[None, :] * data[None, :] * np.cos(ang)).sum(axis=-1)
        Y = (wn[None, :] * data[None, :] * np.sin(ang)).sum(axis=-1)
        # data = A*sin(w+p): X -> (A/2)*sin(p), Y -> (A/2)*cos(p)
        amp = 2 * np.hypot(X, Y)
        phi = np.degrees(np.arctan2(X, Y))
        return freq, amp, phi

    def calcPhaseDiff(self, freqs, fs=None, method='dft', window='hann'):
        """Returns (freq, amp_m, amp_r, phase_diff_deg): amplitudes of the measurement channel (self.channel) and
        excitation reference channel (1-self.channel) at each frequency, along with the phase difference of the measurement channel relative to the reference channel,
        based on data from the most recent adsingleAcquisition() (self._last_data).
        method='dft' (default, calcWindowedDFT) or 'dlia' (calcDLIA)."""
        data_meas = self._last_data[self.channel]
        data_ref = self._last_data[1 - self.channel]
        if method == 'dft':
            freq, amp_m, phi_m = self.calcWindowedDFT(data_meas, freqs, window=window)
            _, amp_r, phi_r = self.calcWindowedDFT(data_ref, freqs, window=window)
        elif method == 'dlia':
            freq, amp_m, phi_m = self.calcDLIA(data_meas, freqs)
            _, amp_r, phi_r = self.calcDLIA(data_ref, freqs)
        else:
            raise ValueError(f'unknown method: {method}')
        phase_diff = ((phi_m - phi_r + 180) % 360) - 180  # wrap to (-180, 180]
        return freq, amp_m, amp_r, phase_diff

    def calcRMS(self, data):
        dcbias = statistics.mean(data)
        # temp = data - dcbias
        temp = [x - dcbias for x in data]
        length = len(temp)
        sum_of_squares = sum(x ** 2 for x in temp)
        rms = math.sqrt(sum_of_squares / length)
        return rms


# rewrite functions in Signal-&-Slot mechanism
    def log(self, msg):
        self.sig_msg.emit(msg)
