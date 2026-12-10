# Changelog / 更新日志

## 2026-10-23 — AD2.py: AD3 迁移 + 双通道相位测量 / AD3 migration + dual-channel phase measurement

### 1. 硬件升级适配 Analog Discovery 3 / Hardware migration to Analog Discovery 3

- **中文**：硬件从 Analog Discovery 2 升级为 Analog Discovery 3（配置：scope 2×16k，wavegen
  2×4k+2×1k）。示波器缓冲区默认点数 `n_samples` 由 8192 改为 16384；代码中所有硬编码的
  "Analog Discovery 2" 日志/注释文案改为通用的 "Analog Discovery"；更新 `readme.md` 中关于
  AD2 封装"不要修改"的说明，改为反映当前 AD3 配置。
- **English**: Hardware upgraded from Analog Discovery 2 to Analog Discovery 3 (configuration:
  scope 2×16k, wavegen 2×4k+2×1k). Default scope buffer point count `n_samples` changed from
  8192 to 16384. All hardcoded "Analog Discovery 2" log messages/comments changed to generic
  "Analog Discovery" wording. Updated the `readme.md` note that previously said the AD2 wrapper
  should not be modified, to reflect the current AD3 configuration.

### 2. 示波器双通道 stream(Record)模式采集 / Dual-channel stream(Record) mode acquisition

- **中文**：示波器同时启用两个通道（通道0=测量信号，通道1=激励参考信号，硬件共用同一套采样
  时钟/触发，天然逐点同步）；采样率改为 1 MSps；采集模式从单次(Single)改为流式(Record)，
  总采集点数仍由 `n_samples` 控制，不再受硬件 16384 点缓冲区上限限制（已用 500000 点验证）；
  新增 `v_range2` 参数，两通道可分别设置量程；移除了仅对 Single 模式有意义的
  `FDwfAnalogInTriggerPositionSet` 调用。采集循环改为轮询 `FDwfAnalogInStatusRecord` +
  `FDwfAnalogInStatusData2` 分块取数，替代原来的"等待 DwfStateDone 后一次性读出"方式。
- **English**: The oscilloscope now enables both channels simultaneously (channel 0 = measurement
  signal, channel 1 = excitation reference signal; both share the same AnalogIn sample clock and
  trigger, so they are inherently sample-synchronized). Sample rate changed to 1 MSps. Acquisition
  mode changed from Single to Record (stream) mode: total sample count is still controlled by
  `n_samples` but is no longer limited by the hardware's 16384-point buffer (verified with
  500000 points). Added a `v_range2` parameter so each channel can have its own voltage range.
  Removed the `FDwfAnalogInTriggerPositionSet` call, which only applied to Single mode. The
  acquisition loop now polls `FDwfAnalogInStatusRecord` + `FDwfAnalogInStatusData2` to pull data
  in chunks, replacing the old "wait for DwfStateDone then read once" approach.

### 3. 新增加窗DFT算法，可计算幅值/相位差 / New windowed-DFT algorithm for amplitude/phase

- **中文**：新增 `calcWindowedDFT`（加窗单频点DFT/相关积分）作为与原有 `calcDLIA`（低通滤波
  锁相放大器仿真）并列的可选算法。相比 `calcDLIA`，`calcWindowedDFT` 不存在"滤波器建立时间"
  损耗，窗口内全部采样点都参与降噪，相同窗口长度下精度更高，短窗口下也能给出准确结果（硬件
  实测：16384点/16.384ms窗口下 `calcDLIA` 因未建立完成而幅值严重失真，`calcWindowedDFT` 依然
  准确；500000点/500ms窗口下两种算法结果一致）。新增 `calcPhaseDiff(freqs, method='dft'|'dlia')`
  返回测量通道和参考通道在各频率下的幅值，以及测量通道相对参考通道的相位差（硬件实测两通道
  同时接同一激励信号时，相位差稳定在 0.01°~1° 量级，验证了双通道同步与算法正确性）。
- **English**: Added `calcWindowedDFT` (windowed single-bin DFT / correlation integration) as an
  alternative algorithm alongside the existing `calcDLIA` (lowpass-filter lock-in amplifier
  simulation). Unlike `calcDLIA`, `calcWindowedDFT` has no filter settling-time penalty — every
  sample in the window contributes to noise averaging — giving better precision for the same
  window length and accurate results even with short windows (measured on hardware: with a
  16384-point/16.384ms window, `calcDLIA`'s amplitude was severely distorted due to incomplete
  filter settling, while `calcWindowedDFT` remained accurate; with a 500000-point/500ms window,
  both algorithms agreed). Added `calcPhaseDiff(freqs, method='dft'|'dlia')`, which returns the
  measurement and reference channels' amplitude at each frequency plus the measurement channel's
  phase difference relative to the reference channel (hardware test with both channels wired to
  the same excitation signal showed phase differences on the order of 0.01°–1°, confirming both
  the dual-channel synchronization and the algorithm's correctness).

### 4. `ad2getResult()` 返回值扩展为字典 / `ad2getResult()` now returns a dict

- **中文**：`ad2getResult()` 不再只返回一个 RMS 标量，改为返回字典
  `{'rms', 'freq', 'amp', 'phase_diff'}`，其中 `freq`/`amp`/`phase_diff` 为各激励频率分量下
  测量通道的幅值和相对激励参考通道的相位差。默认频率列表 `freqs` 不再需要手动指定/硬编码，
  而是由 `_load_excitation()` 从 `excitation.csv` 文件头（如 `# 73,0,0.2505594592`）自动解析，
  存成 `self.exc_freqs`（当前为 `[73, 207, 5013, 10355]`）。
- **English**: `ad2getResult()` no longer returns only an RMS scalar; it now returns a dict
  `{'rms', 'freq', 'amp', 'phase_diff'}`, where `freq`/`amp`/`phase_diff` give the measurement
  channel's amplitude and its phase difference relative to the excitation reference channel at
  each excitation frequency. The default frequency list no longer needs to be hardcoded/passed
  manually — `_load_excitation()` now auto-parses it from the `excitation.csv` header (lines like
  `# 73,0,0.2505594592`) into `self.exc_freqs` (currently `[73, 207, 5013, 10355]`).

### 5. control.py + Qlog.py 适配字典返回值，CSV 格子存 JSON / control.py + Qlog.py adapted to the dict return value, CSV cells store JSON

- **中文**：`control.py: start_measurement()` 里把变量 `rms` 改名为 `result`（现在是
  `ad2getResult()` 返回的 dict，不再是单个 RMS 浮点数），清理了一行已失效的重复调用注释；
  `row_values.append(result)` 直接把 dict（或跳过电极重合点时的 `""`）交给 `Qlog`，不在
  `control.py` 里手动序列化。`Qlog.py` 新增 `Qlog._serialize_cell()`：把 dict 结果（`freq`/
  `amp`/`phase_diff` 等 numpy 数组先转 `.tolist()`）用 `json.dumps` 序列化成一个 JSON 字符串，
  `writeMeasurementRow()` 改用它处理每个格子，使每次测量的完整结果（rms + 4个频率的幅值/
  相位差）存在 `data.csv` 的一个格子里，且能用 `json.loads` 准确解析回来（已用模拟数据端到端
  验证，含 CSV 转义/空格子两种情况）。`UIupdate` 信号签名/传参本次未改动（原本就没真正把结果
  传给 UI，`sigCommand_handle` 也完全没用这个值）。同步更新了 `data_format.md` 第 3.2/6/7 节，
  说明新的 JSON 格子格式及各字段含义。
- **English**: In `control.py: start_measurement()`, renamed the variable `rms` to `result`
  (it is now the dict returned by `ad2getResult()`, not a single RMS float), and removed a stale,
  already-dead duplicate-call comment line. `row_values.append(result)` now passes the dict (or
  `""` for skipped electrode-overlap points) straight to `Qlog`, with no manual serialization in
  `control.py`. Added `Qlog.py: Qlog._serialize_cell()`, which serializes a dict result (numpy
  array fields `freq`/`amp`/`phase_diff` converted via `.tolist()` first) into a JSON string via
  `json.dumps`; `writeMeasurementRow()` now uses it for every cell, so each measurement's full
  result (rms + per-frequency amplitude/phase difference for all 4 frequencies) is stored in a
  single `data.csv` cell and can be parsed back accurately with `json.loads` (verified end-to-end
  with simulated data, covering both CSV-escaping and empty-cell cases). The `UIupdate` signal's
  signature/arguments were left unchanged this round (the result was never actually passed to the
  UI before, and `sigCommand_handle` doesn't use that value anyway). Updated `data_format.md`
  sections 3.2/6/7 accordingly to document the new JSON cell format and its fields.

### 备注 / Notes

- **中文**：调试中发现，若 WaveForms 官方上位机占用着设备，`FDwfDeviceOpen` 会静默失败
  （返回句柄为0），而代码本身未检查任何 dwf 调用的返回值，导致日志误报"已打开/已配置"等信息、
  采集阶段才因收不到数据而超时。使用前请确认 WaveForms 上位机已关闭。
- **English**: During debugging we found that if the official WaveForms desktop application has
  the device open, `FDwfDeviceOpen` fails silently (returns a null handle). Since the code does
  not check the return value of any dwf call, the log misleadingly reports success ("opened",
  "configured", etc.) and the failure only surfaces later as an acquisition timeout. Make sure
  the WaveForms desktop application is closed before running this code.

- `control.py: position_up`/`position_down` 当前只配置了 `[0]`（单个位置），4 个位置的完整列表
  被临时注释掉——这是有意的临时测试配置，不是 bug，本轮工作未触碰，也不打算据此改
  `data_format.md`。
- **English**: `control.py`'s `position_up`/`position_down` are currently set to `[0]` (a single
  position) with the full 4-position lists commented out — this is an intentional temporary test
  configuration, not a bug; left untouched this round, and `data_format.md` was not changed to
  match it.