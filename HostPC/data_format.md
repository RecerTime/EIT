# 数据存储格式说明 / Data Storage Format

本文档描述 `control.py` 运行一次完整测量（`Control.start_measurement()`）后生成的输出文件结构，中英双语对照。

This document describes the output files produced by one full measurement run (`Control.start_measurement()` in `control.py`), in both Chinese and English.

---

## 1. 输出目录与文件 / Output Directory and Files

**中文**：用户在界面上选择保存目录后，`Qlog.selectDir(folder_path)` 会在该目录下创建一个以当前时间命名的子目录 `YYYYMMDD_HHMMSS/`（例如 `20260903_143012/`），每次点击开始都会新建一个这样的子目录，不会覆盖之前的运行结果。子目录内包含两个文件：

- `data.csv` —— 结构化的测量结果（本文重点）
- `log.txt` —— 逐条测量的纯文本流水日志（每次测量追加一行，包含位置/注入/测量电极编号、当前进度百分比等，用于人工核对运行过程，不用于程序化解析）

**English**: After the user picks a save folder in the UI, `Qlog.selectDir(folder_path)` creates a timestamped subfolder `YYYYMMDD_HHMMSS/` (e.g. `20260903_143012/`) inside it. Each run creates a new subfolder rather than overwriting previous results. The subfolder contains two files:

- `data.csv` — the structured measurement results (the focus of this document)
- `log.txt` — a plain-text, line-per-measurement audit trail (position/injection/measurement electrode numbers, progress percentage, etc.), meant for human inspection, not programmatic parsing

---

## 2. `data.csv` 总体结构 / Overall Structure of `data.csv`

**中文**：整个测量会依次移动电极架到 4 种位置组合（对应 EIT 系统的 4 个物理层）。每种位置组合的测量结果单独构成一个"块"（block），4 个块按顺序纵向排列在同一个 `data.csv` 文件里，块与块之间用 **5 个空行**分隔。

**English**: The full run moves the electrode rack through 4 position combinations (corresponding to the 4 physical layers of the EIT system). The results for each position combination form one **block**; the 4 blocks are stacked vertically in the same `data.csv` file, separated from each other by **5 blank rows**.

```
[Block 1: Position 1]
...
(空行 x5 / 5 blank rows)
[Block 2: Position 2]
...
(空行 x5 / 5 blank rows)
[Block 3: Position 3]
...
(空行 x5 / 5 blank rows)
[Block 4: Position 4]
...
```

---

## 3. 单个块的结构 / Structure of One Block

**中文**：每个块由一个"表头行"和若干"数据行"组成。

**English**: Each block consists of one header row followed by several data rows.

### 3.1 表头行 / Header row

**中文**：块的第一行只有一个单元格，内容为：

```
Position {位置序号}: {pos_up},{pos_down}
```

- `位置序号`：从 1 开始，表示这是第几个位置组合（1-4）
- `pos_up`：上层电极架对应电机（motor1）的目标位置数值
- `pos_down`：下层电极架对应电机（motor2）的目标位置数值

例如 `Position 1: 999,0` 表示第 1 个位置组合，电机 1 的目标位置是 999，电机 2 的目标位置是 0。这两个数值是电机的原始位置指令值（编码器/步数），不是物理距离单位。

**English**: The first row of a block contains a single cell:

```
Position {position_index}: {pos_up},{pos_down}
```

- `position_index`: 1-based index of this position combination (1–4)
- `pos_up`: target position value sent to motor 1 (driving the upper electrode rack)
- `pos_down`: target position value sent to motor 2 (driving the lower electrode rack)

For example, `Position 1: 999,0` means position combination #1, with motor 1's target at 999 and motor 2's target at 0. These are raw motor position setpoints (encoder/step units), not physical distance units.

### 3.2 数据行 / Data rows

**中文**：表头行之后是 16 行数据，**每一行对应一种激励模式（injection pattern）**，**每一列对应一个测量电极对（measurement pair）**。当前配置下：

- 注入序列 `injseq_up = injseq_down = [1, 2, ..., 16]`：第 N 行对应第 N 个注入模式（即电极编号 N）
- 测量序列 `measureseq_up = [1, 2, ..., 16]`，`measureseq_down = [9, 10, ..., 16, 1, 2, ..., 8]`（比 up 错开 8 位）：第 M 列对应第 M 个测量组合

所以块内是一个 **16 行 × 16 列**的矩阵。每个单元格里存的是**一次完整测量结果的 JSON 字符串**
（由 `Qlog.py: Qlog._serialize_cell()` 序列化，来自 `ad.py: Qad.adgetResult()` 的返回值），
字段如下：

| 字段 | 含义 | 单位 |
|---|---|---|
| `rms` | 测量通道原始波形去除直流偏置后的 RMS 电压 | V |
| `freq` | 激励信号的各频率分量（从 `excitation.csv` 表头解析，当前为 4 个：73/207/5013/10355 Hz） | Hz |
| `amp` | 测量通道在 `freq` 各频率下解调出的幅值（与 `freq` 一一对应） | V |
| `phase_diff` | 测量通道相对激励参考通道（示波器另一通道）在 `freq` 各频率下的相位差，已 wrap 到 (-180°, 180°] | ° |

例如单元格内容可能是：
```json
{"rms": 0.0231, "freq": [73.0, 207.0, 5013.0, 10355.0], "amp": [0.053, 0.189, 0.138, 0.064], "phase_diff": [-0.04, -0.003, 0.005, -0.007]}
```
读取时用 `json.loads(cell)` 即可还原成字典。`freq` 对每个格子都是同一组值（由激励信号本身决
定，不随测量点变化），之所以每个格子都重复存一份，是为了让每个格子自身就是一条完整、可独立
解析的记录，不依赖读取其他格子或外部配置。

**English**: After the header row come 16 data rows. **Each row corresponds to one injection
pattern**, and **each column corresponds to one measurement pair**. With the current
configuration:

- Injection sequences `injseq_up = injseq_down = [1, 2, ..., 16]`: row N corresponds to injection pattern N (electrode number N)
- Measurement sequences `measureseq_up = [1, 2, ..., 16]`, `measureseq_down = [9, 10, ..., 16, 1, 2, ..., 8]` (offset by 8 relative to `measureseq_up`): column M corresponds to measurement pair M

So each block is a **16-row × 16-column** matrix. Each cell holds a **JSON string for one
complete measurement result** (serialized by `Qlog.py: Qlog._serialize_cell()` from the return
value of `ad.py: Qad.adgetResult()`), with these fields:

| Field | Meaning | Unit |
|---|---|---|
| `rms` | RMS voltage of the measurement channel's raw waveform after DC-bias removal | V |
| `freq` | The excitation signal's frequency components (parsed from the `excitation.csv` header; currently 4: 73/207/5013/10355 Hz) | Hz |
| `amp` | The measurement channel's demodulated amplitude at each frequency in `freq` (same order) | V |
| `phase_diff` | The measurement channel's phase relative to the excitation reference channel (the scope's other channel) at each frequency in `freq`, wrapped to (-180°, 180°] | ° |

Example cell content:
```json
{"rms": 0.0231, "freq": [73.0, 207.0, 5013.0, 10355.0], "amp": [0.053, 0.189, 0.138, 0.064], "phase_diff": [-0.04, -0.003, 0.005, -0.007]}
```
Parse it back with `json.loads(cell)`. The `freq` values are identical across every cell (they
come from the excitation signal itself, not from the measurement point); they are repeated in
every cell so that each cell is a complete, independently parseable record that doesn't depend on
reading any other cell or external configuration.

### 3.3 跳过的单元格 / Skipped cells

**中文**：当测量电极编号与激励电极编号重合时（`meas_up == inj_up` 或 `meas_down == inj_down`，两者任一命中即算重合），该点不会真正驱动 ad 采集，对应单元格在 CSV 中留空（空字符串）。这是四极法（tetrapolar）测量的常见做法：避免电流注入电极和电压测量电极重合导致的接触阻抗误差。

**English**: When the measurement electrode number coincides with the injection electrode number (`meas_up == inj_up` or `meas_down == inj_down`, either match counts as a coincidence), that point is skipped — no ad acquisition is performed, and the corresponding CSV cell is left blank (empty string). This is standard practice in tetrapolar measurements, avoiding contact-impedance error from reusing the same electrode for current injection and voltage sensing.

---

## 4. 电极选通与四极法接线 / Electrode Switching and Tetrapolar Wiring

**中文**：每个测量点在采集前，会通过 Modbus 控制两块 CH446 交叉开关板（`addr0` = 上层电极架，`addr1` = 下层电极架）建立四个连接，构成一次四极法测量：

| 连接 | 板地址 | 电极 | ad 信号 |
|---|---|---|---|
| 电流注入+ | addr0（上层） | `inj_up` | W1（激励源） |
| 电流注入-（回路） | addr1（下层） | `inj_down` | GND（公共地） |
| 电压测量+ | addr0（上层） | `meas_up` | IN1+ |
| 电压测量- | addr1（下层） | `meas_down` | IN1- |

这也是为什么 `injseq`/`measureseq` 都同时有 `_up`/`_down` 两个变体：`_up` 对应上层电极架，`_down` 对应下层电极架，二者在同一次测量中协同工作。

**English**: Before each acquisition, the two CH446 crosspoint boards (`addr0` = upper rack, `addr1` = lower rack) are configured over Modbus to make four connections, forming one tetrapolar measurement:

| Connection | Board address | Electrode | ad signal |
|---|---|---|---|
| Current source (+) | addr0 (upper) | `inj_up` | W1 (excitation source) |
| Current return (−) | addr1 (lower) | `inj_down` | GND (common) |
| Voltage sense (+) | addr0 (upper) | `meas_up` | IN1+ |
| Voltage sense (−) | addr1 (lower) | `meas_down` | IN1− |

This is why both `injseq` and `measureseq` have `_up`/`_down` variants: `_up` addresses the upper rack, `_down` addresses the lower rack, and the two work together for a single measurement.

---

## 5. 写入时机 / Write Timing

**中文**：`data.csv` 在 `Qlog.creatfiles()` 时被打开一次并保持打开状态；测量过程中的每次写入（表头行、数据行、块间空行）都写进这个已打开文件的缓冲区，并不会立即落盘。测量流程结束时（正常完成或抛出异常）都会调用 `Qlog.flush()` 把缓冲区内容刷新到磁盘。也就是说：

- 正常跑完全部测量：结束后一次性看到完整文件
- 中途出错：`finally` 块仍会执行 `flush()`，已经采集到的部分数据会被保留
- 如果进程被强制终止（断电、被杀等非 Python 异常的崩溃），尚未 `flush()` 的数据会丢失

**English**: `data.csv` is opened once in `Qlog.creatfiles()` and kept open. Every write during the run (header rows, data rows, block gaps) goes into that open file's buffer and is not immediately persisted. `Qlog.flush()` is called when the run ends — whether it completes normally or raises an exception — to push the buffer to disk. In other words:

- On a normal completed run: the full file becomes visible on disk only at the end
- On a mid-run error: the `finally` block still calls `flush()`, so whatever data was already collected is preserved
- If the process is forcibly terminated (power loss, killed process, a crash that isn't a caught Python exception), any not-yet-flushed data is lost

---

## 6. 完整示例 / Full Example

**中文**：以下是按当前配置（4 个位置、16×16 网格）生成的 `data.csv` 开头部分示意（`...` 表示省略的数值列）：

**English**: Below is a sketch of the start of `data.csv` under the current configuration (4 positions, 16×16 grid per block); `...` denotes omitted values:

```csv
"Position 1: 999,0"
,"{""rms"": 0.0231, ""freq"": [73.0, 207.0, 5013.0, 10355.0], ""amp"": [0.053, 0.189, 0.138, 0.064], ""phase_diff"": [-0.04, -0.003, 0.005, -0.007]}",...
"{""rms"": 0.0245, ""freq"": [73.0, 207.0, 5013.0, 10355.0], ""amp"": [0.051, 0.183, 0.141, 0.062], ""phase_diff"": [1.12, 0.67, -0.31, 0.08]}",,...
...
(5 blank rows)
"Position 2: 999,666"
,"{""rms"": 0.0233, ...}",...
...
(5 blank rows)
"Position 3: 666,333"
...
(5 blank rows)
"Position 4: 333,0"
...
```

**中文**：第 1 行第 1 列留空，是因为 `injseq_up[0]=1` 与 `measureseq_up[0]=1` 相同（激励电极和测量电极重合）而被跳过；第 2 行第 2 列同理留空。CSV 里 JSON 字符串内部的双引号按 CSV 转义规则被写成两个双引号（`""`），这是标准 CSV 转义，不是数据错误，用任何标准 CSV 解析器（Python `csv` 模块等）读取后会自动还原成单个双引号的合法 JSON。

**English**: The first row's first column is blank because `injseq_up[0]=1` equals `measureseq_up[0]=1` (the injection and measurement electrode coincide), so that point is skipped; the same applies to row 2, column 2. The doubled double-quotes (`""`) inside the JSON string are standard CSV escaping, not a data error — any standard CSV parser (e.g. Python's `csv` module) will unescape them back into valid JSON with single double-quotes.

---

## 7. 相关代码位置 / Related Code Locations

| 内容 / Content | 位置 / Location |
|---|---|
| 测量主循环 / Main measurement loop | `control.py: Control.start_measurement()` |
| 位置/注入/测量序列定义 / Position/injection/measurement sequence definitions | `control.py: Control.__init__()` |
| 单次测量结果（dict）/ Single measurement result (dict) | `ad.py: Qad.adgetResult()`（内部调用 `calcPhaseDiff()` → `calcWindowedDFT()`/`calcDLIA()`） |
| CSV 写入方法 / CSV writer methods | `Qlog.py: writePositionHeader / writeMeasurementRow / writeBlockGap / flush` |
| 单元格 JSON 序列化 / Cell JSON serialization | `Qlog.py: Qlog._serialize_cell()` |
| RMS 计算 / RMS calculation | `ad.py: Qad.calcRMS()` |
| 电极选通协议 / Electrode switching protocol | `ModbusManager.py: CrossPointConnect / CrossPointReset`；固件 / firmware: `MCU/bsp/bsp.c` |