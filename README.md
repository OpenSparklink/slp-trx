# SLP 双路 GTX 发射链仿真

[数学模型与器件仿真](docs/model-and-simulation.md) · [等效原理图](docs/reference/circuit.svg) · [4 UI 参考网表](docs/reference/ring_4.cir) · [参考指标](docs/reference/metrics.json)

本工程从 SystemVerilog 生成的双路串行字流出发，使用 Python 和 ngspice 验证电阻合成、LC 成形、上变频和射频滤波后的 50 Ω 端口波形。

默认配置使用 7.9872 GHz 载频和两路 3.9936 Gbit/s 串行输出。4 UI 正脉冲在四二极管环模型中扣除空闲基线后，−10 dB 带宽约为 567.8 MHz。所有指标均为离线仿真结果，尚未进行板级实测。

## 快速开始

**本机或完整 ZIP 用户**可直接用浏览器打开 `results/index.html`，无需安装依赖。使用 `./run.sh --verify` 可检查现有网表、报告、波形和 I/Q 数据的一致性。

**首次检出 Git 仓库**时，先用 Python 3.10 或更新版本和 NumPy 做快速测试。测试只读取仓库内的小型参考文件。

~~~sh
python3 -m venv .venv
.venv/bin/python3 -m pip install -r requirements.txt
./run.sh --test
~~~

仿真需要 ngspice。RTL 交叉校验还需要 Verilator、C++ 编译器和 make。macOS 上可用 `brew install ngspice verilator` 安装仿真工具。安装后在工程根目录运行

~~~sh
# 快速仿真与核对，报告位于 trial/results/index.html
./run.sh --quick
./run.sh --verify trial

# 6 UI 示例，单独存放输出
./run.sh --quick --config configs/example.json --out runs/6ui
./run.sh --verify runs/6ui

# 全量仿真及分发包。复用与网表匹配的整帧缓存
./run.sh --cache raw
./run.sh --verify
./run.sh --package
~~~

全量仿真会更新根目录的 `spice/` 和 `results/`。实验参数可通过 `--config` 覆盖，建议使用独立的 `--out` 和 `--cache` 目录保留基准结果。缺少 Verilator 时，`./run.sh --quick --no-rtl` 可用 Python 字流完成器件仿真。使用 `SLP_PYTHON` 可指定 Python 解释器。

## 工程结构

| 位置 | 内容 |
|---|---|
| [configs](configs/) | [默认配置](configs/default.json) 与 [6 UI 覆盖示例](configs/example.json) |
| [rtl](rtl/) | [双路发射模块](rtl/slp_tx.sv) 和 [Verilator 测试平台](rtl/tb.sv) |
| [slp_tx](slp_tx/) | [主流程](slp_tx/__main__.py)、[数学模型](slp_tx/model.py)、[电路生成](slp_tx/circuit.py)、[波形分析](slp_tx/analyze.py)、[结果校验](slp_tx/verify.py) 和报告模板 |
| [tests](tests/) | 配置、双路字流、参考网表与脉冲带宽的回归测试 |
| [docs](docs/) | 数学推导、仿真边界与默认工况的参考快照 |
| [tools](tools/) | 生成带报告和 I/Q 数据的离线分发包 |

## 仿真产物

Git 只保存源码、输入、文档和 `docs/reference/` 中的固定参考文件。表中各目录由本机运行生成，均已纳入忽略规则。

| 位置 | 内容 |
|---|---|
| `results/` | 交互报告 `index.html`、原理图、CSV、指标 JSON 和两套 I/Q 数据 |
| `spice/` | 单脉冲、容差和整帧 ngspice 网表 |
| `raw/` | 两种整帧仿真的原始波形、日志和网表摘要，默认工况共约 857 MB |
| `trial/`、`runs/` | 快速仿真与自定义试验 |
| `dist/` | `SLP_GTX_TX_simulation.zip`，含已校验的结果，省略原始波形和 Git 元数据 |

默认参数的参考文件保持固定。重新运行仿真只更新输出目录，便于将新结果与已提交的基准进行比较。
