# OpenSparkLink · SLP TRX 收发与定位实验室

[收发模型与接口](docs/transceiver.md) · [普通测量帧配置](configs/trx.json) · [收发参考结果](docs/reference/trx-summary.json) · [GTX 发射电路](docs/model-and-simulation.md) · [收发回环网表](docs/reference/trx_2ps.cir)

`slp-trx` 从星闪超宽带脉冲普通测量帧出发，生成双路 GTX 字流或复基带波形，经过多径信道与接收机，完成同步、测距、测角、信道拼接与多普勒估计。可以分别运行发射和接收，读入外部 I/Q 或两端的时间戳，也可以用 ngspice 和 Verilator 复核信号链。

**本机和收发 ZIP** 可直接打开 [主报告](runs/reference/index.html)、[整帧有线回环](runs/wired/index.html)、[宽带示例](runs/wide/index.html) 和 [原发射链报告](results/index.html)。HTML 内含数据，断网可用。Git 只跟踪源码和小型参考快照，首次检出时请按下面的命令生成报告。

## 先跑一个收发闭环

需要 Python 3.10+ 和 NumPy。现有环境已满足依赖时可以跳过前两行。也可以用环境变量 SLP_PYTHON 指定解释器。

~~~sh
python3 -m venv .venv
.venv/bin/python3 -m pip install -r requirements.txt
./run.sh --test
./run.sh demo
./run.sh check
~~~

打开 `runs/demo/index.html` 查看结果。在 [configs/trx.json](configs/trx.json) 中可以调整帧、信道、ADC、接收判据、测距时钟和运动场景。建议复制一小部分参数到单独的 JSON，用 `--config` 覆盖，用 `--out` 隔离实验。

~~~sh
# 独立发射与接收。接收机只读取 I/Q 和已知测量配置
./run.sh tx --format sigmf
./run.sh rx --input runs/tx/tx.sigmf-meta
./run.sh rx --input runs/demo/adc.npz --out runs/replay

# 用三次独立收发估计距离，或复算记录的四个、六个时间戳
./run.sh range
./run.sh range --timestamps runs/range/timestamps.json --out runs/clock

# 宽带双片段、测角和多普勒、四信道拼接
./run.sh demo --config configs/trx-wide.json --out runs/wide
./run.sh sense
./run.sh stitch

# 批量验证和命令参数
./run.sh matrix
./run.sh sweep --trials 24
./run.sh trx --help
~~~

## 一次参考运行

下表来自 [收发基准](docs/reference/trx-summary.json)，使用信道 60、7.9872 GHz、500 MHz 档和二极管环整帧 I/Q。默认 demo 采用 Kaiser 参考波形，两者的数值会略有差别。

| 检查项 | 输入 | 实际结果 |
|---|---|---|
| 帧捕获与极性 | 16 同步 + 16 CTS，直达径输入信噪比 0 dB | 32 个符号全部接受，512 个非零码片判错 0 个 |
| 频偏与时钟 | +117 kHz，+13 ppm | +116.999 kHz，+12.39 ppm |
| 双向测距 | 8.400 m，A 与 B 相差 20 ppm | 两消息 7.8628 m，频偏校正后 8.4023 m，三消息 8.4027 m |
| 双天线与动态回波 | 61°，375 Hz | 60.98°，375 Hz，频率间隔 125 Hz |
| 独立有线电路 | 衰减 45 dB，接收本振低 120 kHz | 63,488 点 ADC，估算 120,003.13 Hz，极性全对 |
| RTL 对照 | 每路 3,968 个 32 位字，69,497 个相关位置 | 与 Python 逐项一致 |
| [码字组合](docs/reference/profiles.csv) | 80 个等长码字，8 种 K、L 组合，单径 6 dB | 128 / 128 通过 |
| [随机噪声试验](docs/reference/sweep.csv) | 9 档，每档各 24 份信号和纯噪声 | −20 dB 锁定 24 / 24，−24 dB 锁定 0 / 24，纯噪声误锁 0 / 216 |

**范围**　以上是离线仿真，距离依赖时延校准。RTL 覆盖帧调度、双路字流与复相关器，精同步和测量在 Python 运行。当前未实现安全测量、非等长码组、SLE/SLB 控制面协商或具体板卡的高速接口。未做射频实测、实时吞吐验证或标准认证。详细假设见 [收发说明](docs/transceiver.md)。

## 电路与 RTL

Verilator 需要 C++ 编译器和 make。macOS 可用 `brew install ngspice verilator` 安装仿真器。

~~~sh
./run.sh rtl
./run.sh analog
./run.sh analog --full
./run.sh rx --input runs/analog/analog/full/adc.npz --out runs/bench-rx
~~~

`analog` 使用固定的 4 UI 有线回环。默认只做 1 ps 和 2 ps 两组短脉冲。加 `--full` 会求解连续整帧并保留约 453 MiB 的原始波形。参数覆盖只作用于数字场景。原来的发射链命令保持可用。

~~~sh
./run.sh --quick
./run.sh --verify trial
./run.sh --quick --config configs/example.json --out runs/6ui
./run.sh --verify runs/6ui
~~~

## 从源码重建完整分发包

请在工程根目录运行。前两行生成并校验已有的二极管环和行为混频器整帧结果，已具备相同结果时可以跳过。完整瞬态需要数分钟和数 GB 可用空间。仅运行接收机、测距或感知算法无需执行这组命令。

~~~sh
./run.sh --cache raw
./run.sh --verify
./run.sh all --source ring --compare --trials 24 --full --out runs/reference
./run.sh check --out runs/reference
./run.sh rx --input runs/reference/analog/full/adc.npz --out runs/wired
./run.sh demo --config configs/trx-wide.json --out runs/wide
./run.sh rtl --config configs/trx-wide.json --out runs/rtl-wide
./run.sh matrix
./run.sh --package --trx
~~~

`dist/SLP_TRX_simulation.zip` 解压到 `slp-trx/`，包含工程、收发与原发射报告、可重放波形、测试向量和网表。原始求解器文件、缓存和 Git 历史留在本机。`./run.sh --package` 继续生成原发射结果包。未指定子命令的 `./run.sh` 延用发射链全量仿真，更新 `spice/` 与 `results/`。

## 代码入口

| 位置 | 用途 |
|---|---|
| [slp_trx/frame.py](slp_trx/frame.py) · [codes.json](slp_trx/codes.json) | 普通测量帧、脉冲、码字与双路字流 |
| [radio.py](slp_trx/radio.py) · [receiver.py](slp_trx/receiver.py) | 多径与接收前端、捕获、同步、首径、CIR 与 CSI |
| [measure.py](slp_trx/measure.py) · [stitch.py](slp_trx/stitch.py) | 双向测距、角度、时延多普勒和信道拼接 |
| [files.py](slp_trx/files.py) · [experiment.py](slp_trx/experiment.py) · [verify.py](slp_trx/verify.py) | I/Q 格式、批量实验与重放校验 |
| [analog.py](slp_trx/analog.py) · [rtl.py](slp_trx/rtl.py) | ngspice 有线回环、Verilator 比对 |
| [rtl](rtl/) | 参数化发送器、定点复相关器和带停顿的测试平台 |
| [slp_tx](slp_tx/) · [发射原理图](docs/reference/circuit.svg) | 原有的双路 GTX 解析模型、发射器件仿真、容差和报告 |
| [tests](tests/) · [tools](tools/) | 无需仿真器的回归测试与离线打包 |
