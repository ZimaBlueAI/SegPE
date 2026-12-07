# 按建库和测序条件训练条码替换模型

本开发分支允许把带独立标签的对照读段用于训练，并在 Rust 的 `segpe layout` 命令中显式加载模型。它学习同一建库与测序条件下观察到的**合并误差**，具体到条码位置、参考碱基、质量区间和实际读出的碱基。仅凭最终 FASTQ 无法分开估计由建库、仪器、碱基识别分别造成的误差。要归因需交叉安排建库与测序对照。当前只训练四碱基替换，固定位置插入缺失、引物截断、串样和 CygnusBio 的分轮符号误差需要不同的数据模型。

## 准备输入和训练

`panel.tsv` 每行是样本名和该段的参考条码。`plate01.tsv` 等对照文件每行是独立来源标签、实际观测的完整条码和对应的 Phred+33 质量串。均使用制表符、无表头。同一段所有样本长度相同，按照 FASTQ 实际方向提取；阴性标为 UNKNOWN。训练只使用带独立真值的阳性，不用本程序自己的分样结果作标签。阴性保留给阈值选择和检验。

```sh
python scripts/learn_panel.py update --panel panel.tsv --cohort libA-chemA-R1 --batch plate01 --data plate01.tsv --out first.json
python scripts/learn_panel.py update --panel panel.tsv --cohort libA-chemA-R1 --batch plate02 --data plate02.tsv --model first.json --out second.json
python scripts/learn_panel.py export --panel panel.tsv --cohort libA-chemA-R1 --model second.json --segment R1-prefix --out substitutions.tsv
segpe layout --inputs inputs.tsv --samples samples.tsv --errors 1 --quality-odds 4 --neighbor-odds 1.5 --quality-model substitutions.tsv --quality-cohort libA-chemA-R1 -o calibrated-output
```

参考名和参考序列必须与 samples.tsv 在所选段逐一对应。可选择 R1-prefix、R1-suffix、R2-prefix、R2-suffix、I1、I2。训练时第一个位置必须对应该段第一个碱基，包括该段已声明的固定序列。每个模型文件描述一个段，可重复指定 --quality-model 以同时加载不同段的校准表；未提供模型的段使用 Phred 基线。程序会在发布输出前拒绝不匹配的样本表或 cohort。cohort 是用户提供的标识，软件无法自动发现同名试剂发生漂移。

训练计数向 Phred 基线平滑。Rust 在开始运行时算好位置、Q 值和四种读出之间的概率，因此逐 read 分类不会调用 Python。共同固定碱基用于定位，不为样本身份重复计分。--quality-odds 比较候选与另一已知样本、四碱基均匀未知来源；--neighbor-odds 额外比较“获胜候选的一个可变位置被均匀替换”这一替代假设。后者考虑每个可变位置的三个替换，其中也可能包含有效样本条码。两项均为似然比，不能直接换算成本批次的正确概率。精确命中、歧义 indel 和预算外候选沿用已有规则。

## 如何衡量 ACC 和速度

ACC 的分子是“已知样本归属与剪切均正确”加“未知样本正确拒收”，分母是全部模板。敏感性以全部已知模板为分母。未知误收率以全部未知为分母。所有测试同时验证输出 ID、无重复或丢失、剪切后序列和质量。输出到 ambiguous 和 unclassified 均算拒收。ACC 随实际样本中未知比例改变。

这次使用 24 个 8 nt 条码，同协议的两块合成训练板各 15,000 个分子。条码对存在位置特异的系统替换，所有类别还根据提前采样的 Q 值注入错误。未知来源是真实条码只改一个碱基形成的负对照。另一块 18,000 条验证板用于选择阈值。按验证板固定三种工作点：最高 ACC、未知误收率不高于未训练 Phred 的前提下最大化 ACC、以及目标误收率 1% 的工作点。独立测试板、改变系统替换方向的测试板和速度测试各用不同种子，不参与选择。前两轮开发运行均保留在档案中，最终参数以 03_operating_points 为准。

| 独立同协议测试板，18,000 条 | ACC | 已知回收率 | 未知误收率 | 已知错分数 |
|---|---:|---:|---:|---:|
| 原 Phred，64 | 86.58% | 85.07% | 7.54% | 142 |
| 训练，4 / 1.5（平衡） | 87.67% | 85.65% | 4.44% | 5 |
| 训练，4 / 0.25（最高 ACC） | 93.77% | 96.66% | 17.54% | 13 |
| 精确匹配（验证板严格工作点） | 84.13% | 80.33% | 1.01% | 4 |

换试剂的压力测试仅改变系统替换的方向。冻结的平衡模型在该板 ACC 为 83.28%，已知错分 719 条；未训练 Phred 为 86.33%，错分 157 条。判断能否沿用模型，应在新批次独立对照上同时检查回收、已知错分和未知误收。若这些对照不足，保留未训练模式。任何模式都可能把恰好形成合法条码的未知分子收进来。

| 单核，150,000 条另一独立合成输入 | 五次端到端中位秒 | ACC | 已知正确回收率 | 未知误收率 |
|---|---:|---:|---:|---:|
| 上一提交 6670ae3，原 Phred | 0.0965 | 86.30% | 84.80% | 7.76% |
| 本次索引，原 Phred | 0.0837 | 86.30% | 84.80% | 7.76% |
| 本次索引，训练后平衡工作点 | 0.0909 | 87.53% | 85.51% | 4.48% |
| Cutadapt 5.2，完整 5′ 锚定、允许一次替换 | 0.4660 | 71.67% | 83.53% | 75.36% |

Windows Release，单 CPU 线程，输入输出在同一工作盘，新目录写出按样本拆分的 FASTQ，计时包含进程启动到退出，不含真值评分。各程序先预热一次，之后交替顺序跑五次。Cutadapt 用其原生条码分配规则，未额外增加质量分类器。其默认平局处理及接受规则会影响未知误收和输出文件分布。训练设置比原 Phred 基线快约 6%，比本组 Cutadapt 快约 5.1 倍；不能据此推导其他盘、长 reads、GPU 或其他建库的普遍速度。两版相同 Phred 参数的输出已逐文件核对一致。

固定长度、普通四碱基 R1 前缀、只允许一次替换时，新索引保存每个观测对应的全部候选样本，包括平局。宽度、预计表大小和输入条件不合适时仍用原有逻辑。多端及 indel 分样保留原匹配路径。

## 复现

```sh
cargo build --release --locked
python scripts/check_trained_acc.py target/release/segpe.exe results/controls
python scripts/bench_trained_acc.py old/segpe.exe target/release/segpe.exe results/controls results/speed
```

速度对照另需当前 Python 环境可导入 Cutadapt 5.2，或通过 --cutadapt-path 指定独立安装目录。完整阈值统计在 scores.json，逐轮耗时在 benchmark.json；参考、阳性和阴性真值、模型和 FASTQ 输出均在对应结果目录。这里的准确性属于合成数据验证，真实跨建库、跨仪器的效果待带独立样本身份的实测。
