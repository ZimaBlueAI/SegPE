# 育种批次中的面板检查与增量校准

## 实验性 R1 指纹核对

已知靶向扩增子的两处 SNP 在正向 R1 中位置固定时，可通过独立分型的样本指纹核对 UDI 纠错。需要先核实两侧序列在目标材料中能定位到预期位点，且该段不与索引重叠。本入口直接检查声明的位置，仅适用于这种布局。样本表以外的独立阴性与同家系近亲应单独检验。

```sh
segpe layout --inputs inputs.tsv --samples samples.tsv --errors 2 --udi-max-mismatch-q 10 --r1-fingerprint genotypes.tsv --confirm-double-rescue -o results
```

`genotypes.tsv` 第一行为五个制表符分隔字段：`r1-two-snp-v1`、R1 的零起始偏移、左侧序列、中间序列、右侧序列。读段结构为左侧序列、SNP1、中间序列、SNP2、右侧序列。两侧各至少 8 bp，三段均为字面 A/C/G/T。后续每行是样本名、SNP1 和 SNP2 的已知等位基因集合，各用一个 IUPAC 字母表示（例如 R 表示 A/G）。样本名应与样本表一一对应；只有独立确认的基因型才宜用作指纹。

精确 UDI 沿用原判定。单端索引纠错后，仅在两处 SNP 质量都至少 Q30、侧翼完全匹配、且两处均与该样本矛盾时拒收。开启 `--confirm-double-rescue` 后，两端索引都需纠错的候选还要求两处 SNP 均与候选相容；没有覆盖、证据不完整或相互矛盾时不救回。缺失的基因型不能作阳性支持：用于双端救回的面板应填写有独立实验支持的等位基因，避免以 N 占位。重建方向不同、随机片段和未验证的 HyperSeq 布局尚未验收。使用前应逐个体检查覆盖率、错拒率、串样及耗时。

## HyperSeq 育种文库的批次模型

先用本次建库记录核实条码位置、方向和样本表。下面例子适用于 I1、I2 都有独立测序文件的布局。每个条码段分别准备参考表（样本名称、参考条码）和对照表（独立样本来源、观测条码、质量字符串）。将索引统一为样本表使用的方向，反向互补时同时反转质量串。每个实验批提供一个 JSON，例如：

```json
{"library_protocol":"HyperSeq","library_lot":"L01","platform":"instrument-A","chemistry":"chem-A","sequencing_lot":"S01","orientation":"forward","run":"run01","plate":"plate01","individuals":{"A":"plant01","B":"plant02"}}
```

对 I1、I2 分别运行下面的训练和导出（示例为 I1）。同条件的下一批用新的输出名，传入上一版快照作为 `--model`。如两个段的方向不同，各自使用对应的元数据。不同个体必须用稳定且不重复的来源 ID，技术重复沿用原 ID。训练归属应来自独立对照。

```sh
python scripts/learn_panel.py update --panel I1.panel.tsv --data I1.controls.tsv --segment I1 --batch plate01 --batch-metadata plate01.json --cohort HyperSeq-L01-S01 --out I1.snapshot.json
python scripts/learn_panel.py export --panel I1.panel.tsv --segment I1 --model I1.snapshot.json --cohort HyperSeq-L01-S01 --out I1.model.tsv
segpe layout --inputs inputs.tsv --samples samples.tsv --errors 1 --quality-odds 4 --neighbor-odds 1 --quality-cohort HyperSeq-L01-S01 --quality-model I1.model.tsv --quality-model I2.model.tsv -o output
```

用 `evaluate` 替换 `update`，指定已训练的 `--model`、新板、新 run 和独立个体，可得到逐个体的单段评分。Rust 输出的两段联合分样需另按真值核验。更换建库或测序试剂批时，可先在独立对照上评估旧快照；训练新批次时另建快照。Rust 会拒绝重复段和条件指纹不同的模型。阈值是运行示例，实际应在独立验证板上选择。快照当前由操作者显式选用。

## 面板可辨识性

```powershell
segpe inspect --inputs inputs.tsv --samples samples.tsv --errors 1 > panel-inspect.tsv
```

使用与 layout 相同的清单，可以在 FASTQ 生成前运行。报告列出每个参考行的一个最近竞争样本，以及所有距离为零或距离不超过两倍替换预算的跨样本行对。多行别名可能产生重复样本对。场景包括完整观测、分别去掉一轮或一个来源、所有样本的 R1 前缀同步少 1 或 2 nt。NA 表示没有可比较对手。

距离按声明字母表的无误差观测计算。IUPAC 输入默认按四碱基读出检查；M/K 单轮应显式写 M=AC,K=GT。相交的参考集合视为有兼容观测。不同端模式长度只比较重叠的锚定部分，缺源时只评估剩余信息。collision 表示存在可能的不可辨识情形。报告衡量替换距离，不估计 indel 概率，也不预测某个 read 的质量和剪切边界。检查开销随参考行数呈平方增长。

## 批内识别加速

```powershell
segpe layout --inputs inputs.tsv --samples samples.tsv --errors 1 --online-cache 4096 -o run-cache
```

哈希快速路径优先。慢路径对已见的判定窗口复用完整决策，包括样本、歧义和剪切坐标。键包含各段观测、来源长度和 indel 窗口。跨轮冲突、质量和复杂度仍逐条检查。缓存只在本次运行生效，默认关闭；达到条目上限即清空。online.tsv 记录慢路径命中与未命中次数。在原本就能直接查表或判定窗口很少重复时，这一功能可能没有速度收益。

## 跨板训练与评估

实验工具 scripts/learn_panel.py 读取无表头 TSV。panel.tsv 每行为「样本名、普通四碱基条码」，plate.tsv 每行为「独立真值样本名、实际观测条码、Phred+33 质量字符串」。字段以制表符分隔，未知对照标记为 UNKNOWN。条码须等长并预先按实际坐标提取。真值来自已知样本孔、独立索引或复核数据。

```powershell
python scripts/learn_panel.py update --panel panel.tsv --cohort protocol-A --batch plate01 --data plate01.tsv --out plate01.json
python scripts/learn_panel.py update --panel panel.tsv --cohort protocol-A --batch plate02 --data plate02.tsv --model plate01.json --out plate02.json
python scripts/learn_panel.py evaluate --panel panel.tsv --cohort protocol-A --batch holdout03 --data holdout03.tsv --model plate02.json --out evaluation.json
```

每批正对照更新“位置 × 真实碱基 × 5 分 Q 值区间”的替换计数。预测时加入相当于 32 次观测的 Phred 基线权重。模型记录面板指纹、分组、批次和文件摘要，拒绝重复批次或相同文件。应按板确保留出数据独立，软件无法识别从其他文件复制的部分记录。负对照仅用于评估。等权样本、均匀随机未知背景、20 倍分差阈值都是实验设定。未知近邻、串样和批次漂移须另外实测。

update 输出训练快照，evaluate 输出独立评估统计。开发分支新增 export，可把快照导出为 Rust 分样可显式加载的计数表，使用方法见[按建库和测序条件训练](protocol-calibration.zh.md)。当前模型仅处理普通四碱基替换。简并轮次、indel 和生物变异不在此模型中。按平台、化学版本、建库方法和轮次标识模型；换试剂后应先用新板验证旧快照。当前计数累计不自动遗忘。

## 验收

`python scripts/check_online.py target/release/segpe.exe target/online-check` 检查碰撞、逐文件缓存一致性、近邻未知码、前缀内删除、多轮载荷冲突、两板更新和独立负对照。实际验收按独立运行或板划分，另按低丰度样本及家系分层。在预先约定的未知误收率上报告已知正确回收、错分、拒收和剪切正确数。未知样本和受损已知样本产生相同观测时，需要独立条码或另一轮测序提供区分证据。
