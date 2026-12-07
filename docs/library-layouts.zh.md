# 按建库结构分样与质控

`segpe layout` 从同一分子的 R1、R2、I1、I2 和多轮 FASTQ 判定样本。输入为已完成碱基识别、按模板同步、四行格式的 Phred+33 FASTQ。每个模板只计一次。普通、gzip/BGZF、bzip2 和 zstd 输入共用现有解码器。此入口使用单线程 CPU；原有面板入口继续提供固定布局优化、CPU/CUDA 等执行路径。

## CygnusBio 简并测序的单轮、多轮输入示例

在同一目录保存以下两个 UTF-8 文件。列之间使用一个制表符，无表头。相对 FASTQ 路径相对于输入清单解析。

`inputs.tsv` 单轮示例（已导出为逐碱基 M/K）：

```tsv
R1	round1.fastq.gz	M=AC,K=GT
```

`samples.tsv` 的七列依次为样本、R1 前缀、R1 后缀、R2 前缀、R2 后缀、I1、I2。点表示该列不参与判定。以下是演示码表。

```tsv
sample_A	AA	.	.	.	.	.
sample_C	CC	.	.	.	.	.
sample_G	GG	.	.	.	.	.
```

```powershell
segpe layout --inputs inputs.tsv --samples samples.tsv --outdir result
```

单轮观测 MM 同时兼容 AA 和 CC，输出到 `ambiguous_R1.fastq`。KK 在这个表中唯一支持 sample_G。已分配的前后缀从序列和质量字符串中同步剪除。

多轮时在清单中为同一来源增加行，例如第二轮为 `R1<TAB>round2.fastq.gz<TAB>R=AG,Y=CT`。实际文件要写制表符。仅在导出文件的符号确实如此定义时使用该映射。逐位取交集，例如 M∩R=A；兼容集合尚有多个碱基时保留 IUPAC 符号。空交集使整个模板进入 `conflict`，矛盾位置写 N 和 Q0。合并质量取各轮最小值，尚无厂商数据校准其统计含义。不同轮次必须是同一分子、同一碱基坐标；已完成碱基识别的单轮或多轮文件可用，原始荧光、flowgram 及跨轮移位校正需要厂商解码或坐标映射。[CygnusBio 技术说明](https://www.en.cygnusbio.com/technology/)

同步检查使用 FASTQ 标题的第一个字段，允许常见的 `/1`、`/2` 后缀。长度不同的 mates 可以配对；同来源的不同轮次必须等长。ID 错位、缺轮、截断或未声明的符号均报错。工具先写到同级 `.partial` 目录，成功后才发布目标目录；失败现场保留以便定位。

## 文库和输入选择

HyperSeq（Hyper-seq）是建库方法。在 `samples.tsv` 中按对应批次的引物设计填写样本条码及相邻固定序列。CygnusBio 的单轮和多轮简并属于测序读出方式，在 `inputs.tsv` 中按测序导出的符号声明各轮观测。建库时使用的简并引物位点和测序时观测到的简并符号有各自的含义。[SegPE 使用文档](https://zimablueai.feishu.cn/wiki/MFyEw1nmAi6W6BkHJOBcBCP3nLc?fromScene=spaceOverview)

| 文库或测序输出 | 可直接配置的结构 | 影响结果的条件 |
|---|---|---|
| 植物 Hyper-seq | 将批次样本条码、固定区、核心区和简并位点按 **FASTQ 实际可见方向与顺序** 写到前缀或后缀；不同引物可映射到同一样本 | Hyper-seq-G 原文描述 6 nt 条码、10 个固定碱基、4 个核心碱基及 NNN，其他变体和具体批次需用各自的引物表。完整模板中 `N` 表示一个任意碱基。回归使用独立构造的读段，真实试剂批次尚待验证。[原始论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC9118915/) |
| 常规 Illumina DNA/RNA、单索引、UDI、组合双索引 | 把样本表填入 I1/I2，R1/R2 可保持完整。按实际导出方向选择 `I2` 或 `I2:rc`，后者同步反转质量坐标 | 未列出的组合拒收。若串样后恰好形成表中有效组合，仅靠这两个 index 无法还原来源。已去掉 index 的 FASTQ 需要另有身份信息。[Illumina UDI 说明](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/Illumina-UDIndexes.htm) |
| MGI/DNBSEQ 等常规碱基 FASTQ | 对已导出的 R1/R2 或独立 index 应用同一清单；无样本条码时省略 `--samples`，仅运行质控 | 先核实导出方向、质量编码和 index 是否仍在文件内。尚无 DNBSEQ 实机数据对照 |
| GBS/RAD、扩增子、带固定 linker 的分段码 | 一行定义一种合法组合。相邻条码和固定 linker 写成一个模式；位于不同 mate 的码分别写入 R1/R2。固定长度的随机间隔可用 N 表示 | N 位随模式剪去。需要保留 UMI 或细胞条码作后续分子计数时，应保留原始读段；R1 固定长度 UMI 可单独提取到 umi.tsv，分子去重由下游完成 |
| ONT、PacBio HiFi 的已解码 FASTQ | 可对长读段做质控或按已知两端模式分样，按需允许插入、缺失 | 此实现没有通过真实长读段试剂盒验证。内部接头、嵌合体、原始信号解码、HiFi 共识属于其他处理阶段。Dorado 的双端匹配和次优距离阈值可作为长读段验证对照。[Dorado 文档](https://software-docs.nanoporetech.com/dorado/latest/barcoding/custom_barcodes/) · [PacBio HiFi 说明](https://www.pacb.com/technology/hifi-sequencing/how-it-works/) |

## 判定、错误与过滤

对于限制性酶切建库，可把已知条码及其邻接的可见酶切位点共同写入模式。对于单细胞转录组，若只需要按样本分流，可用 I1/I2 分样并保持 R1/R2 的细胞条码、UMI 和 cDNA 原样。细胞条码纠错、UMI 去重及表达定量仍由相应的下游工具完成。[GBS 原始论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC3087801/) · [Cell Ranger 条码与 UMI 字段](https://www.10xgenomics.com/support/software/cell-ranger/latest/analysis/cr-outputs-bam)

| 观测问题 | 分样时的处理 | 验证或解释边界 |
|---|---|---|
| 条码替换、已知样本外的条码 | 控制总错配预算；等距候选进入 ambiguous | 未知条码与已知码相差一个碱基时，放宽预算也会提高误收率 |
| 引物缺 1–2 nt、插入、均聚段长度误差 | 传统共享侧翼面板支持边界救援；layout 可显式启用编辑距离并检查实际剪切坐标 | 11 月 25 日的缺失反馈有逐 read 对照；长读段均聚误差率尚未标定 |
| 合法单码形成未使用的组合 | 同一行联合验证 I1/I2 或 R1/R2 的各段 | 只能识别码表不允许的组合，不据此诊断 index hopping 的发生机制 |
| 单轮信息不足、不同轮次给出矛盾信息 | 同分样本隔离，空交集隔离；不向单轮不可辨识位置补造 A/C/G/T | 跨轮移位、方向未知及原始信号不能靠增大匹配容差恢复 |
| 固定核心未完整读到、内部接头、嵌合体 | 完整必需段缺失时默认无法匹配；可按实验设计声明额外合法模板 | 部分读穿和插入片段内随机命中须设置专门阴性集验证 |
| 低 Q 尾部、短片段、均聚物、二核苷酸重复 | 剪去末端低 Q，再按长度、平均 Q、复杂度判定 | 真实低复杂度片段也可能被过滤；阈值由应用设定 |

- 默认要求声明的所有段满足样本表，按整个模板的最小替换数择优。`--errors 1` 允许各段合计一次错误；加 `--indels` 后允许有界插入、缺失，并据实际消耗长度剪切。独立 index 检查完整记录。不同样本同分或最优剪切坐标有歧义时单独输出。面板密集时，增加误差预算会提高未知条码误收风险。
- 对固定 8 nt 的 R1 前缀码本，可用 `--isolated-phred-rescue strict`（或 `acc`）在词级唯一归属（`deg == 1`）的单替换邻居上按 8 位连续 Phred 似然比救援低质量测序错误，同时屏蔽距离 2 样本对共享的桥接词以防跨批次方向漂移错分。若文库存在短插入接头读穿，可加 `--auto-readthrough-adapter <ADAPTER>` 从 R1 读穿区自动提取高置信样本标签自训练当批替换方向；$d_{\min}\ge 3$ 码本也可加 `--auto-satellite` 识别无标签孤立邻域的高频高 Q 变体，或通过 `--directional-controls` 提供同批独立标签对照。
- 每个样本可有多行已知布局，例如有限种固定偏移。没有样本表时，所有通过质控的读段输出到 `reads_R1.fastq` 和可选的 R2。此模式也可只做多轮解码。
- `--trim-q 15` 从两端去掉低于 Q15 的碱基；`--min-mean-q 20` 按剪切后的平均 Phred 过滤；`--min-length 30` 检查剩余长度。以上数值为示例，应按文库设置。
- `--min-complexity` 使用相邻两个观测符号的 Shannon 熵（bit），再乘以有效相邻对所占比例。N 和冲突位置不提供有效对。均聚物得分 0，长 AT 交替串约 1；普通四碱基序列理论上限 4，单轮二元序列上限 2。低复杂度过滤默认关闭，应按观测字母表与片段长度分别校准。fastp 的低复杂度指标基于相邻碱基变化比例，两者阈值不可照搬。[fastp](https://github.com/OpenGene/fastp)
- `--discard-failed` 使质控失败的整对模板不写 FASTQ；样本和各失败类别的模板数仍写入 `counts.tsv`。优先级为跨轮冲突、低质量或过短、低复杂度、分样结果。冲突保留供核查。未启用丢弃时，失败模板单独写出。

## 唯一双索引（UDI）的低质量替换

默认 `--errors 0` 要求精确匹配。以下命令显式启用替换纠错。示例中的 Q10 是允许纠正的错配碱基质量上限，采用 Phred+33 编码。

```sh
segpe layout --inputs inputs.tsv --samples samples.tsv --errors 2 --udi-max-mismatch-q 10 --outdir result
```

- 样本表只填写 I1、I2，两列各自在整张表中均须唯一。每列长度固定在 1 至 32 bp，限 A/C/G/T。按仪器导出方向选择 `I2` 或 `I2:rc`。
- 每端优先精确匹配。发生替换时，该端须有且仅有一个距离为一的候选，且错配位置的 Phred 分数小于等于上限。两端须指向同一行。总预算为 `--errors 1` 或 `--errors 2`，每端最多一次。
- 含 N、长度不符、存在歧义或两端不一致的模板进入未分类输出，原有 QC 规则仍生效。R1/R2 的内联条码布局应使用常规 `layout` 判定。
- 提高上限可找回更多高质量真错，也可能误收更多未知近邻。若未知索引的碱基和质量与某条有效索引发生测序错误后的观测相同，此模式无法区分来源。可用独立阴性对照选择上限，并在另一批样本上复验。

## 与 11 月 25 日实验方案的关系

回归覆盖同一 read 的锚定模式、跨 mate 联合分样、linker 多段码、未使用的合法单码组合、方向转换、条码插入缺失、单轮不可辨识和跨轮冲突。用 `python scripts/check_layout.py target/release/segpe.exe target/layout-check` 复现。另有 100,000 条反馈 reads 的固定 5′ 完整接头对照，安装 Cutadapt 后运行 `scripts/compare_layout_cutadapt.py`，按 ID 比较样本、保留序列和质量。[Cutadapt 用户指南](https://cutadapt.readthedocs.io/en/stable/guide.html)

正式图 2B 的 61 条件、三批独立码本、部分可读条码的预先冻结判定策略，以及图 2C 的质量相关错误梯度，仍需单独执行和评分。本轮用例不能替代这组实验或用于推断各仪器真实错误率。
