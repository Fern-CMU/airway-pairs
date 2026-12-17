# Airway Pairs · 气道平滑肌细胞的配对 RNA 测序分析

[![复现气道细胞分析](https://github.com/Fern-CMU/airway-pairs/actions/workflows/reproduce.yml/badge.svg?branch=main)](https://github.com/Fern-CMU/airway-pairs/actions/workflows/reproduce.yml)

[English](README.md) · [数据来源](data/README.md) · [结果汇总](results/summary.json)

**平均表达量升至至少两倍或降至一半及以下，能代表每名供体的反应吗？**

在 4 名供体中，1,049 个基因的几何平均表达比达到了上述阈值。其中 **716 个（68.3%）**
同时满足两个条件。四人变化方向一致，而且每次排除任意一人后，剩余三人的几何平均表达比仍在原方向上达标。
若要求每个人的变化幅度都达标，则只有 **409 个**。

![四名供体中两种基因的表达比](results/donors.svg)

图中每行代表一名供体，最下方为几何平均值。处理组除以未处理组，大于 1 表示升高，小于 1 表示降低。

- **CRISPLD2** 在四人中均升高，几何平均为 6.18 倍。原论文已关注此基因，这里用同一批数据核对变化方向。
- **GLI1** 的几何平均为 0.33 倍，每次剔除一人后仍低于 0.5 倍，但供体 N61311 却升至 1.18 倍。筛选后选取此例来展示方向差异。共有 6 个基因出现这种情况。

## 用配对模型复查 716 个候选基因

原先筛出的 716 个基因中，**695 个（97.1%）** 同时满足调整后 P 值小于 0.05 和模型估计变化至少两倍。其余 21 个未通过调整后 P 值门槛。还有 241 个基因满足模型的两项条件，却未通过原来的供体一致性筛选。两套方法使用了同一批样本，独立验证仍需新增供体。

![配对主成分分析、火山图和基因集富集分析](results/overview.png)

| 分析 | 结果 |
|---|---|
| PCA | PC1 和 PC2 分别解释了 42.9% 和 25.4% 的变异。四名供体在 PC1 上的变化方向一致。 |
| PyDESeq2 配对分析 | 15,994 个受检基因中，3,863 个通过 BH 校正后的显著性门槛，其中 2,090 个升高、1,773 个降低。 |
| 火山图 | 彩色点为同时满足绝对 log₂ 倍数变化至少为 1 的 936 个基因，其中 485 个升高、451 个降低。 |
| 预排序 GSEA | 574 个符合条件的基因集中，43 个的 FDR q 值小于 0.05，其中 34 个偏向排名高端，9 个偏向低端。 |

**用两个基因核对结果。** 配对模型估计 CRISPLD2 升至 6.17 倍，调整后 P 值为 1.43 × 10⁻⁶⁰。GLI1 降至 0.37 倍，但调整后 P 值为 0.0510，略高于门槛。GLI1 的平均降幅较大，其中一名供体的方向却相反。

**如何解读通路。** [WP5095](https://www.wikipathways.org/instance/WP5095) 涵盖促炎和促纤维化介质。进入排名的 28 个成员整体偏向低端（NES −2.10，q = 0.00246），贡献主要富集信号的 14 个基因包括 CXCL12、TSLP 和 LIF。不同通路可以共享基因。例如，“肌细胞中的咖啡因”基因集的正向富集涉及多种肌动蛋白和原肌球蛋白基因。实验只比较地塞米松处理和未处理两种条件，不能根据通路名称推断其他暴露或作用机制。

### 一次运行四项分析

使用 Python 3.12 创建项目独立环境。完整依赖锁文件包含 Snakemake 9.27.2。首次安装需要访问软件包源，之后分析直接读取随项目保存的计数、注释和通路数据。

```sh
python3.12 -m venv .venv
.venv/bin/python -m pip install --require-hashes -r requirements-analysis-py312.lock
.venv/bin/python -m pip check
make advanced PYTHON=.venv/bin/python
```

没有 Make 时，可激活环境，依次运行 `python -m snakemake --cores 2 advanced` 和 `python scripts/validate_advanced.py`。原有 `make verify` 和 `make reproduce` 仍能独立运行。

[工作流规则](workflow/advanced.smk)和[参数配置](config/advanced.json)控制各阶段。新增输出保存在 `build/advanced/`。

| 输出文件 | 内容 |
|---|---|
| `pca_scores.tsv`、`pca_loadings.tsv`、`pca.json` | 样本坐标、基因载荷和解释方差比例 |
| `design.tsv`、`differential.tsv`、`model.json` | 设计矩阵、归一化因子、基因检验、筛选标记和交集 |
| `rank.tsv`、`gsea.tsv`、`curves.tsv`、`gsea.json` | 完整排名、全部受检基因集、核心贡献基因、富集曲线数值和汇总 |
| `overview.png`、`pca.png`、`volcano.png`、`pathways.png`、`curves.png` | 一张总览图和四张单独的分析图 |

在 `differential.tsv` 中筛选 `screen_both = 1` 且 `large_significant = 0`，可查看原筛选中未达模型双重门槛的 21 个基因。反过来筛选则能看到另外 241 个基因。各表以 Ensembl ID 关联，[HGNC](references/genes/) 为 14,867 个受检基因提供了唯一的官方符号。

### 方法和不确定性

- **PCA** 使用通过默认表达量门槛的全部基因，不按处理效应筛选。先做不使用分组信息的方差稳定化变换，再选取方差最大的 500 个基因，中心化后做奇异值分解。各基因保留自身尺度，主成分轴的正负号可整体翻转。
- **配对差异分析** 使用 [PyDESeq2](https://doi.org/10.1093/bioinformatics/btad547) 对保留基因的原始整数计数重新估计归一化因子。负二项模型 `~ donor + condition` 控制供体差异，比较处理组和未处理组。双侧 Wald 检验的原假设是处理效应为零。关闭额外独立过滤后，在所有有效检验上做 BH 校正。两倍门槛单独用于未收缩的效应估计。模型没有使用原始筛选的伪计数。
- **模型诊断**。8 个样本和 5 个系数只留下 3 个残差自由度，软件提示离散度先验估计可能不稳定。MMP2、PEA15、HEG1、GAS6 的离散度估计使用了备用网格搜索，均未进入 936 个基因的名单。所有倍数变化系数拟合均收敛。
- **GSEA** 使用 [GSEApy](https://doi.org/10.1093/bioinformatics/btac757) 将全部 15,994 个有效 Wald 统计量降序排列。重复分值共多出 6 条记录，同分按 Ensembl ID 排序。从 [991 个人类通路](references/pathways/) 中保留有 15 至 500 个成员进入排名的基因集，权重为 1，单线程，随机种子 42，进行 2,000 次基因集置换。GSEA 经验 FDR 与基因层面的 BH 校正分开计算。名义 P 值显示 0 时，表示有限次置换中没有观察到更极端的结果。置换单位是基因集，供体数量仍为 4。
- **独立校验** 由[验证脚本](scripts/validate_advanced.py)重新检查配对、PCA 几何关系、归一化均值、Wald 检验、BH 校正、排名、通路成员、加权富集分数、核心贡献基因、曲线和汇总数字。不同平台的数值库可能产生微小差异，跨平台比较应设置容差。

### 新增分析的复现记录

在 Linux x86-64 上全新克隆项目，用 Python 3.12.16 和经哈希校验的锁定依赖复跑，15 个新增文件逐字节一致。不做修改再次运行时没有任务需要重算。删除火山图后只重新绘图，全部数值结果保持不变。更改 GSEA 随机种子的预演仅调度富集分析、绘图及汇总目标。Apple Silicon 仅做了依赖解析预演。[首次 GitHub Actions 运行](https://github.com/Fern-CMU/airway-pairs/actions/runs/49982311401)在 Ubuntu 上复现了 695 个重叠候选基因和 43 个富集基因集。

## 离线复现描述性筛选

在仓库根目录使用 Python 3.9 或更高版本，无需联网或安装第三方库。安装了 Make 时运行 `make verify`，也可以直接运行以下命令。

```sh
python3 -m unittest discover -s tests -v
python3 -m airway --out build
```

## 增量工作流

在项目根目录执行 `make -j2 workflow`，用 GNU Make 和 Python 标准库完成两套分析。
[Snakefile](Snakefile) 定义了相同的文件依赖。两个调度器都使用 `build/workflow/`，请勿在同一份目录中同时运行。

```mermaid
flowchart TD
    A["校验输入并统一归一化"] --> D["默认筛选 · 门槛 10"]
    A --> S["严格筛选 · 门槛 20"]
    D --> F["默认配置图"]
    S --> G["严格配置图"]
    D --> C["按基因编号比较"]
    S --> C
```

| 阶段 | 文件位置（相对于 build/workflow/） | 触发重算的主要条件 |
|---|---|---|
| 数据准备 | `normalized.json.gz` | 原始计数、样本表、校验文件或预处理代码变化 |
| 按配置筛选 | `default/` 和 `strict/` 中的计数表、结果表、汇总、配置与绘图数据 | 归一化矩阵、对应配置或筛选代码变化 |
| 绘图 | 各目录中的 `donors.svg` | 对应绘图数据、配置或绘图代码变化 |
| 比较 | `comparison.tsv` | 任一结果表、保存的配置或比较代码变化 |

共享矩阵保留 63,677 个基因的未舍入数值。各目录中的 `plot.json` 只保存示例基因的绘图数据，缺图时无需重新读取整个矩阵。
比较两套配置时仅允许提高严格配置的 `min_count`。其他参数组合可通过下文的单次分析命令分别运行。

### 使用 Snakemake 复现

如果当前 Python 环境中已有 Snakemake 9.27.2，在仓库根目录运行 `make reproduce PYTHON=python`。
此命令会运行两套配置，并根据[参考校验值](results/workflow.sha256)逐项核对 11 个最终文件，不会安装软件包。

如需独立复现，请从全新克隆的仓库开始，在 Python 3.12 虚拟环境中安装已锁定的依赖。首次安装需要联网。

```sh
python3.12 -m venv .venv
.venv/bin/python -m pip install --require-hashes -r requirements-workflow-py312.lock
.venv/bin/python -m pip check
make reproduce PYTHON=.venv/bin/python
```

如果没有 Make，可用同一个解释器依次运行 `python -m snakemake --cores 2` 和
`python scripts/verify_outputs.py`。参考哈希只适用于原始两套配置。自行调整参数时，只需运行前一条命令。

[依赖锁文件](requirements-workflow-py312.lock)固定了运行时 Python 包的版本和哈希。
Python 解释器、操作系统及临时编译工具由运行环境提供。更新依赖时，可参照英文说明重新生成锁文件并复测。

### 验证记录

以下测试在临时副本中运行，原始配置和数据保持不变。集成测试通过 GNU Make 调用 Python 生成对照结果。

```sh
python scripts/check_workflow.py --runner make
python scripts/check_workflow.py --runner snakemake
```

| 检查 | 实测结果 |
|---|---|
| 全新 Linux x86-64 环境 | Python 3.12.16、Snakemake 9.27.2、GNU Make 4.4.1，25 项测试全部通过 |
| 完整运行 | 7 个调度任务完成，11 个最终文件与 macOS 上 Make 生成的存档逐字节一致 |
| 不改参数重复运行 | 所有输出文件的修改时间均未改变 |
| 仅将严格门槛从 20 提高到 25 | 严格筛选从 612 个变为 582 个，默认结果仍为 716 个，共享矩阵未重算 |
| 删除一张 SVG 图 | 仅重建该图 |
| 修改输入样本表 | 校验失败，工作流中止 |

校验清单覆盖每套配置的 5 个文件及一张对照表。两份全精度绘图数据和压缩矩阵属于中间文件。
macOS 与 Linux 的默认绘图输入最大差异小于 5 × 10⁻¹⁶，矩阵解压后完全一致。
Apple Silicon 进行了依赖解析预演，完整 Snakemake 运行在 Linux 上验证。[5 项云端 CI 任务](https://github.com/Fern-CMU/airway-pairs/actions/runs/49982311401)全部通过，包括 Make 和 Snakemake 的集成测试。

## 一次只改一个参数

在仓库根目录执行 `make compare`，分别运行[默认配置](config/config.json)与[严格配置](config/strict.json)。
两者只改动 `min_count`，从 10 提高到 20。默认结果在 `build/default/`，严格结果在 `build/strict/`。
查看 `build/comparison.tsv` 可以逐个核对 716 个基因，612 个保留（85.5%），104 个未通过更严格的表达量过滤。

- `min_count` 为单个样本的归一化计数门槛，`min_samples` 指达到门槛的最少样本数（1 至 8）。
- `log2fc_threshold` 为平均和逐一剔除后所用的 log2 绝对变化阈值。设为 1 对应升至两倍或降至一半。
- `pseudocount` 是归一化后加入的正数，避免除以零或对零取对数。
- `count_grid` 和 `pseudocount_grid` 分别指定敏感性分析试用的计数门槛和伪计数。每次仅改变一项，重复组合自动合并。

如需自行实验，请复制配置文件，修改副本后使用 `--config` 指定路径，保留原文件供验证。
每次运行都会在输出目录保存实际配置。例如，先运行 `make compare`，再用保存的严格配置复跑。

```sh
python3 -m airway --config build/strict/config.json --out build/replay
```

## 方法与结果

1. 从 [GSE52778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778) 选取 4 对样本，每对包含未处理和单独使用地塞米松处理的样本（1 μM，18 小时）。校验文件哈希并按供体编号配对。
2. 以全部 8 个样本计数均为正的 18,870 个基因为参照，用比值中位数法归一化。保留至少 4 个样本归一化计数达到 10 的基因，得到 15,994 个基因，原始矩阵共 63,677 个。
3. 对每名供体计算 `log2((处理组归一化计数 + 0.5) / (未处理组归一化计数 + 0.5))`。四人的平均值取绝对值，达到 1 即纳入筛选。
4. 固定归一化因子和基因集合，分别检查四人是否同向，以及逐一剔除后是否仍达标。没有变化的样本不计作同向。

| 条件 | 升高 | 降低 | 合计 |
|---|---:|---:|---:|
| 平均幅度达标 | 532 | 517 | 1,049 |
| 平均达标且四人同向 | 507 | 497 | 1,004 |
| 平均达标且每次剔除后仍达标 | 379 | 343 | 722 |
| 平均达标且两项检查均通过 | 377 | 339 | **716** |
| 四人同向且各自均达标 | 220 | 189 | 409 |

把归一化计数门槛从 10 调至 5 或 20，同时通过两项检查的基因分别为 875 和 612 个。仅将伪计数从 0.5 调至 1，结果为 708 个。筛选数量受参数影响。

## 如何看输出

- `build/effects.tsv` 列出每个基因的供体效应和逐一剔除结果。筛选 `both=1` 得到主结果，筛选 `omission_pass=1` 且 `concordant=0` 得到 6 个反例。
- `build/samples.tsv` 提供各样本的总计数和归一化因子。
- `build/summary.json` 汇总结果和敏感性分析，`build/donors.svg` 为上图。

本项目使用 [Himes 等人的研究数据](https://doi.org/10.1371/journal.pone.0099625)，由 [Bioconductor airway](https://doi.org/10.18129/B9.bioc.airway) 提供计数矩阵。
原筛选描述 4 名供体间的一致性。配对模型和通路富集结果仅作探索。细胞培养实验不能推断临床疗效，基因计数矩阵也不能用于检查原始测序读段质量。
