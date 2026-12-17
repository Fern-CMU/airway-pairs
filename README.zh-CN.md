# Airway Pairs · 气道平滑肌细胞的配对 RNA 测序分析

[English](README.md) · [数据来源](data/README.md) · [结果汇总](results/summary.json)

**平均表达量升至至少两倍或降至一半及以下，能代表每名供体的反应吗？**

在 4 名供体中，1,049 个基因的几何平均表达比达到了上述阈值。其中 **716 个（68.3%）**
同时满足两个条件。四人变化方向一致，而且每次排除任意一人后，剩余三人的几何平均表达比仍在原方向上达标。
若要求每个人的变化幅度都达标，则只有 **409 个**。

![四名供体中两种基因的表达比](results/donors.svg)

图中每行代表一名供体，最下方为几何平均值。处理组除以未处理组，大于 1 表示升高，小于 1 表示降低。

- **CRISPLD2** 在四人中均升高，几何平均为 6.18 倍。原论文已关注此基因，这里用同一批数据核对变化方向。
- **GLI1** 的几何平均为 0.33 倍，每次剔除一人后仍低于 0.5 倍，但供体 N61311 却升至 1.18 倍。筛选后选取此例来展示方向差异。共有 6 个基因出现这种情况。

## 本地复现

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
Apple Silicon 进行了依赖解析预演，完整 Snakemake 运行在 Linux 上验证。[云端 CI](.github/workflows/reproduce.yml) 尚未执行。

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
本分析仅描述 4 名供体，未检验统计显著性或控制假发现率，不能推断临床疗效。
