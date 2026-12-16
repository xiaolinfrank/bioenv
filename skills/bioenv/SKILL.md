---
name: bioenv
description: >-
  在 bioenv 生信容器体系（slim 智能体运行时 + core/full 计算层）内开展生物信息分析，
  发现预装工具、决定本地快跑还是投送计算层、选择 Pixi 环境、使用本地参考数据并排查运行故障。
  当用户提到 bioenv、bioenv-slim、BiomniBench、docker exec 分析容器、运行 R/Python 组学脚本、
  调用测序工具、RNA-seq、单细胞或离线富集时使用。Use for bioinformatics container execution,
  slim-to-compute routing, sequencing tools, R/Python omics workflows, offline references, and headless plotting in bioenv.
---

# bioenv 生信分析容器

## 何时使用与执行模式

用此 Skill 在已分配的 `bioenv` 容器中运行分析。先确认任务容器、工作目录、镜像层级和联网限制，再选工具。

### 模式 A：外部 Agent 通过 `docker exec` 执行

Agent 在宿主机或外部沙箱内，分析命令在任务容器中运行。优先使用 `$BIOENV_CONTAINER`，其次使用平台分配的容器名或 `bioenv-<任务ID>` 命名约定。只使用与当前任务匹配的容器。

任务目录必须以相同绝对路径挂载到容器内，并允许任务用户读写。已知固定路径时可用以下形式，动态路径通过位置参数传递，避免拼接到 shell 字符串中。

```bash
docker exec "$BIOENV_CONTAINER" bash -lc "cd '/work/task-123' && bioenv info"
docker exec "$BIOENV_CONTAINER" bash -lc 'cd -- "$1" && bioenv info' bioenv "$workdir"
```

无 TTY 执行。需要传递 stdin 时单独加 `-i`。容器选择、挂载核对、日志和退出码见[执行模板](references/agent-recipes.md#外部-sandbox-执行)。

### 模式 B：在 `core` / `full` 计算容器内直接执行

```bash
if [ -d /opt/bioenv ]; then
  bioenv info
else
  printf '%s\n' '定位任务分配的 bioenv 容器'
fi
```

确认 `tier` 为 `core` 或 `full` 后进入平台给出的任务目录，直接执行命令或通过 `bioenv run <env>` 切换环境。

### 模式 C：在 `bioenv-slim` 智能体运行时内执行并向 `core` / `full` 投送计算

当 `bioenv info` 显示 `tier: slim` 时，当前容器为轻量智能体运行时（含 Python 3.12、基础 R 4.5、Node.js 22 LTS、数据探查与报告工具，**不含 Bioconductor、编译器链与重型生信工具**）。遵循**控制面轻分析 + 计算层重分析**分工：

1. **本地快查与轻量分析**：在 `slim` 内直接探查 `/workspace` 与 `/refs:ro`、做基础统计与中英文出图、编写与语法检查脚本、整理交付报告；
2. **远端能力查询**：运行 `bioenv list --remote` 或 `bioenv which <tool/package>`（如 `bioenv which STAR`、`bioenv which DESeq2`、`bioenv which vina`），确定目标工具所属计算层级（`core` 或 `full`）与环境名；
3. **跨层共享目录交接**：将待执行的分析脚本与输入参数写入共享的 `/workspace`（如 `/workspace/scripts/run.R`），通过平台提供的 `core` / `full` 计算投送通道执行，结果写回 `/workspace/results/` 后在 `slim` 内回读汇总。**严禁**通过容器私有 `/tmp` 跨层传文件，也**严禁**在 `slim` 内尝试补装 `core`/`full` 已内置的 Bioconductor 或重型生信栈。

| 任务类型 | 推荐执行层级 | 典型工具与说明 |
|---|---|---|
| 数据探查、表头/结构检查、基础 Python/R 清洗与统计、静图/PDF/DOCX/PPTX 报告、Node.js 脚本 | **`slim` 本地** | `polars`、`duckdb`、`pandas`、`anndata`（`backed='r'`）、`rdata`、`tidyverse`、`data.table`、`survival`、`ggplot2`/`ragg`、`seqkit`、`csvtk`、`rg`/`fd`/`jq`/`yq`、`node`/`pnpm`/`uvx` |
| Bulk RNA-seq、常规比对、主流单细胞与细胞通讯、蛋白组差异、Bioconductor 离线富集、R 源码编译 | **投送 `core`** | `fastp`、`STAR`、`salmon`、`bwa-mem2`、`DESeq2`、`edgeR`、`limma`、`DEqMS`、`Scanpy`、`LIANA`、`Seurat 5`、`Signac`、`clusterProfiler`、`fgsea`、`org.Hs.eg.db` |
| Seurat v4 旧脚本、变异检测/注释、表观/CRISPR、进化/组装、宏基因组/原核注释、Hi-C、CADD 分子对接、调控网络、流式/质谱/追踪 | **投送 `full`** | `r-legacy`、`GATK`、`snpEff`、`VEP`、`Manta`、`PLINK2`、`MACS3`、`MAGeCK`、`BLAST`、`IQ-TREE`、`SPAdes`、`Kraken2`、`Bakta`、`CheckM2`、`chem`（Vina/Foldseek/PyMOL/GROMACS）、`sc-ext`（pySCENIC/mofapy2）、`assay` |

## 第 0 步：先发现，再编写脚本

每个任务在编写脚本或安装依赖之前，先查询目标容器。模式 A 把下列查询放进 `docker exec`，模式 B 直接执行。

```bash
bioenv info
bioenv list
# 若 tier 为 slim，额外查询远端 core/full 计算层可用工具：
bioenv list --remote
bioenv which Rscript
bioenv refs
```

- `bioenv list [关键词]` 按名称或描述检索本地工具；在 `slim` 中加 `--remote`（可配合 `--tier core|full`、`--domain <domain>`、`--env <env>`）检索远端计算层工具。
- `bioenv which <名称>` 在 `slim` 中会自动回退查询 `/opt/bioenv/remote-catalog.json`（同时覆盖 CLI 命令与核心 Python/R 包），直接返回目标所属的计算层级与环境名。
- 逐个确认方案依赖的命令名、所在环境和实际路径。大小写与版本相关的 CLI 名称以清单为准。
- 也可直接查 `/opt/bioenv/TOOLS.md`、`/opt/bioenv/tools.json`（及 `slim` 中的 `/opt/bioenv/remote-catalog.json`）。参考数据清单可读 `/refs/MANIFEST.yaml`。
- Python/R 库在拟使用的解释器里验证。`command -v` 只能检查可执行文件。

```bash
python -c 'import scanpy; from importlib.metadata import version; print(version("scanpy"))'
Rscript --vanilla -e 'print(packageVersion("Seurat"))'
bioenv run r-legacy Rscript --vanilla -e 'print(packageVersion("Seurat"))'
```

最后一条仅用于查询已提供 `r-legacy` 的镜像。确认包确实缺失前，禁止直接运行 `conda install` 或 `pip install`。工具在其他环境时，使用包装命令或切换解释器。

## 环境架构与调用规则

### 默认 `bio` 分析环境

`bio` 默认在 `PATH` 上。使用 Python 3.12、R 4.5 和 Bioconductor 3.22，Python/R 可通过 rpy2、reticulate 和 Jupyter 配合使用。

- 组学与统计包含 Seurat 5、Signac、DESeq2、DEqMS、edgeR、limma、clusterProfiler、fgsea、WGCNA、ComplexHeatmap、Scanpy、AnnData、LIANA、CellRank 和 pertpy。
- 化学信息学、病理、文档解析与检索包含 RDKit、OpenMM、OpenSlide、FAISS、pypdf/pdfplumber、tesseract 与 `rg`（ripgrep）。
- 常用命令包括 `samtools`、`bcftools`、`bedtools`、`seqkit`、`rg`。

### CLI 工具直接调用

镜像按层级提供 19 个 CLI/领域工具环境 `qc`、`align`、`rnaquant`、`variant`、`epi`、`seq`、`asm`、`longread`、`fetch`、`gatk`、`meta`、`hic`、`wf`、`chem`、`bakta`、`checkm2`、`vep`、`sv-manta`、`sc-ext`（以及纯 Python 库环境 `assay`）。已公开的 `fastqc`、`STAR`、`salmon`、`gatk`、`snpEff`、`vep`、`macs3`、`mageck`、`vina`、`foldseek`、`gmx`、`bakta`、`checkm2`、`prokka`、`configManta.py`、`pyscenic`、`airr-tools`、`kraken2`、`nextflow` 等命令通过 `/opt/bioenv/bin` 包装脚本自动激活对应环境。

同名程序按镜像的 `PATH` 与工具映射解析。`samtools` 等优先使用 `bio` 版本。需要同一工具的指定环境版本时显式调用，例如 `bioenv run align samtools --version`。保持各环境的 `PATH`、`LD_LIBRARY_PATH`、`JAVA_HOME`、`PYTHONPATH` 与 R 库路径独立。

### 明确指定解释器或依赖栈

| 任务 | 调用 |
|---|---|
| 旧版 R 脚本或 Seurat v4 API 依赖 | `bioenv run r-legacy Rscript --vanilla legacy.R`，使用 R 4.3.3、Bioconductor 3.18、Seurat 4.4.0 |
| CPU 深度学习、单细胞建模或蛋白语言模型 | `bioenv run dl python analysis.py`（`dl` 层**当前暂不发布**，待 GPU 节点阶段上线；调用前先以 `bioenv info` 确认镜像是否含 `dl`） |
| 依赖 NumPy 1.x 的 Hi-C Python 脚本 | `bioenv run hic python analysis.py` |
| 调用 CNVkit Python 3.10 依赖栈 | `bioenv run variant python analysis.py` |
| 依赖 QUAST Python 3.13 的组装脚本 | `bioenv run asm python analysis.py` |
| 调用 CADD / 分子对接 / PyMOL Python 接口 | `bioenv run chem python docking.py`（含 OpenBabel、Meeko、PLIP、PubChemPy、descriptastorus） |
| 调用群体树序列 `tskit` | `bioenv run seq python popgen.py` |
| 单细胞调控网络、多组学因子分解与免疫组库 | `bioenv run sc-ext python scenic_mofa.py`（含 pySCENIC、arboreto、mofapy2、harmony-pytorch、airr） |
| Python 流式细胞术、质谱 mzML/GC-MS 与粒子追踪 | `bioenv run assay python assay_analysis.py`（含 fcsparser、pymzML、PyMassSpec `pyms`、trackpy） |

镜像层级包含平行分支 `slim`（智能体运行时，1 环境）以及累加计算层 `core` → `full` → `dl`；当前正式发布与验收基线为 `slim`、`core` 与 `full`，`dl` 层暂不发布（待 GPU 服务器阶段统一验证）。在 `slim` 中遇重型生信需求时向 `core`/`full` 投送计算；在计算层环境缺失时请求平台分配对应层级或旁路镜像。各层环境和双架构版本见[环境与版本](references/environments.md)。

## 确认缺包后，按任务临时安装

仅在任务允许联网、确实缺包、且所需镜像层级已经核对时临时安装。`BIOENV_BENCHMARK_MODE=1`、`--network none` 或任务明确离线时，停止安装并报告缺失项。

- `/opt/bioenv` 是只读基线。禁止在此修改文件或环境，禁止使用 Anaconda `defaults` 渠道。
- **在 `slim` 运行时中，禁止补装 `core`/`full` 已预装的 Bioconductor、Seurat、Scanpy、RDKit、PyTorch 等重型库或需 C/C++/Fortran 编译的包**——此类任务必须投送至 `core`/`full` 执行。`slim` 仅允许通过 `uv run --with` / 纯 R 包 / `npx` 临时补齐轻量胶水工具。
- R 禁止 `BiocManager::install(..., update = TRUE)` 和 `install_github(..., upgrade = "always")`。
- 优先使用任务本地 Python overlay `uv run --with <pkg> python script.py`，将环境和缓存放到任务目录。也可创建 `<workdir>/.bioenv/venv`。
- R 把 `R_LIBS_USER` 放在 `<workdir>/.bioenv/R` 下。入口脚本按 `<平台>/<R主次版本>` 分隔用户库，`r-legacy` 和 `bio` 各自安装、各自加载。
- BiocManager 传 `update = FALSE, ask = FALSE`。remotes/devtools 传 `upgrade = "never"`。优先使用固定版本或提交，并用 `lib=` 明确指定安装位置。

补装后用实际执行脚本的解释器确认加载路径及版本。在输出记录包名、解析版本、来源和执行环境。完整示例见[临时安装](references/agent-recipes.md#在线临时安装)。

## `/refs` 参考数据与离线纪律

先运行 `bioenv refs` 或读取 `/refs/MANIFEST.yaml`，按物种、基因组构建、注释版本和索引类型选取已挂载资源。检查文件可读、目录可访问，核对索引前缀及配套文件。[参考数据说明](references/refs-layout.md)给出了路径映射和缺失时的报告格式。

- 参考卷以只读方式挂载。禁止在任务容器中下载多 GB 基因组、索引或数据库。缺失时由平台预置并挂载匹配版本。
- 离线 GO 用 `clusterProfiler` 加人类 `org.Hs.eg.db` 或小鼠 `org.mm.eg.db`。
- MSigDB 优先用 `msigdbr` 兼容的可信本地数据或预置缓存。只有确认当前版本能从本地载入时才调用 `msigdbr()`。否则用清单中的本地 GMT，交给 `read.gmt()` 和 `enricher()`。
- 离线任务使用本地基因集和注释，跳过在线 KEGG、Enrichr、biomaRt 等 API。确认工具调用也不会自动下载模型或数据库。

## 运行卫生与可复现性

### 无头绘图

镜像默认设 `MPLBACKEND=Agg`，必要时在任务入口显式导出。Matplotlib 使用 `savefig()` 并关闭 figure。R 使用 `pdf()`、`png()` 或 `ggsave()`，中文图优先用 `ragg` PNG 或 Cairo PDF。

```bash
export MPLBACKEND=Agg
fc-match 'Noto Sans CJK SC'
```

`fonts-noto-cjk` 提供 `Noto Sans CJK SC`。检查 `fc-match` 实际匹配到的字体。脚本禁止调用 `plt.show()` 或 `X11()`。

### CPU、内存与临时目录

```bash
threads="${OMP_NUM_THREADS:-$(nproc)}"
export OMP_NUM_THREADS="$threads"
export TMPDIR="${TMPDIR:-$PWD/.bioenv/tmp}"
mkdir -p -- "$TMPDIR"
df -h -- "$TMPDIR"
```

优先遵守任务 CPU 配额。`nproc` 仅在没有 `OMP_NUM_THREADS` 时提供估值，仍需与平台配额核对。管道两端同时运行时分配共享预算，排序工具的每线程内存也计入任务上限。大型中间文件使用 `$TMPDIR`、平台分配的 `/scratch` 或任务目录。不要把输出写到 `/`。

### 保存溯源与失败信息

- 保存 `bioenv info`、实际工具版本、Python 包版本、R `sessionInfo()`、完整命令及容器退出状态。
- 记录参考数据条目、版本与校验值，保留样本表、统计设计、随机种子及临时依赖版本。
- 每步检查产物后再进入下一步。流水线用 `pipefail`，日志保留 stderr。出现失败时以失败命令、退出码和日志定位原因。

## 快速排查与升级

| 现象 | 排查与处理 |
|---|---|
| `command not found` 或模块缺失 | 检查 `bioenv info/list/which`、包装名、镜像层级、实际解释器。已存在于其他环境的工具直接通过包装或 `bioenv run` 调用。 |
| Seurat v5 的 `GetAssayData` / `slot` / `Assay5` 报错 | 改用 `layer=` 或 `LayerData()`，先检查层名，按分析需要决定是否 `JoinLayers()`。依赖 v4 对象和 API 的旧脚本使用 `bioenv run r-legacy Rscript ...`。 |
| Java `UnsupportedClassVersionError` | GATK 使用 `gatk` 的 Java 17，snpEff 使用 `variant` 的 Java 21。用各自包装命令或 `bioenv run`，禁止跨环境混用 `JAVA_HOME`。 |
| 文件在外部可见、容器内不存在 | 确认容器、同绝对路径挂载、读写权限和软链接目标，随后重试单个读写检查。 |
| 无显示器、中文缺字 | 确认 `Agg`、R 文件设备和 `fc-match` 的结果，把图写到任务目录后检查成品。 |
| `/refs` 缺少索引、数据库或模型权重 | 记录缺失资源、版本、路径和受影响步骤，请平台挂载。可用经过验证的局部结果时标明覆盖范围。 |
| Cell Ranger、DIA-NN、GCTA、AlphaFold/Boltz、QIIME 2 | 当前基线未纳入。按工具所需的架构、授权与算力使用平台分配的旁路容器。无可用旁路时报告边界。 |

## 参考材料

- [环境与版本](references/environments.md)用于选择镜像层级、解释器和架构。
- [Agent 执行与分析模板](references/agent-recipes.md)提供非交互命令、脚本、绘图及临时安装示例。
- [参考数据目录与离线检查](references/refs-layout.md)用于定位并校验基因组、注释、数据库与 Biomni 数据湖。
