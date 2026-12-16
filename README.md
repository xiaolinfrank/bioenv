# bioenv

bioenv 是面向科研分析和 Agent 的通用生信容器。Pixi 锁定 `linux-64`（amd64）与 `linux-aarch64`（arm64）的依赖。主环境运行 Python、R 和 Jupyter，其余工具按领域隔离。命令包装器负责激活对应环境，`tools.json` 和 `TOOLS.md` 记录当前镜像可以调用的命令及锁定版本。

## 镜像层级

| 层级 | 环境数 | 包含的环境 |
| --- | ---: | --- |
| `slim` | 1 | `slim`（智能体常驻运行时：Python 3.12 + 基础 R 4.5 + Node.js 22 LTS + 轻分析/文档/探查工具 + `core`/`full` 远端能力目录） |
| `core` | 6 | `bio`, `qc`, `align`, `rnaquant`, `fetch`, `wf` |
| `full` | 22 | `core` 加 `r-legacy`, `variant`, `epi`, `seq`, `asm`, `longread`, `gatk`, `meta`, `hic`, `chem`, `bakta`, `checkm2`, `vep`, `sv-manta`, `sc-ext`, `assay` |
| `dl` | 23 | `full` 加 `dl`（CPU 版；**暂不发布**，保留定义与双平台锁文件，待后续 GPU 服务器阶段统一验证） |

| 环境 | 起始层级 | 用途与代表工具 |
| --- | --- | --- |
| `slim` | slim | 智能体运行时底座：Python 3.12（Polars/DuckDB/AnnData/rdata/scipy/sklearn/docx/pptx/pdfplumber/mcp）、基础 R 4.5（tidyverse/data.table/ggplot2/pheatmap/survival/arrow/ragg）、Node.js 22 LTS + pnpm、uv/uvx、rg/fd/jq/yq/seqkit/csvtk/tmux/ssh/rsync（不含 Bioconductor、编译链与重型生信栈） |
| `bio` | core | Python 3.12、R 4.5、Bioconductor 3.22、Jupyter、Scanpy、LIANA、CellRank、pertpy、Seurat 5、Signac、DEqMS、RDKit、OpenSlide、FAISS、ripgrep、samtools |
| `qc` | core | FastQC、MultiQC、fastp、Cutadapt、UMI-tools |
| `align` | core | BWA、Bowtie 2、HISAT2、STAR、minimap2、Picard、Qualimap |
| `rnaquant` | core | Salmon、kallisto、featureCounts、RSEM、StringTie、AGAT |
| `fetch` | core | SRA Toolkit、Entrez Direct、NCBI Datasets CLI |
| `wf` | core | Nextflow、Snakemake |
| `r-legacy` | full | R 4.3、Bioconductor 3.18、Seurat 4，用 `bioenv run r-legacy Rscript …` 调用 |
| `variant` | full | FreeBayes、VCFtools、PLINK、CNVkit、VarDictJava、snpEff（Java 21） |
| `epi` | full | MACS3、MAGeCK、HOMER、deepTools、Chromap、Bismark、UCSC 工具 |
| `seq` | full | BLAST、DIAMOND、MMseqs2、HMMER、MAFFT、IQ-TREE、MrBayes、tskit、ViennaRNA |
| `asm` | full | SPAdes、MEGAHIT、Flye、QUAST、BUSCO、AUGUSTUS |
| `longread` | full | NanoPlot、Sniffles，另含该环境自己的 minimap2 |
| `gatk` | full | GATK、Picard（Java 17，Picard 入口为 `picard-gatk`） |
| `meta` | full | Kraken 2、Bracken、MetaPhlAn、HUMAnN |
| `hic` | full | pairtools、cooler、HiCExplorer |
| `chem` | full | OpenBabel、AutoDock Vina、Meeko、PLIP、Foldseek、PyMOL、GROMACS |
| `bakta` | full | Bakta（细菌基因组与质粒高精度注释，Python 3.11） |
| `checkm2` | full | CheckM2（宏基因组 MAG 完整度与污染度评估） |
| `vep` | full | Ensembl VEP 116 与 Prokka（独立 Perl 生态） |
| `sv-manta` | full | Manta（肿瘤/生殖系结构变异检测，独立 Python 2.7） |
| `sc-ext` | full | pySCENIC、arboreto、mofapy2、harmony-pytorch、airr（调控网络、多组学因子分解与免疫组库） |
| `assay` | full | fcsparser、pymzML、PyMassSpec、trackpy（Python 流式、质谱与活细胞追踪） |
| `dl` | dl（暂不发布） | PyTorch、scvi-tools、Transformers、Cellpose、ESM（待 GPU 服务器阶段构建验证） |

## 运行容器

### 挂载路径规范

容器内置 3 个标准挂载点，按数据用途挂载：

| 数据类型 | 容器内路径 | 权限 | 说明 |
| --- | --- | :---: | --- |
| 公共参考数据库（如 NAS `生物信息参考数据库_bioenv_refs/`） | `/refs` | 只读（`:ro`） | 须将包含 `MANIFEST.yaml` 的根目录直接挂到 `/refs:ro`，供 `bioenv refs` 自动识别 |
| 项目输入、脚本与分析输出 | `/workspace` | 读写 | 容器默认工作目录；外部 Agent 沙箱也可按宿主机**同绝对路径**挂载，或将只读原始测序数据单独挂为 `:ro` 目录 |
| 大体积中间临时文件（可选） | `/scratch` | 读写 | 当排序、比对、组装等中间文件超过 `/tmp` 内存盘上限时，挂载宿主机高速本地盘并传 `-e TMPDIR=/scratch` |
| 智能体配置与状态目录（仅 `slim` 推荐） | `/home/analyst` | 读写 | 持久化智能体会话、Skills、`uv`/`npm` 缓存等；与 `core`/`full` 共享同一 `/workspace` 与 `/refs:ro` |

### 启动与调用

在项目目录执行。`refs/` 可以为空，有本地数据或共享 NAS 时直接替换为实际参考库根目录。

```bash
make build-core
mkdir -p workspace refs
docker run -d --name bioenv-task --user "$(id -u):$(id -g)" \
  --network none --cpus 4 --memory 8g --pids-limit 512 \
  --read-only --tmpfs /tmp:rw,nosuid,nodev,mode=1777 \
  -v "$PWD/workspace:/workspace" \
  -v "$PWD/refs:/refs:ro" \
  bioenv:0.5.0-core
# 需要全量工具或大临时盘时，改用 bioenv:0.5.0-full 并追加：
#   -v "/宿主机/高速临时盘:/scratch" -e TMPDIR=/scratch
# 启动智能体常驻运行时（受控联网 + 可写 $HOME）：
# docker run -d --name bioenv-agent --user "$(id -u):$(id -g)" \
#   --read-only --tmpfs /tmp:rw,nosuid,nodev,mode=1777 \
#   -v "$PWD/workspace:/workspace" -v "$PWD/refs:/refs:ro" \
#   -v "$PWD/agent-home:/home/analyst" bioenv:0.5.0-slim
```

Agent 从宿主机通过 `docker exec` 发起任务。登录 shell（`bash -lc`）会自动经 `/etc/profile.d/bioenv.sh` 初始化线程数、可写缓存目录、任务级库路径与 `bio` 激活环境；不走登录 shell 时，也可显式通过 `/opt/bioenv/scripts/entrypoint.sh` 启动。

```bash
docker exec bioenv-task bioenv info --json
docker exec bioenv-task bioenv list --domain qc
docker exec bioenv-task bioenv which STAR
docker exec bioenv-task bioenv refs --json
# 在 slim 运行时内还可查询远端 core/full 计算层目录：
# docker exec bioenv-agent bioenv list --remote --domain align
# docker exec bioenv-agent bioenv which STAR
docker exec -w /workspace bioenv-task bash -lc 'python analysis.py'
```

在容器内把 `docker exec bioenv-task` 去掉即可。`samtools` 等共有工具由 `bio` 提供默认版本。需要指定版本时，可用 `bioenv run align -- samtools --version`。`full` 中的 `iqtree2` 包装命令会优先使用锁定环境里的 `iqtree3` 可执行文件，以 `bioenv which iqtree2` 查看实际入口。

Compose 默认运行 `core` 和 `full` 两个服务中的指定服务。`BIOENV_WORKSPACE`、`BIOENV_REFS_DIR`、`BIOENV_UID`、`BIOENV_GID`、`BIOENV_CPUS`、`BIOENV_MEMORY` 和 `BIOENV_PIDS` 可以通过环境变量或 `.env` 设置。

```bash
docker compose up -d bioenv-core
docker compose exec bioenv-core bioenv doctor
docker compose down
```

Jupyter 可用 `jupyter kernelspec list` 查看 `python3` 和 `ir` 内核，`full`、`dl` 还有 `ir-legacy`。

## 构建、验证与导出

```bash
python3 -m pip install 'PyYAML>=6,<7'  # 建议在 Python 3.11+ 的虚拟环境中安装
make validate                        # 本地干跑，覆盖四层镜像 × 两套 Linux 锁定平台
shellcheck -x scripts/env.sh scripts/entrypoint.sh
make build-slim && make test-slim
make build-core && make test-core
make build-full && make test-full
# make build-dl                          # dl 层当前暂不发布，待 GPU 服务器阶段统一构建验证
make export-slim                         # dist/ 中的镜像 tar 文件名带锁文件短哈希
```

`make validate` 验证 Pixi TOML、工具清单和生成脚本，产出放在临时目录。`make test-core` 和 `make test-full` 在只读、断网容器中运行 CLI/导包冒烟测试和合成数据功能测试。发布镜像时可在各自的原生节点执行 `make build-full PLATFORM=linux/arm64` 或 `PLATFORM=linux/amd64`。在国内网络构建时，可传入 `APT_MIRROR=mirrors.tuna.tsinghua.edu.cn` 与 `BIOCONDUCTOR_MIRROR=https://mirrors.westlake.edu.cn/bioconductor` 加速系统包与 Bioconductor 注释数据包拉取。CI 或发布构建宜将 Dockerfile 的 `PIXI_IMAGE` 构建参数固定到版本或摘要。

## 扩展环境与任务库

长期依赖按领域加入 `pixi.toml`，使用 `conda-forge` 和 `bioconda`，PyPI 例外记录在相应环境的配置中。运行 `make lock` 更新双平台锁定结果。有新的命令、Python import 或 R library 时，同步更新 `tools.yaml`，再执行本地验证和对应镜像的测试。

联网任务的临时依赖可使用任务目录下的虚拟环境或入口脚本设置的 `R_LIBS_USER`，并在分析记录中保留版本。R 安装时关闭已有包的升级。离线评测设置 `BIOENV_BENCHMARK_MODE=1`，入口脚本会停用任务级 R 和 Python 用户库。

## 参考数据

把参考基因组、索引和数据库放到宿主机或共享 NAS 并只读挂载到 `/refs`。本仓库在 [`refs-catalog/`](refs-catalog/) 目录维护面向学术科研的分级参考库清单（[`refs-catalog/catalog.yaml`](refs-catalog/catalog.yaml)）与断点续传下载/校验/清单生成工具（[`scripts/manage_refs.py`](scripts/manage_refs.py)），详见 [`refs-catalog/README.md`](refs-catalog/README.md)。

```bash
python3 scripts/manage_refs.py list
python3 scripts/manage_refs.py download --root /path/to/bioenv_refs --tier tier0 --workers 4
python3 scripts/manage_refs.py gen-manifest --root /path/to/bioenv_refs
```

`manage_refs.py` 会自动按 `tier0`–`tier3` 分级建目录、写入 `SHA256SUMS`、并生成兼容 `bioenv refs --json` 的顶层 `MANIFEST.yaml` 与实时落盘表 `STATUS.md`。若手工挂载自定义目录，也可复制 `refs.example/MANIFEST.yaml` 按需填写。

## Agent Skill

仓库内置了面向 AI Agents 的完整使用技能 [`skills/bioenv/`](skills/bioenv/)（含 [`SKILL.md`](skills/bioenv/SKILL.md) 及 `references/` 下的环境清单、分析调用模板与 `/refs` 离线数据规范）。

将整个 `skills/bioenv/` 目录安装或复制到目标 Agent 客户端的技能目录即可生效：
- Claude Code：`~/.claude/skills/bioenv/`
- Codex：`~/.codex/skills/bioenv/`
- Antigravity：`~/.gemini/config/skills/bioenv/`

在任务中启用 `bioenv` 技能并提供容器名、容器内工作目录和参考卷路径后，Agent 会按规范先执行 `bioenv info`、`bioenv list` 与 `bioenv refs` 确认环境，再按需调用包装命令或 `bioenv run <env>`。
