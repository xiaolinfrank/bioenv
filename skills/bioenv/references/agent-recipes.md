# bioenv Agent 执行与分析模板

在目标容器完成 `bioenv info`、工具查询与 `bioenv refs` 后，按任务选择模板。从任务工作目录运行命令。输入文件、物种、索引版本和统计设计均须由任务提供。每个 Bash 块用 Bash 执行，`set -euo pipefail` 使失败在当前步骤返回。

- [外部 sandbox 执行](#外部-sandbox-执行)
- [`slim` 运行时快速探查与跨层交接](#slim-运行时快速探查与跨层交接)
- [Bulk RNA-seq](#bulk-rna-seq)
- [单细胞与调控网络](#单细胞与调控网络)
- [变异检测与注释](#变异检测与注释)
- [表观组](#表观组)
- [系统发育](#系统发育)
- [化学信息学与结构药研](#化学信息学与结构药研)
- [流式、质谱与粒子追踪](#流式质谱与粒子追踪)
- [原核基因组注释与 MAG 质控](#原核基因组注释与-mag-质控)
- [中文无头绘图](#中文无头绘图)
- [在线临时安装](#在线临时安装)

## 外部 sandbox 执行

在外部 shell 设置 `workdir` 和 `BIOENV_CONTAINER`。把脚本保存为任务目录下的 `analysis.R`。从平台信息确认任务与容器的对应关系，或检查 `docker inspect` 中的同路径读写挂载。一个日志文件只对应一次运行。

```bash
set -euo pipefail
: "${BIOENV_CONTAINER:?设置当前任务的容器名}"
: "${workdir:?设置同路径挂载的任务目录}"
[[ "$workdir" = /* && -r "$workdir/analysis.R" ]]
mkdir -p -- "$workdir/logs"
log_file="$(mktemp "$workdir/logs/analysis.XXXXXX")"
if docker exec "$BIOENV_CONTAINER" bash -lc '
  set -euo pipefail
  cd -- "$1"
  test -r "$2"
  test -w .
  bioenv info
  bioenv which Rscript
  Rscript --vanilla "$2"
' bioenv "$workdir" './analysis.R' >"$log_file" 2>&1; then
  printf '日志 %s\n' "$log_file"
else
  rc=$?
  printf '退出码 %s，日志 %s\n' "$rc" "$log_file" >&2
  tail -n 40 -- "$log_file" >&2 || true
  exit "$rc"
fi
```

`bash -lc` 后的 `bioenv` 占 `$0`，工作目录和脚本分别传给 `$1`、`$2`。任务脚本需接收额外参数时继续传位置参数，或让它读取工作目录内的参数文件。外部 shell 变量只有显式传入才会进入容器。Docker exec 也不会继承容器入口进程后来导出的变量。执行时核对任务配置中的线程、临时目录和基准模式，必要时通过 `docker exec -e` 传递任务已配置的值。

## `slim` 运行时快速探查与跨层交接

当智能体运行在 `bioenv-slim`（`bioenv info` 显示 `tier: slim`）时，先在本地完成数据体检、参考库核验和轻量统计/绘图；需要重型生信工具时，把脚本落盘到共享的 `/workspace/scripts/` 再通过平台计算投送通道提交到 `core` 或 `full`。

### 1. 本地低内存数据探查与远端工具路由

```bash
set -euo pipefail
# 1) 确认自身运行时、/refs 就绪库与远端计算层工具归属
bioenv info
bioenv which DESeq2          # -> Compute tier: core, Environment: bio
bioenv which vina            # -> Compute tier: full, Environment: chem
bioenv refs --json | jq -r '.data.datasets | to_entries[] | select(.value.status=="READY") | [.key, .value.path] | @tsv'

# 2) FASTA/FASTQ 与大表格快速探查（无需拉起 core/full）
seqkit stats input/reads_R1.fq.gz
csvtk headers -t input/samples.tsv
```

用 Python 低内存探查大 `.h5ad`（`backed='r'`）、Parquet/CSV 与 `.rds` 元数据（保存为 `inspect_inputs.py`，在 `slim` 本地直接 `python inspect_inputs.py`）：

```python
from pathlib import Path
import anndata as ad
import duckdb
import rdata

# 低内存读取大 h5ad 维度与 obs 列（不加载稀疏计数矩阵）
h5ad_path = Path("input/atlas.h5ad")
if h5ad_path.is_file():
    backed = ad.read_h5ad(h5ad_path, backed="r")
    print("H5AD shape:", backed.shape, "obs cols:", list(backed.obs.columns)[:12])
    backed.file.close()

# 用 DuckDB 直接统计大 TSV/Parquet
tsv_path = Path("input/counts.tsv.gz")
if tsv_path.is_file():
    print(duckdb.sql(f"SELECT count(*) AS n_rows FROM read_csv_auto('{tsv_path}')").fetchall())

# 纯 Python 预览 R .rds 顶层键名
rds_path = Path("input/meta.rds")
if rds_path.is_file():
    obj = rdata.read_rds(rds_path)
    print("RDS type:", type(obj))
```

### 2. 基础 R 4.5 本地统计与 Parquet 互通出图

`slim` 与 `core`/`full` 共用 R 4.5 与 `arrow`/`ragg`，适合在重型分析前后做快速清洗、生存分析与出版级中文图排版：

```r
library(arrow)
library(data.table)
library(ggplot2)
library(survival)
library(ragg)

# 读取 Python 在 /workspace 写出的 Parquet 表并绘制中文 PNG
df <- as.data.table(arrow::read_parquet("results/summary.parquet"))
p <- ggplot(df, aes(group, score, fill = group)) +
  geom_boxplot(alpha = 0.8) +
  labs(title = "组间评分分布", x = "分组", y = "评分") +
  theme_minimal(base_family = "Noto Sans CJK SC")
ggsave("results/figures/group_score.png", p, device = ragg::agg_png,
       width = 5, height = 3.5, dpi = 200)
```

### 3. 跨层交接清单（从 `slim` 投送到 `core` / `full`）

1. 所有脚本写到共享工作区（如 `/workspace/scripts/run_deseq2.R`），输入输出全部使用 `/workspace/...` 路径，参考库引用 `/refs/...`（先在 `slim` 内确认 `status == "READY"`）。
2. 在 `slim` 先做基础语法检查（`python -m py_compile`、`bash -n`、`Rscript --vanilla -e "parse(file='...')"`），减少无效重任务提交。
3. 按 `bioenv which <tool>` 查得的 `tier`（`core` 或 `full`）与 `env` 投送作业；作业完成后回到 `slim` 读取 `/workspace/results/`，用 `python-docx`/`python-pptx`/`weasyprint`/`pdftoppm` 组装并自检终稿报告。

## Bulk RNA-seq

示例使用人类双端 RNA-seq，假设每个生物学样本的 lane 已按任务约定整合。把前两个 Bash 步骤用于每个样本，另写 `samples.tsv`，列为 `sample`、`condition`，示例条件为 `control` / `treated`，每组至少两个独立生物学样本。先核对物种、注释版与原始 FASTQ 对应关系。

### 质控与定量

对每个样本设置 `SAMPLE`、`R1`、`R2`。从 `bioenv refs` 设置 `STAR_INDEX` 或 `SALMON_INDEX`，用 `QUANT_MODE=star` 或 `QUANT_MODE=salmon` 选择一种方案。同一比较的样本使用同一种定量方法。STAR 示例采用非链特异计数（`STAR_COUNT_COLUMN=2`），链特异数据按文库方向明确设为 3 或 4。Salmon 示例可用 `SALMON_LIBTYPE=A` 推断文库类型，随后核对日志。

```bash
set -euo pipefail
: "${SAMPLE:?设置样本名}" "${R1:?设置 R1 FASTQ}" "${R2:?设置 R2 FASTQ}"
[[ "$SAMPLE" =~ ^[A-Za-z0-9][A-Za-z0-9._-]*$ && -r "$R1" && -r "$R2" ]]
threads="${OMP_NUM_THREADS:-$(nproc)}"
mkdir -p -- qc results/bulk
fastp --thread "$((threads < 16 ? threads : 16))" \
  --in1 "$R1" --in2 "$R2" \
  --out1 "qc/${SAMPLE}_R1.fq.gz" --out2 "qc/${SAMPLE}_R2.fq.gz" \
  --html "qc/${SAMPLE}.html" --json "qc/${SAMPLE}.json"

case "${QUANT_MODE:?设置为 star 或 salmon}" in
  star)
    test -s "${STAR_INDEX:?设置 STAR 索引目录}/Genome"
    test -s "$STAR_INDEX/SA"
    test -s "$STAR_INDEX/genomeParameters.txt"
    mkdir -p -- "results/bulk/$SAMPLE"
    STAR --runThreadN "$threads" --genomeDir "$STAR_INDEX" \
      --readFilesIn "qc/${SAMPLE}_R1.fq.gz" "qc/${SAMPLE}_R2.fq.gz" \
      --readFilesCommand gzip -dc --quantMode GeneCounts --outSAMtype None \
      --outFileNamePrefix "results/bulk/$SAMPLE/"
    test -s "results/bulk/$SAMPLE/ReadsPerGene.out.tab"
    ;;
  salmon)
    test -s "${SALMON_INDEX:?设置 salmon 索引目录}/versionInfo.json"
    salmon quant -i "$SALMON_INDEX" -l "${SALMON_LIBTYPE:-A}" -p "$threads" \
      -1 "qc/${SAMPLE}_R1.fq.gz" -2 "qc/${SAMPLE}_R2.fq.gz" \
      -o "results/bulk/$SAMPLE"
    test -s "results/bulk/$SAMPLE/quant.sf"
    ;;
  *) printf '%s\n' 'QUANT_MODE 只能为 star 或 salmon' >&2; exit 2 ;;
esac
```

### DESeq2 与离线基因集富集

Salmon 分支需要 `tx2gene.tsv`，列为 `transcript`、`gene`，使用与索引一致的注释和转录本 ID。示例使用人类 Ensembl 基因 ID。若已有本地人类 MSigDB symbol GMT，设置 `MSIGDB_GMT` 为该文件绝对路径。默认运行本地 GO。有经平台确认可离线使用的 `msigdbr` 缓存时，可按脚本下方的说明替换 GMT 读入步骤。

保存为 `bulk.R`，运行 `Rscript --vanilla bulk.R "$QUANT_MODE"` 并保存 stdout/stderr。`~ condition` 适用于示例的两组设计。按实际实验调整协变量、对比和多重检验阈值。

```r
library(DESeq2)
library(clusterProfiler)
library(org.Hs.eg.db)

mode <- match.arg(commandArgs(trailingOnly = TRUE)[1], c("star", "salmon"))
samples <- read.delim("samples.tsv", colClasses = "character")
stopifnot(all(c("sample", "condition") %in% names(samples)),
          all(grepl("^[A-Za-z0-9][A-Za-z0-9._-]*$", samples$sample)),
          !anyDuplicated(samples$sample), !anyNA(samples$condition),
          all(samples$condition %in% c("control", "treated")))
rownames(samples) <- samples$sample
samples$condition <- factor(samples$condition, levels = c("control", "treated"))
stopifnot(all(table(samples$condition) >= 2L))
sample_dirs <- file.path("results/bulk", samples$sample)

if (mode == "star") {
  column <- as.integer(Sys.getenv("STAR_COUNT_COLUMN", "2"))
  stopifnot(column %in% 2:4)
  counts_by_sample <- lapply(file.path(sample_dirs, "ReadsPerGene.out.tab"), function(path) {
    tab <- read.delim(path, header = FALSE, skip = 4)
    setNames(tab[[column]], tab[[1]])
  })
  genes <- names(counts_by_sample[[1]])
  stopifnot(!anyDuplicated(genes), all(vapply(counts_by_sample, function(x) {
    !anyDuplicated(names(x)) && setequal(names(x), genes)
  }, logical(1))))
  count_matrix <- vapply(counts_by_sample, function(x) x[genes], numeric(length(genes)))
  dimnames(count_matrix) <- list(genes, samples$sample)
  dds <- DESeqDataSetFromMatrix(countData = count_matrix, colData = samples, design = ~ condition)
} else {
  files <- setNames(file.path(sample_dirs, "quant.sf"), samples$sample)
  tx2gene <- read.delim("tx2gene.tsv", colClasses = "character")[c("transcript", "gene")]
  txi <- tximport::tximport(files, type = "salmon", tx2gene = tx2gene)
  dds <- DESeqDataSetFromTximport(txi, colData = samples, design = ~ condition)
}

dds <- dds[rowSums(counts(dds)) >= 10, ]
dds <- DESeq(dds)
result <- as.data.frame(results(dds, contrast = c("condition", "treated", "control"), alpha = 0.05))
write.csv(result, "results/bulk/deseq2.csv")

ensembl <- sub("\\.[0-9]+$", "", rownames(result))
tested <- !is.na(result$padj)
stopifnot(any(tested), all(grepl("^ENSG[0-9]+$", ensembl[tested])))
background <- unique(ensembl[tested])
hits <- unique(ensembl[tested & result$padj < 0.05 & abs(result$log2FoldChange) >= 1])

if (!length(hits)) {
  message("没有达到示例阈值的基因，跳过富集。")
} else {
  go <- enrichGO(gene = hits, universe = background, OrgDb = org.Hs.eg.db,
                 keyType = "ENSEMBL", ont = "BP", pAdjustMethod = "BH")
  if (!is.null(go)) write.csv(as.data.frame(go), "results/bulk/go.csv", row.names = FALSE)

  gmt <- Sys.getenv("MSIGDB_GMT")
  if (nzchar(gmt)) {
    stopifnot(file.access(gmt, 4L) == 0L)
    term2gene <- read.gmt(gmt)
    symbols <- bitr(background, fromType = "ENSEMBL", toType = "SYMBOL", OrgDb = org.Hs.eg.db)
    hit_symbols <- unique(symbols$SYMBOL[symbols$ENSEMBL %in% hits])
    message("实验背景 Ensembl 基因数 ", length(background), "; 映射后 symbol 数 ",
            length(unique(symbols$SYMBOL)))
    msig <- enricher(hit_symbols, universe = unique(symbols$SYMBOL), TERM2GENE = term2gene)
    if (!is.null(msig)) write.csv(as.data.frame(msig), "results/bulk/msigdb.csv", row.names = FALSE)
  } else {
    message("未给出本地 MSigDB GMT，当前仅运行 GO。")
  }
}
writeLines(capture.output(sessionInfo()), "results/bulk/sessionInfo.txt")
```

使用已验证的 `msigdbr` 离线缓存时，可用 `msigdbr::msigdbr(db_species = "HS", species = "Homo sapiens", collection = "H")`，通过 `unique(sets[c("gs_name", "gene_symbol")])` 构造 `TERM2GENE`，并记录返回的 `db_version`。包预装后仍需确认缓存与包版本兼容。GO 与 MSigDB 的输入基因数和注释覆盖率均随结果保存。

## 单细胞与调控网络

输入为经过质控且含原始整数计数的 10x feature-barcode 矩阵，或含同类计数的 H5AD。QC 阈值根据数据定，脚本之间用文件交换。保留原始计数层供计数模型读取。

### Scanpy（`bio`）

保存为 `scanpy_workflow.py`，运行 `python scanpy_workflow.py input/filtered_feature_bc_matrix`。

```python
from pathlib import Path
import sys

import scanpy as sc

out = Path("results/sc")
out.mkdir(parents=True, exist_ok=True)
adata = sc.read_10x_mtx(sys.argv[1], var_names="gene_symbols", make_unique=True)
sc.pp.filter_cells(adata, min_genes=200)
sc.pp.filter_genes(adata, min_cells=3)
if min(adata.shape) < 3:
    raise ValueError("过滤后至少需要 3 个细胞和 3 个基因")
adata.layers["counts"] = adata.X.copy()
sc.pp.normalize_total(adata, target_sum=10_000)
sc.pp.log1p(adata)
n_pcs = min(30, min(adata.shape) - 1)
sc.pp.pca(adata, n_comps=n_pcs, random_state=0)
sc.pp.neighbors(adata, n_neighbors=min(15, adata.n_obs - 1), n_pcs=n_pcs, random_state=0)
sc.tl.umap(adata, init_pos="random", random_state=0)
sc.tl.leiden(adata, key_added="leiden", flavor="igraph", n_iterations=2, directed=False, random_state=0)
adata.write_h5ad(out / "scanpy.h5ad")
```

### 离线细胞通讯推断：LIANA+ 与配体-受体表（`bio`）

`bio` 内置 `liana`（2.0.0）并随包打包 17 套配体-受体资源（`consensus` 人 4,620 对、`mouseconsensus` 鼠 3,989 对、`cellphonedb`、`cellchatdb`、`celltalkdb` 等），**无需联网即可直接运行**。若需更完整的信号通路分类、多亚基复合物定义或 R 侧 `CellChatDB` 表，可从 `/refs/tier0_基础高频库/singlecell/ligand_receptor/`（清单键 `SingleCell_LigandReceptor`）读取 `cellphonedb_v5/*.csv`、`cellchat_v2/CellChatDB.{human,mouse}.rda` 或 `omnipath/*.tsv`，并通过 `resource=` 传入 `liana`。

保存为 `liana_ccc.py`，运行 `python liana_ccc.py results/sc/scanpy.h5ad cell_type`：

```python
from pathlib import Path
import sys

import liana as li
import pandas as pd
import scanpy as sc

adata = sc.read_h5ad(sys.argv[1])
groupby = sys.argv[2]

# 1) 完全离线加载 LIANA 内置共识配体-受体库（小鼠改用 "mouseconsensus"）
li.mt.rank_aggregate(
    adata,
    groupby=groupby,
    resource_name="consensus",
    expr_prop=0.1,
    n_perms=1000,
    use_raw=False,
    verbose=False,
)
out = Path("results/sc")
out.mkdir(parents=True, exist_ok=True)
res = adata.uns["liana_res"].sort_values("magnitude_rank")
res.to_csv(out / "liana_ccc.csv", index=False)

# 2) 可选：挂载 /refs 后结合 CellPhoneDB v5 补充信号通路与分泌/膜结合注释
cpdb_path = Path("/refs/tier0_基础高频库/singlecell/ligand_receptor/cellphonedb_v5/interaction_input.csv")
if cpdb_path.is_file():
    cpdb = pd.read_csv(cpdb_path)
    print("Loaded offline CellPhoneDB v5 interactions:", len(cpdb))
```

### Seurat 5 与 Seurat 4（`r-legacy`）

用同一份原始矩阵分别创建对象。依赖 `slot=` 的旧脚本直接在 `r-legacy` 运行。示例选择单一 `Gene Expression` 矩阵，多样本合并对象先用 `Layers()` 检查拆分的层。

```bash
set -euo pipefail
mkdir -p results/sc
Rscript --vanilla seurat_counts.R input/filtered_feature_bc_matrix results/sc/seurat5.rds
bioenv run r-legacy Rscript --vanilla seurat_counts.R input/filtered_feature_bc_matrix results/sc/seurat4.rds
```

保存为 `seurat_counts.R`。

```r
library(Seurat)
args <- commandArgs(trailingOnly = TRUE)
counts <- Read10X(args[1])
if (is.list(counts)) counts <- counts[["Gene Expression"]]
stopifnot(!is.null(counts))
obj <- CreateSeuratObject(counts = counts, min.cells = 3, min.features = 200)
obj <- NormalizeData(obj, verbose = FALSE)
if (packageVersion("Seurat") >= "5.0.0") {
  print(dim(GetAssayData(obj, assay = "RNA", layer = "counts")))
} else {
  print(dim(GetAssayData(obj, assay = "RNA", slot = "counts")))
}
saveRDS(obj, args[2])
sessionInfo()
```

### scvi-tools（`dl`，暂不发布）

*(注：`dl` 镜像层当前暂不发布，待 GPU 服务器阶段统一验证；运行前先用 `bioenv info` 确认目标容器是否包含 `dl` 环境。)* 保存为 `scvi_workflow.py`，运行 `bioenv run dl python scvi_workflow.py results/sc/scanpy.h5ad`。批次校正时仅向 `setup_anndata()` 传已核对且存在于 `adata.obs` 的 `batch_key`，先检查批次和实验条件是否混淆。

```python
from pathlib import Path
import sys

import scanpy as sc
import scvi

scvi.settings.seed = 0
adata = sc.read_h5ad(sys.argv[1])
if "counts" not in adata.layers:
    raise ValueError("scVI 需要原始计数层 counts")
scvi.model.SCVI.setup_anndata(adata, layer="counts")
model = scvi.model.SCVI(adata)
model.train(max_epochs=50, accelerator="cpu", devices=1, enable_progress_bar=False)
adata.obsm["X_scVI"] = model.get_latent_representation()
out = Path("results/sc")
out.mkdir(parents=True, exist_ok=True)
adata.write_h5ad(out / "scvi.h5ad")
```

### pySCENIC、mofapy2 与 AIRR 免疫组库（`sc-ext`）

`sc-ext` 隔离了 Python 3.10 与 NumPy 1.23，避免 `pyscenic` / `arboreto` 的旧版 `dask` 依赖影响 `bio`。`pyscenic grn` 仅需表达矩阵与转录因子清单，后续 `ctx` 步骤需从 `/refs` 提供本地 cisTarget `.feather` 排序库与 motif 注释表，禁止离线联网下载。

```bash
set -euo pipefail
threads="${OMP_NUM_THREADS:-$(nproc)}"
mkdir -p results/sc_ext
# 1) 确认 CLI 与版本（pyscenic 使用 --help 查看版本）
pyscenic --help | head -n 4
airr-tools --version

# 2) GRNBoost2 共表达网络推断（expr.tsv 为 细胞×基因 矩阵，tfs.txt 每行一个 TF）
test -r "${EXPR_TSV:?设置表达矩阵}" && test -r "${TF_LIST:?设置转录因子列表}"
pyscenic grn --num_workers "$threads" --seed 42 \
  -o results/sc_ext/adj.tsv "$EXPR_TSV" "$TF_LIST"

# 3) 可选：AIRR 免疫组库重排表规范性校验
if [[ -n "${AIRR_TSV:-}" ]]; then
  airr-tools validate rearrangement -a "$AIRR_TSV"
fi
```

多组学因子分解（`mofapy2`，双架构覆盖 R 版 MOFA2）与 `harmony-pytorch` 通过 `bioenv run sc-ext python` 调用。保存为 `mofa_run.py`，运行 `bioenv run sc-ext python mofa_run.py`：

```python
from pathlib import Path
import numpy as np
from mofapy2.run.entry_point import entry_point

rng = np.random.default_rng(7)
views = [[rng.normal(size=(60, 40))], [rng.normal(size=(60, 30))]]

ent = entry_point()
ent.set_data_options(scale_groups=False, scale_views=True)
ent.set_data_matrix(views, views_names=["RNA", "Protein"], groups_names=["group1"])
ent.set_model_options(factors=5, spikeslab_weights=True, ard_weights=True)
ent.set_train_options(iter=100, convergence_mode="fast", seed=7, verbose=False)
ent.build()
ent.run()

out = Path("results/sc_ext")
out.mkdir(parents=True, exist_ok=True)
ent.save(str(out / "mofa_model.hdf5"))
```

## 变异检测与注释

示例使用单一样本人类双端 DNA 进行生殖系检测。先按 [参考数据](refs-layout.md#查询与绑定路径) 配置 `BWA_PREFIX`、`REF_FASTA`、`SNPEFF_CONF`、`SNPEFF_DATA`、`SNPEFF_DB`，再设置 `SAMPLE`、`R1`、`R2`。GATK 参考 `.dict` 文件应为 FASTA 基名对应的字典，例如 `reference.fa` 对应 `reference.dict`。拆分多个 lane 时给每个 lane 独立读组，再按样本合并。

```bash
set -euo pipefail
: "${SAMPLE:?样本名}" "${R1:?R1 FASTQ}" "${R2:?R2 FASTQ}" "${BWA_PREFIX:?索引前缀}"
[[ "$SAMPLE" =~ ^[A-Za-z0-9][A-Za-z0-9._-]*$ && -r "$R1" && -r "$R2" ]]
test -s "${REF_FASTA:?FASTA 路径}"
test -s "$REF_FASTA.fai"
test -s "${REF_FASTA%.*}.dict"
test -r "${SNPEFF_CONF:?snpEff 配置路径}"
test -s "${SNPEFF_DATA:?snpEff dataDir}/${SNPEFF_DB:?基因组 key}/snpEffectPredictor.bin"
threads="${OMP_NUM_THREADS:-$(nproc)}"
out="results/variant/$SAMPLE"
mkdir -p -- "$out"
read_group="@RG\tID:${SAMPLE}.lane1\tSM:${SAMPLE}\tPL:ILLUMINA\tLB:${SAMPLE}\tPU:${SAMPLE}.lane1"
if (( threads > 1 )); then
  bwa-mem2 mem -t "$((threads - 1))" -R "$read_group" "$BWA_PREFIX" "$R1" "$R2" |
    samtools sort -T "$out/sort" -o "$out/sorted.bam" -
else
  bwa-mem2 mem -t 1 -R "$read_group" "$BWA_PREFIX" "$R1" "$R2" > "$out/aligned.sam"
  samtools sort -T "$out/sort" -o "$out/sorted.bam" "$out/aligned.sam"
  rm -- "$out/aligned.sam"
fi
samtools quickcheck "$out/sorted.bam"
gatk MarkDuplicates -I "$out/sorted.bam" -O "$out/dedup.bam" -M "$out/duplicates.txt"
samtools index "$out/dedup.bam"
gatk HaplotypeCaller -R "$REF_FASTA" -I "$out/dedup.bam" -O "$out/raw.vcf.gz"
snpEff ann -c "$SNPEFF_CONF" -dataDir "$SNPEFF_DATA" -nodownload -noStats \
  "$SNPEFF_DB" "$out/raw.vcf.gz" > "$out/annotated.vcf"
test -s "$out/annotated.vcf"
```

包装命令分别使用 GATK Java 17 和 snpEff Java 21。需要排查时用 `bioenv run gatk java -version` 和 `bioenv run variant java -version`。该示例输出原始调用及其注释。按项目方案补齐碱基质量校正、变异过滤与质控，再解释结果。

对肿瘤体细胞任务，另用经过验证的体细胞调用、过滤和 VCF→MAF 流程提供 `somatic.maf`。`maftools` 读取 MAF，snpEff 的注释 VCF 需要另行转换，生殖系结果与体细胞结果按各自任务交付。以下是已获得体细胞 MAF 后的汇总步骤。

```bash
Rscript --vanilla -e '
  stopifnot(file.exists("somatic.maf"))
  maf <- maftools::read.maf(maf = "somatic.maf", verbose = FALSE)
  write.csv(maftools::getSampleSummary(maf), "somatic_sample_summary.csv", row.names = FALSE)
  write.csv(maftools::getGeneSummary(maf), "somatic_gene_summary.csv", row.names = FALSE)
  sessionInfo()
'
```

### Ensembl VEP、VarDictJava 与 Manta 结构变异（`vep` / `variant` / `sv-manta`）

在 `full` 镜像中可按需配合本地缓存运行 Ensembl VEP 116（独立 Perl 环境）、VarDictJava（低频体细胞突变）与 Manta 1.6（独立 Python 2.7 环境）：

```bash
set -euo pipefail
threads="${OMP_NUM_THREADS:-$(nproc)}"
mkdir -p results/variant_ext

# 1) Ensembl VEP 离线注释（需 /refs 中挂载对应版本的 VEP cache 与 FASTA）
test -d "${VEP_CACHE:?设置本地 VEP cache 目录}" && test -s "${REF_FASTA:?设置参考 FASTA}"
vep --offline --cache --dir_cache "$VEP_CACHE" --fasta "$REF_FASTA" \
  --fork "$threads" --vcf --everything --force_overwrite \
  -i "${INPUT_VCF:?设置输入 VCF}" -o results/variant_ext/vep.vcf
filter_vep -i results/variant_ext/vep.vcf -o results/variant_ext/vep_high.vcf \
  --filter "IMPACT is HIGH or IMPACT is MODERATE" --force_overwrite

# 2) Manta 结构变异配置与本地多核执行（通过包装命令自动激活 sv-manta Python 2.7）
configManta.py --bam "${INPUT_BAM:?设置排序索引后的 BAM}" \
  --referenceFasta "$REF_FASTA" --runDir results/variant_ext/manta_run
bioenv run sv-manta python results/variant_ext/manta_run/runWorkflow.py -j "$threads"
```

## 表观组

示例处理人类双端 ChIP-seq 的单组 IP 和 input 对照。设置 `CHIP_BAM`、`INPUT_BAM`、`EFFECTIVE_GENOME_SIZE`，根据同一参考构建与过滤策略获得有效基因组大小。两份 BAM 应已按项目要求过滤并按坐标排序，且具有索引。

```bash
set -euo pipefail
: "${CHIP_BAM:?IP BAM}" "${INPUT_BAM:?input BAM}" "${EFFECTIVE_GENOME_SIZE:?有效基因组大小}"
threads="${OMP_NUM_THREADS:-$(nproc)}"
mkdir -p results/chip
samtools quickcheck "$CHIP_BAM" "$INPUT_BAM"
macs3 callpeak -t "$CHIP_BAM" -c "$INPUT_BAM" -f BAMPE \
  -g "$EFFECTIVE_GENOME_SIZE" -n chip --outdir results/chip -q 0.05
bamCoverage -b "$CHIP_BAM" -o results/chip/chip.cpm.bw \
  --normalizeUsing CPM --binSize 25 --numberOfProcessors "$threads"
```

该模板用于窄峰。组蛋白宽峰、ATAC 或跨样本定量按实验设计调整峰型、过滤、归一化及对照。记录 BAM 处理参数和 peak caller 版本。

## 系统发育

`orthologs.faa` 含已确认同源的哺乳动物蛋白序列，标题使用唯一标识符。用 `bioenv which iqtree2` 确认包装命令，它优先运行 IQ-TREE 3。

```bash
set -euo pipefail
threads="${OMP_NUM_THREADS:-$(nproc)}"
mkdir -p results/tree
mafft --auto --thread "$threads" orthologs.faa > results/tree/aligned.faa
test -s results/tree/aligned.faa
iqtree2 -s results/tree/aligned.faa -st AA -m MFP -T "$threads" \
  -seed 2026 --prefix results/tree/mammals
```

检查比对覆盖与序列标签，保留对齐文件、`.iqtree` 报告和 `.treefile`，并记录模型和随机种子。

## 化学信息学与结构药研

### 基础分子计算与 OpenMM（`bio`）

在 `bio` 中用 RDKit 对小分子 SMILES 计算基础描述符，用 OpenMM 的 `Reference` 平台验证本地能量计算。示例使用乙醇和独立的双粒子玩具系统。保存为 `chem_smoke.py`，运行 `python chem_smoke.py`。

```python
from rdkit import Chem
from rdkit.Chem import Descriptors
import openmm as mm
from openmm import unit

mol = Chem.MolFromSmiles("CCO")
if mol is None:
    raise ValueError("无效 SMILES")
print(Chem.MolToSmiles(mol), Descriptors.MolWt(mol), Descriptors.MolLogP(mol))

system = mm.System()
for _ in range(2):
    system.addParticle(12.0 * unit.dalton)
bond = mm.HarmonicBondForce()
bond.addBond(0, 1, 0.15 * unit.nanometer,
             300 * unit.kilojoule_per_mole / unit.nanometer**2)
system.addForce(bond)
integrator = mm.VerletIntegrator(0.001 * unit.picoseconds)
context = mm.Context(system, integrator, mm.Platform.getPlatformByName("Reference"))
context.setPositions([mm.Vec3(0, 0, 0), mm.Vec3(0.17, 0, 0)] * unit.nanometer)
print(context.getState(getEnergy=True).getPotentialEnergy())
```

真实模拟由任务提供拓扑、坐标及匹配的力场参数，并记录输入、平台和单位。

### 分子对接、相互作用解析、结构检索与描述符（`chem`）

`full` 镜像的 `chem` 环境提供 `obabel`、`mk_prepare_ligand.py`（Meeko 0.8）、`vina`（AutoDock Vina 1.2.7）、`plip`、`foldseek`、`pymol`、`gmx`（GROMACS）以及 Python 库 `rdkit`、`openbabel`、`meeko`、`plip`、`pubchempy`、`descriptastorus`。

```bash
set -euo pipefail
threads="${OMP_NUM_THREADS:-$(nproc)}"
mkdir -p results/cadd

# 1) 配体 3D 构象生成（OpenBabel）与 Meeko PDBQT 准备
printf 'CC(=O)Oc1ccccc1C(=O)O aspirin\n' > results/cadd/ligand.smi
obabel results/cadd/ligand.smi -O results/cadd/ligand.sdf --gen3d
mk_prepare_ligand.py -i results/cadd/ligand.sdf -o results/cadd/ligand.pdbqt
test -s results/cadd/ligand.pdbqt

# 2) AutoDock Vina 分子对接（需任务提供已准备好的受体 RECEPTOR_PDBQT 及盒子中心/尺寸）
vina --receptor "${RECEPTOR_PDBQT:?设置受体 PDBQT}" \
  --ligand results/cadd/ligand.pdbqt \
  --center_x "${CENTER_X:?}" --center_y "${CENTER_Y:?}" --center_z "${CENTER_Z:?}" \
  --size_x "${SIZE_X:-20}" --size_y "${SIZE_Y:-20}" --size_z "${SIZE_Z:-20}" \
  --cpu "$threads" --seed 42 \
  --out results/cadd/docked.pdbqt

# 3) PLIP 蛋白-配体非共价作用力解析（输入合并后的复合物 PDB）
plip -f "${COMPLEX_PDB:?设置复合物 PDB}" -o results/cadd/plip -x -t

# 4) Foldseek 3D 结构同源检索（需提供本地数据库 FOLDSEEK_DB，临时目录放 $TMPDIR）
foldseek easy-search "${QUERY_PDB:?设置查询结构 PDB}" "${FOLDSEEK_DB:?设置本地 Foldseek DB}" \
  results/cadd/foldseek_hits.tsv "${TMPDIR:-/tmp}/foldseek_tmp" --threads "$threads"

# 5) PyMOL 无头渲染复合物图像
pymol -cq -d "load ${COMPLEX_PDB}; show cartoon; show sticks, organic; png results/cadd/complex.png, width=1600, height=1200, dpi=300, ray=1; quit"
```

在 `chem` 中使用 `descriptastorus` 计算标准化 RDKit 2D 分子描述符（保存为 `calc_desc.py`，运行 `bioenv run chem python calc_desc.py`）：

```python
import pandas as pd
from descriptastorus.descriptors import rdDescriptors

gen = rdDescriptors.RDKit2D()
smiles_list = ["CC(=O)Oc1ccccc1C(=O)O", "CC(=O)Nc1ccc(O)cc1"]
rows = []
for smi in smiles_list:
    ok, *vals = gen.process(smi)
    if not ok:
        raise ValueError(f"描述符计算失败: {smi}")
    rows.append(vals)

cols = [name for name, _ in gen.columns]
df = pd.DataFrame(rows, columns=cols)
df.insert(0, "smiles", smiles_list)
df.to_csv("results/cadd/rdkit2d_descriptors.csv", index=False)
```

## 流式、质谱与粒子追踪

`bio` 环境已内置 R 侧 `flowCore`（流式）与 `xcms`（质谱）；需要 Python 侧流式、质谱或活细胞粒子追踪时，在 `full` 镜像中使用 `bioenv run assay python` 调用 `fcsparser`、`pymzml`、`pyms`（PyMassSpec）与 `trackpy`。

保存为 `assay_demo.py`，运行 `bioenv run assay python assay_demo.py`：

```python
from pathlib import Path
import fcsparser
import pandas as pd
import pymzml
import pyms.GCMS.IO.ANDI as andi_io
import trackpy as tp

# 1) 读取流式 FCS 文件（需任务提供 FCS 路径）
def load_fcs(fcs_path: str):
    meta, data = fcsparser.parse(fcs_path, reformat_meta=True)
    return meta, data

# 2) 读取 LC-MS mzML 谱图
def summarize_mzml(mzml_path: str, limit: int = 5):
    run = pymzml.run.Reader(mzml_path)
    return [(spec.ID, spec.ms_level, len(spec.peaks("raw"))) for _, spec in zip(range(limit), run)]

# 3) 读取 GC-MS ANDI-MS (netCDF) 数据
def load_gcms_andi(cdf_path: str):
    return andi_io.ANDI_reader(cdf_path)

# 4) 显微粒子跨帧轨迹关联（离线合成坐标示例）
coords = pd.DataFrame({
    "x": [10.0, 25.0, 10.4, 24.8, 10.7, 25.1],
    "y": [12.0, 30.0, 12.2, 30.3, 12.5, 30.1],
    "frame": [0, 0, 1, 1, 2, 2],
})
linked = tp.link(coords, search_range=2.0)
Path("results/assay").mkdir(parents=True, exist_ok=True)
linked.to_csv("results/assay/tracks.csv", index=False)
```

## 原核基因组注释与 MAG 质控

`full` 镜像将细菌注释工具按底层库隔离：`bakta`（Python 3.11 + `libzlib 1.3`）、`prokka`（位于 `vep` Perl 环境）与 `checkm2`（MAG 完整度/污染度评估），三者均已暴露为顶层包装命令。所有离线运行必须显式指定本地数据库目录。

```bash
set -euo pipefail
threads="${OMP_NUM_THREADS:-$(nproc)}"
mkdir -p results/microbe

# 1) Bakta 高精度细菌基因组/质粒注释（需挂载本地 Bakta 数据库）
test -d "${BAKTA_DB:?设置本地 Bakta 数据库目录}"
bakta --db "$BAKTA_DB" --threads "$threads" --prefix isolate \
  --output results/microbe/bakta --force "${ASSEMBLY_FA:?设置组装 FASTA}"

# 2) Prokka 快速注释（适合已有标准内置数据库的快速原核注释）
prokka --cpus "$threads" --outdir results/microbe/prokka --prefix isolate \
  --force "$ASSEMBLY_FA"

# 3) CheckM2 评估宏基因组 MAG 质量（需指定本地 uniref100.KO.1.dmnd 数据库）
test -r "${CHECKM2_DB:?设置 CheckM2 DIAMOND 数据库文件}"
checkm2 predict --threads "$threads" --database_path "$CHECKM2_DB" \
  --input "${MAG_BINS_DIR:?设置 MAG bins 目录}" -x fa \
  --output-directory results/microbe/checkm2 --force
```

## 中文无头绘图

先运行 `fc-match 'Noto Sans CJK SC'`。输出的字体族应含 `Noto Sans CJK SC`。如果中文缺字，检查字体文件和 R/Python 中选用的字体族。

Matplotlib 示例保存为 `plot_zh.py`，运行 `MPLBACKEND=Agg python plot_zh.py`。

```python
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt

out = Path("results/figures")
out.mkdir(parents=True, exist_ok=True)
family = "Noto Sans CJK SC"
font_manager.findfont(font_manager.FontProperties(family=family), fallback_to_default=False)
with plt.rc_context({"font.family": family}):
    fig, ax = plt.subplots(figsize=(5, 3), layout="constrained")
    ax.plot([1, 2, 3], [20, 23, 27], marker="o")
    ax.set(xlabel="样本", ylabel="计数", title="样本计数")
    fig.savefig(out / "counts_python.png", dpi=200)
    plt.close(fig)
```

R 示例保存为 `plot_zh.R`，运行 `Rscript --vanilla plot_zh.R`。`ggplot2` 和 `ragg` 由当前 `bio` 锁文件解析进入，运行前检查实际版本与 Cairo 支持。

```r
library(ggplot2)
family <- "Noto Sans CJK SC"
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)
values <- data.frame(sample = c("对照", "处理"), count = c(20, 27))
p <- ggplot(values, aes(sample, count)) + geom_col() +
  labs(title = "样本计数", x = "组别", y = "计数") + theme_minimal(base_family = family)
if (requireNamespace("ragg", quietly = TRUE)) {
  ggsave("results/figures/counts_r.png", p, device = ragg::agg_png,
         width = 5, height = 3, dpi = 200)
}
if (capabilities("cairo")) {
  ggsave("results/figures/counts_r.pdf", p, device = grDevices::cairo_pdf,
         family = family, width = 5, height = 3)
} else if (!requireNamespace("ragg", quietly = TRUE)) {
  stop("当前环境缺少可用的 ragg 与 Cairo 设备")
}
```

## 在线临时安装

仅在确认目标镜像缺少该包且允许联网后运行。若 `--network none` 或平台规定离线，跳过整节。基准测试禁止安装。以下命令从任务工作目录执行。

### Python

将 `PY_DEP` 设为解析好的 `包名==版本`，`PY_DIST` 设为对应分发名称。任选一种方式。

```bash
set -euo pipefail
[[ "${BIOENV_BENCHMARK_MODE:-0}" != 1 ]]
: "${PY_DEP:?设置包名与版本}" "${PY_DIST:?设置分发名称}"
export UV_CACHE_DIR="$PWD/.bioenv/uv-cache"
export UV_PYTHON_DOWNLOADS=never
base_python="$(command -v python)"
uv run --no-project --python "$base_python" --with "$PY_DEP" python -c \
  'from importlib.metadata import version; import sys; print(sys.executable, sys.argv[1], version(sys.argv[1]))' "$PY_DIST"
uv run --no-project --python "$base_python" --with "$PY_DEP" python script.py
```

`uv run --with` 创建隔离环境。依赖预装 NumPy、Scanpy 等库的脚本可用任务级 venv 暴露基线包。若补装引入冲突版本，使用对应镜像的已锁依赖或交由平台重新锁定。

```bash
set -euo pipefail
[[ "${BIOENV_BENCHMARK_MODE:-0}" != 1 ]]
: "${PY_DEP:?设置包名与版本}" "${PY_DIST:?设置分发名称}"
python -m venv --system-site-packages "$PWD/.bioenv/venv"
venv_python="$PWD/.bioenv/venv/bin/python"
export PIP_CACHE_DIR="$PWD/.bioenv/pip-cache"
"$venv_python" -m pip install --disable-pip-version-check --no-input "$PY_DEP"
"$venv_python" -m pip check
"$venv_python" -m pip show "$PY_DIST"
"$venv_python" script.py
```

### R

设置 `R_PACKAGE` 和 `R_INSTALL_SOURCE`（`bioc` 或 `github`）。GitHub 来源的 `R_GITHUB_REF` 使用已批准的 `owner/repo@提交SHA`。下例使用默认 `bio`。旧版分析把 `r_cmd` 数组改为 `(bioenv run r-legacy Rscript)`，安装与执行会使用同一 R 版本及其用户库。

```bash
set -euo pipefail
[[ "${BIOENV_BENCHMARK_MODE:-0}" != 1 ]]
: "${R_PACKAGE:?设置 R 包名}" "${R_INSTALL_SOURCE:?设置 bioc 或 github}"
r_cmd=(Rscript)
r_library_suffix="$("${r_cmd[@]}" --vanilla -e 'cat(R.version$platform, paste(R.version$major, sub("\\..*", "", R.version$minor), sep = "."), sep = "/")')"
export R_LIBS_USER="$PWD/.bioenv/R/$r_library_suffix"
mkdir -p -- "$R_LIBS_USER"
"${r_cmd[@]}" --vanilla - "$R_INSTALL_SOURCE" "$R_PACKAGE" "${R_GITHUB_REF:-}" <<'RS'
args <- commandArgs(trailingOnly = TRUE)
lib <- Sys.getenv("R_LIBS_USER")
stopifnot(dir.exists(lib), file.access(lib, 2L) == 0L)
if (args[1] == "bioc") {
  BiocManager::install(args[2], lib = lib, update = FALSE, ask = FALSE)
} else if (args[1] == "github") {
  stopifnot(grepl("^[^/]+/[^/@]+@[[:xdigit:]]{40}$", args[3]))
  remotes::install_github(args[3], lib = lib, upgrade = "never")
} else {
  stop("R_INSTALL_SOURCE 只能为 bioc 或 github")
}
print(find.package(args[2], lib.loc = lib))
print(packageVersion(args[2], lib.loc = lib))
RS
"${r_cmd[@]}" --vanilla script.R
```

在任务输出中记录安装来源、解析后的版本、解释器位置、实际加载路径及复现命令。Python 与 R 的缓存或临时依赖留在任务范围内。
