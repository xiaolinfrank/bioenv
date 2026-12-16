# `/refs` 参考数据与离线运行

参考数据由平台以只读卷挂载到 `/refs`（对应共享 NAS 的 `生物信息参考数据库_bioenv_refs/`，当前学术科研全量分级目录由仓库 `refs-catalog/catalog.yaml` 与 `scripts/manage_refs.py` 维护）。`slim` 运行时与 `core` / `full` 计算层挂载同一份 `/refs:ro`，智能体可直接在 `slim` 内运行 `bioenv refs`、用 `jq`/`yq`/Python 查询 `MANIFEST.yaml` 并读取轻量 GMT/Marker/配体-受体 CSV，无需为查参考库先拉起计算容器。下面展示标准四级目录结构，实际可用条目、路径与落盘状态一律以 `/refs/MANIFEST.yaml` 为准。

```text
/refs/
├── MANIFEST.yaml                       # 机器可读全量清单（schema_version: 1, usage_scope: academic）
├── STATUS.md                           # 人类可读落盘状态表
├── tier0_基础高频库/
│   ├── genomes/
│   │   ├── GRCh38/gencode.v50/         # fasta/, gtf/, MD5SUMS, SHA256SUMS
│   │   └── GRCm39/gencode.vM39/        # fasta/, gtf/, MD5SUMS, SHA256SUMS
│   ├── pathways/
│   │   ├── msigdb/v2026.2/             # Hs + Mm GMT 全集
│   │   └── open_pathways/              # Reactome, WikiPathways, GO OBO
│   ├── epigenomics/core/               # ENCODE Blacklist v2, JASPAR 2026, UCSC liftOver/tracks
│   ├── singlecell/
│   │   ├── celltypist/                 # 61 个预训练细胞注释模型
│   │   ├── markers/                    # PanglaoDB / CellMarker
│   │   └── ligand_receptor/            # LIANA/OmniPath 17 库、CellPhoneDB v5、CellChat v2、CellTalkDB
│   ├── variants/clinical_core/         # ClinVar, CIViC, AlphaMissense, gnomAD v4.1 constraint
│   ├── protein/core/                   # Swiss-Prot, Pfam-A, Rfam, STRING v12.0
│   ├── pharma/
│   │   ├── chembl37/                   # ChEMBL 37 SQLite
│   │   ├── clinpgx/                    # PharmGKB / CPIC / PharmCAT
│   │   └── alphafold_proteomes_v6/     # AlphaFold DB v6 人/鼠全蛋白组结构
│   └── microbiome/silva_busco/         # SILVA 138.2 (DADA2), BUSCO odb12
├── tier1_NGS索引与变异基线/
│   ├── genomes/
│   │   ├── indexes/                    # 本地由 bioenv 构建的 STAR/Salmon/BWA/Bowtie2/HISAT2 索引
│   │   └── legacy_hg19_mm10/           # GENCODE v19 (GRCh37) + vM25 (GRCm38)
│   ├── gatk/hg38/                      # Broad hg38/v0 (dbSNP/Mills/1000G/HapMap) + somatic-hg38
│   └── popgen/1000g_grch38_plink2/     # 1000G Phase 3 GRCh38 PLINK2
├── tier2_药研数据湖与专业组学/
│   ├── biomni_datalake/                # Biomni 76 文件药研数据湖
│   ├── genomes/T2T-CHM13v2.0/          # hs1 / GCF_009914755.1
│   ├── microbiome/kraken2_pluspf16/    # Kraken2 PlusPF 16GB
│   ├── pharma/opentargets_latest/      # Open Targets Platform Parquet
│   ├── protein/uniref50/               # UniRef50
│   ├── tool_cli_dbs/                   # snpEff / VEP / MetaPhlAn / HUMAnN / HOMER / Bakta / CheckM2
│   └── academic_registered/            # 学术注册手工放置区（COSMIC / DrugBank / OncoKB 等）
└── tier3_TB级全量参考库/
    ├── microbiome/kraken2_pluspf_full/
    ├── protein/uniref90/
    └── blast/                          # NCBI core_nt / clustered_nr
```

## 查询与绑定路径

每个任务在引用 `/refs` 下的任何文件之前，先查询清单并筛选 **`status == "READY"`** 的数据集。

```bash
bioenv refs
# 仅列出当前已就绪（READY）数据集的 ID、档位、版本与相对路径
bioenv refs --json | jq -r '
  .data.datasets | to_entries[]
  | select(.value.status == "READY")
  | [.key, .value.tier, .value.version, ("/refs/" + .value.path)] | @tsv'
```

在 Python 脚本中可直接读取 `bioenv refs --json` 或 `/refs/MANIFEST.yaml` 绑定绝对路径：

```python
import pathlib, yaml

manifest = yaml.safe_load(pathlib.Path("/refs/MANIFEST.yaml").read_text(encoding="utf-8"))
ds = manifest["datasets"]["GRCh38_gencode_v50"]
assert ds["status"] == "READY", f"数据集未就绪: {ds['status']}"
ref_dir = pathlib.Path("/refs") / ds["path"]
```

### `MANIFEST.yaml` 字段与状态约定

- 顶层字段：`schema_version`、`usage_scope`（`academic`）、`generated_at`、`datasets`。
- 单条目字段：`tier`、`status`、`version`、`path`（相对 `/refs` 的目录）、`source`、`organism`、`license`、`tools`、`file_count`、`size_bytes`、`size_human`，基因组与变异条目另含 `chr_style`（如 `ucsc_chr` 表示 `chr1` 命名），已校验条目附 `checksum_file`（指向目录内 `SHA256SUMS`）。
- 状态取值：
  - `READY`：文件完整落盘并已写入 `SHA256SUMS`，可直接绑定使用。
  - `PARTIAL`：部分文件仍在传输或含 `.part` 缓存，**禁止**当作完整库使用（除非仅引用已完成且已核对校验和的单个文件）。
  - `NOT_DOWNLOADED` / `BUILD_PENDING` / `CLI_PENDING` / `MANUAL_REGISTER`：尚未落盘、待本地建索引、待工具 CLI 拉库或待学术注册手工置入，**不可调用**，按下方规则报告缺失。

### 常用数据集路径映射与运行前核对

将从 `MANIFEST.yaml` 解析出的绝对路径填入[分析模板](agent-recipes.md)的变量，并逐项核对配套文件：

| 步骤 / 领域 | 对应清单键（`datasets.<id>`） | 形参 / 变量 | 使用前核对 |
|---|---|---|---|
| 参考基因组与注释 | `GRCh38_gencode_v50` / `GRCm39_gencode_vM39` / `Genomes_Legacy_hg19_mm10` / `T2T_CHM13v2` | `REF_FASTA`、`REF_GTF` | 核对 `chr_style`（`ucsc_chr` vs Ensembl 无 `chr`）、版本及配套 `.fai`/`.dict`；压缩 `.fa.gz` 按工具需求先确认是否支持 bgzip 或需读取解压索引目录 |
| STAR 比对 | `GRCh38_GRCm39_Aligner_Indexes` | `--genomeDir "$STAR_INDEX"` | 确认状态为 `READY`；目录内 `Genome`、`SA`、`genomeParameters.txt` 可读，且与任务 GTF 版本一致 |
| Salmon 定量 | `GRCh38_GRCm39_Aligner_Indexes` | `-i "$SALMON_INDEX"` | 目录含可读 `versionInfo.json`；转录本 ID、版本号及 `tx2gene.tsv` 与索引构建注释一致 |
| BWA-MEM2 比对 | `GRCh38_GRCm39_Aligner_Indexes` | `bwa-mem2 mem "$BWA_PREFIX" ...` | 核对 BWA-MEM2 索引前缀及全部配套文件，并与 GATK FASTA 序列字典一致 |
| GATK 变异基线 | `GATK_hg38_Bundle` | `DBSNP_VCF`、`KNOWN_INDELS`、`GNOMAD_AF`、`PON_VCF` | 检查 `tier1_NGS索引与变异基线/gatk/hg38/` 及 `somatic/` 下 `.vcf.gz` 与 `.tbi`/`.idx` 齐全，contig 名称与排序匹配 `REF_FASTA` |
| 临床变异注释 | `Variants_Clinical_Core` | `CLINVAR_VCF`、`ALPHAMISSENSE_TSV` | 区分 `GRCh38` 与 `GRCh37`（`hg38`/`hg19`）文件，避免跨构建版本混用 |
| snpEff / VEP 注释 | `ToolCLI_Metagenome_Annotation` | `SNPEFF_DATA`/`SNPEFF_DB`、`VEP_CACHE` | `snpEffectPredictor.bin` 或 VEP cache 目录可读且版本匹配镜像内 `snpEff 5.4` / `vep 116`；调用时加 `-nodownload` 或 `--offline --cache` |
| MSigDB / 开源通路 | `MSigDB_v2026_2` / `Pathways_Open` | `MSIGDB_GMT` | 按物种（`Hs` / `Mm`）与基因 ID 类型（`symbols` vs `entrez`）选 GMT，传给 `clusterProfiler::read.gmt()` 或 `fgsea::gmtPathways()` |
| 单细胞参考注释 | `SingleCell_CellTypist` / `SingleCell_Markers` | `CELLTYPIST_MODEL` | 显式传入本地 `.pkl` 模型绝对路径，避免 `celltypist` 联网拉取模型 |
| 细胞通讯配体-受体 | `SingleCell_LigandReceptor` | `LR_DIR` | `liana` 已内置 17 资源 `omni_resource.csv`；需要通路/复合物/R 元数据时读取 `/refs/tier0_基础高频库/singlecell/ligand_receptor/` 下的 `cellphonedb_v5/*.csv`、`cellchat_v2/CellChatDB.{human,mouse}.rda`、`omnipath/*.tsv` |
| 药研与结构数据 | `Pharma_ChEMBL37` / `AlphaFold_Proteomes_v6` / `Biomni_Data_Lake` / `OpenTargets_Platform_Parquet` | `CHEMBL_SQLITE`、`AFDB_TAR`、`BIOMNI_DIR`、`OT_PARQUET` | `ChEMBL` / `AlphaFold` 大压缩包只读读取或按需解压单条目到 `$TMPDIR`，禁止写入 `/refs` |
| 微生物 / 宏基因组 | `Microbiome_SILVA_BUSCO` / `Kraken2_PlusPF_16GB` / `ToolCLI_Metagenome_Annotation` | `SILVA_FA`、`BUSCO_LINEAGE`、`KRAKEN_DB`、`BAKTA_DB`、`CHECKM2_DB` | BUSCO 加 `--offline -l "$BUSCO_LINEAGE"`；Bakta/CheckM2 显式传 `--db` / `--database_path` |

## 离线检查与回退

1. `BIOENV_BENCHMARK_MODE=1`、`--network none` 或平台约定离线时，检查命令是否会隐式联网。所有工具必须传离线参数或本地数据库路径（如 `snpEff -nodownload`、`vep --offline --cache`、`busco --offline`）。
2. 人类 GO 用镜像内置 `org.Hs.eg.db`，小鼠用内置 `org.Mm.eg.db`。通过 `AnnotationDbi::keytypes()` 核对输入 ID，由 `clusterProfiler::enrichGO()` 进行本地分析。背景优先用本次统计检验中的基因集，记录映射前后基因数。
3. MSigDB 富集优先使用 `/refs/tier0_基础高频库/pathways/msigdb/v2026.2/` 下的本地 GMT（经 `MANIFEST.yaml` 核对 `READY`）。仅当确认镜像或挂载缓存支持离线加载时才调用 `msigdbr()`。若本地 GMT 与缓存均缺失，可先完成 GO 分析并明确标注 MSigDB 受阻。KEGG 与 Enrichr 同样仅限使用本地已版本化的基因集。
4. 对本地 BLAST 与 Kraken2，仅在清单中确认为 `READY` 后使用。BLAST 参数是库前缀，Kraken2 参数是数据库目录。以下为只读预检查：

```bash
set -euo pipefail
# 按 MANIFEST.yaml 设置 BLAST_DB、BLAST_DBTYPE（nucl 或 prot）和 KRAKEN_DB。
bioenv run seq blastdbcmd -db "${BLAST_DB:?需要本地库前缀}" \
  -dbtype "${BLAST_DBTYPE:?指定 nucl 或 prot}" -info
for db_file in hash.k2d opts.k2d taxo.k2d; do
  test -r "${KRAKEN_DB:?需要本地库目录}/$db_file"
done
```

5. 需抽查单库完整性时，可在对应目录内校验 `SHA256SUMS`（只读操作）：

```bash
(cd "/refs/tier0_基础高频库/genomes/GRCh38/gencode.v50" && sha256sum -c SHA256SUMS)
```

6. 缺少参考文件或条目状态非 `READY` 时，记录数据集 ID、当前状态、物种与构建版本、工具版本、预期绝对路径及受影响步骤，请平台补齐挂载或运行 `scripts/manage_refs.py` / 建索引脚本。保持 `/refs` 只读，禁止在任务容器中下载多 GB 参考库，也禁止用不同基因组版本（如用 `hg19` 冒充 `GRCh38`）临时代替。
