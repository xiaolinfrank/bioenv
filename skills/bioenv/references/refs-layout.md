# `/refs` 参考数据与离线运行

参考数据由平台以只读卷挂载，内容随任务分配。下面展示设计中的目录约定，实际路径和版本由清单给出。

```text
/refs/
├── MANIFEST.yaml
├── genomes/
│   ├── GRCh38/
│   │   ├── fasta/
│   │   ├── gtf/
│   │   └── index/{star,salmon,bwa,bowtie2,hisat2}/
│   └── GRCm39/
├── annotation/{vep,snpeff,msigdb,go,homer}/
├── db/{kraken2,metaphlan,busco,pfam,blast}/
└── biomni_datalake/
```

## 查询与绑定路径

```bash
bioenv refs
test -r /refs/MANIFEST.yaml && cat /refs/MANIFEST.yaml
```

清单描述资源名称、版本、来源、校验值及适用工具。根据任务确认物种、基因组构建、染色体命名、注释发布版、索引格式和建库工具版本。将确认后的绝对路径填入[分析模板](agent-recipes.md)的变量。

| 步骤 | 形参 | 使用前核对 |
|---|---|---|
| STAR 比对 | `--genomeDir "$STAR_INDEX"` | STAR 索引目录内的 `Genome`、`SA` 及 `genomeParameters.txt` 可读。GTF 和参考基因组版本对应。 |
| salmon 定量 | `-i "$SALMON_INDEX"` | 目录含可读索引元数据；转录本 ID、版本和定量用 `tx2gene.tsv` 一致。 |
| BWA-MEM2 比对 | `bwa-mem2 mem "$BWA_PREFIX" ...` | 使用清单中的 BWA-MEM2 索引前缀及全部配套文件，核对与 GATK FASTA 的序列字典。 |
| GATK | `-R "$REF_FASTA"` | FASTA `.fai` 与配套 `.dict` 齐全；BAM、VCF 的 contig 名称、长度和排序匹配。 |
| snpEff | `-c "$SNPEFF_CONF" -dataDir "$SNPEFF_DATA" -nodownload "$SNPEFF_DB"` | 配置中的基因组 key 与已安装数据库目录对应，`snpEffectPredictor.bin` 可读，数据库支持当前 snpEff 版本，与 VCF 构建版一致。 |
| MSigDB | `clusterProfiler::read.gmt()` 后传 `TERM2GENE` | GMT 的物种、发布版及基因 ID 类型与查询基因和背景一致。 |
| Biomni 数据湖 | 任务脚本读取清单中的资源实际路径 | 核对资源版本、子目录及评测分配。`biomni_datalake/` 只表示数据挂载。 |

## 离线检查与回退

1. `BIOENV_BENCHMARK_MODE=1`、`--network none` 或平台约定离线时，检查命令是否会隐式下载。使用本地模型权重、已存在的缓存或明确的禁下载选项。可信数据空间依照任务设定的联网和数据传输范围执行。
2. 人类 GO 用 `org.Hs.eg.db`，小鼠用 `org.mm.eg.db`。通过 `AnnotationDbi::keytypes()` 核对输入 ID，由 `clusterProfiler::enrichGO()` 进行本地分析。背景优先用本次统计检验中的基因集，记录映射前后基因数。
3. 先确认已有本地 GMT 或 `msigdbr` 当前版本可直接使用的平台缓存。部分 `msigdbr` 版本会在首次调用时取数。缓存缺失时使用清单中的本地 GMT；两者都缺失时可执行 GO，并标注 MSigDB 步骤受阻。KEGG 或 Enrichr 也只使用已提供且版本明确的本地基因集。
4. 对本地 BLAST 与 Kraken2，仅在清单中选定已就绪的库后使用。BLAST 参数是库的前缀，Kraken2 参数是包含数据库文件的目录。以下为读检查。

```bash
set -euo pipefail
# 按清单设置 BLAST_DB、BLAST_DBTYPE（nucl 或 prot）和 KRAKEN_DB。
bioenv run seq blastdbcmd -db "${BLAST_DB:?需要本地库前缀}" \
  -dbtype "${BLAST_DBTYPE:?指定 nucl 或 prot}" -info
for db_file in hash.k2d opts.k2d taxo.k2d; do
  test -r "${KRAKEN_DB:?需要本地库目录}/$db_file"
done
```

5. 缺少参考文件时记录资源名、物种与构建版本、索引工具版本、清单条目、预期绝对路径及失败的读检查。写明受影响的步骤、已有产物与下一步所需的平台挂载。保持 `/refs` 只读，禁止在任务容器里下载大型库或以其他构建版本临时代替。
