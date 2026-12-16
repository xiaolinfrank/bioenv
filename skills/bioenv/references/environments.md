# bioenv 镜像层级与锁定版本

环境及直接依赖以 `pixi.toml` v0.5.0 为准，表中版本取自 `docs/research/lock_summary.txt`。同一单元格内并列两值时，顺序为 `linux-64` / `linux-aarch64`。锁文件摘要包含部分传递依赖，实际镜像的命令、版本和包装映射通过 `bioenv info`、`bioenv list`（`slim` 中可用 `--remote`）与 `bioenv which` 确认。

## 镜像层级

| 层级 | 新增环境 | 累计环境数 |
|---|---|---:|
| `slim` | `slim`（独立平行分支，智能体运行时与轻量分析） | 1 |
| `core` | `bio`、`qc`、`align`、`rnaquant`、`fetch`、`wf` | 6 |
| `full` | `r-legacy`、`variant`、`epi`、`seq`、`asm`、`longread`、`gatk`、`meta`、`hic`、`chem`、`bakta`、`checkm2`、`vep`、`sv-manta`、`sc-ext`、`assay` | 22 |
| `dl` | `dl`（CPU，**暂不发布**，保留锁文件定义，待 GPU 服务器阶段统一构建验证） | 23 |

## 环境速查

工具列列出代表性直接依赖，命令列使用镜像包装名。遇到同名命令，查询它的实际映射后再决定是否显式指定环境。

| 环境 | 首次提供 | 锁定运行时与关键版本 | 工具与库 | 隔离原因 | 调用方式 |
|---|---|---|---|---|---|
| `slim` | `slim` | Python 3.12.16、R 4.5.3、Node.js 22.23.5、pnpm 10.33.1、NumPy 2.5.5、pandas 2.3.3、AnnData 0.13.5、pysam 0.24.1、mcp 2.3.0 | Polars、DuckDB、Arrow、rdata、scipy、sklearn、lifelines、matplotlib/seaborn/plotly、docx/pptx/pypdf/pdfplumber/poppler、pandoc/weasyprint、tidyverse、data.table、pheatmap、survival、r-arrow、ragg、seqkit、csvtk、rg/fd/jq/yq、uv/uvx、tmux/ssh/rsync | 智能体常驻运行时与轻量分析底座；与 `bio` 对齐 Python 3.12 / R 4.5 / pandas 2.3 主版本，剥离 Bioconductor、编译链与重型生信工具以控制体量，内置 `remote-catalog.json` 指引投送 `core`/`full` | `python`、`Rscript`、`node`、`bioenv list --remote`、`bioenv which <tool>` |
| `bio` | `core` | Python 3.12.16、R 4.5.3、Bioconductor 3.22、NumPy 2.5.5、Seurat 5.5.1、Signac 1.17.1、DESeq2 1.50.2、DEqMS 1.28.0、clusterProfiler 4.18.4、Scanpy 1.12.5、LIANA 2.0.0、CellRank 2.4.0、pertpy 1.4.0、RDKit 2026.09.3 | Jupyter、rpy2、reticulate、tiledbsoma、cellxgene-census、FAISS、OpenSlide、pypdf/pdfplumber/tesseract、ripgrep、pyBigWig、hmmlearn、GEOparse、edgeR、limma、fgsea、WGCNA、ComplexHeatmap、OpenMM、samtools、bcftools、bedtools、seqkit、uv | R/Python 联合运行；常用组学、单细胞（含离线细胞通讯 LIANA）、病理、蛋白组与文档解析共用同一环境 | `python script.py`、`Rscript script.R`、`rg`、`samtools` |
| `r-legacy` | `full` | R 4.3.3、Bioconductor 3.18、Seurat 4.4.0、DESeq2 1.42.0、clusterProfiler 4.10.0；传递依赖 Python 3.13.16 | Seurat v4、harmony、WGCNA、msigdbr、scater、scran、ComplexHeatmap | 保留老论文脚本所需的 R、Bioconductor 与 Seurat API | `bioenv run r-legacy Rscript script.R` |
| `qc` | `core` | Python 3.12.16、OpenJDK 27.0.1.1、NumPy 2.5.5 | FastQC、MultiQC、fastp、cutadapt、Trim Galore、Trimmomatic、seqkit、seqtk、UMI-tools | 独立保留质控工具的 Java 与 Python 依赖 | `fastqc`、`fastp`、`multiqc` |
| `align` | `core` | Python 3.12.16、R 4.5.3、OpenJDK 27.0.1.1 / 25.0.2、STAR 2.7.11b、htslib 1.24 | BWA、BWA-MEM2、Bowtie2、HISAT2、STAR、minimap2、sambamba、mosdepth、Picard、Qualimap | 保留比对工具的 htslib 和 Java 依赖 | `STAR`、`bwa-mem2`、`bioenv run align samtools --version` |
| `rnaquant` | `core` | Python 3.12.15、R 4.4.3 / 4.4.2、salmon 1.12.1 / 1.10.3、htslib 1.24 / 1.22.1 | salmon、kallisto、Subread（featureCounts）、RSEM、StringTie、gffread、AGAT | 隔离 RSEM 等定量工具的 htslib 约束 | `salmon`、`featureCounts` |
| `variant` | `full` | Python 3.10.22、NumPy 1.26.4、OpenJDK 21.0.13.1 / 21.0.8、CNVkit 0.9.13、snpEff 5.4.0c、VarDictJava 1.8.4 | bcftools、FreeBayes、VCFtools、snpEff、VarDictJava、PLINK、PLINK2、DELLY、CNVkit | CNVkit 使用 Python 3.10 与 NumPy 1.x；snpEff 使用 Java 21 | `snpEff`、`vardict-java`、`bioenv run variant python script.py` |
| `epi` | `full` | Python 3.12.16、NumPy 2.5.5、MACS3 3.1.0、MAGeCK 0.5.9.5、htslib 1.25 | MACS3、MAGeCK、HOMER、deepTools、chromap、Bismark、Bowtie2、UCSC 格式转换工具 | 保留表观组与 CRISPR 筛选工具及配套比对依赖 | `macs3`、`mageck`、`bamCoverage` |
| `seq` | `full` | Python 3.12.16、NumPy 2.5.5、BLAST 2.17.0 / 2.16.0、MrBayes 3.2.10、tskit 1.0.4 | BLAST、DIAMOND、MMseqs2、HMMER、MAFFT、MUSCLE、Clustal Omega、trimAl、ClipKIT、PhyKIT、IQ-TREE、FastTree、RAxML-NG、MrBayes、tskit、CD-HIT、VSEARCH、Prodigal、ViennaRNA | 序列比对、系统发育与群体树序列程序独立维护 | `mafft`、`iqtree2`（优先包装 IQ-TREE 3）、`mb`、`bioenv run seq python script.py` |
| `asm` | `full` | Python 3.13.18、NumPy 2.3.5、OpenJDK 25.0.2、QUAST 5.3.0、AUGUSTUS 3.5.0 | SPAdes、MEGAHIT、Flye、QUAST、BUSCO、AUGUSTUS | ARM64 的 QUAST 构建需要 Python 3.13（附 `setuptools <82` 提供 `distutils`） | `quast.py`、`busco`、`augustus`、`bioenv run asm python script.py` |
| `longread` | `full` | Python 3.12.16、pysam 0.24.1、samtools 1.25 | minimap2、NanoPlot、Sniffles、samtools | 隔离长读长工具与 pysam 依赖 | `NanoPlot`、`sniffles`、`bioenv run longread minimap2 --version` |
| `fetch` | `core` | 摘要未列运行时版本 | SRA Toolkit、Entrez Direct、NCBI Datasets CLI | 公共数据获取工具集中维护；使用受任务联网策略约束 | `prefetch`、`fasterq-dump`、`datasets` |
| `gatk` | `full` | OpenJDK 17.0.21.1、Python 3.10.22、GATK 4.6.2.0、samtools 1.24 / 1.25 | GATK4、Picard、samtools | 固定 Java 17，与 `variant` 的 Java 21 分开 | `gatk`、`bioenv run gatk java -version` |
| `meta` | `full` | Python 3.12.16、R 4.5.3、BLAST 2.17.0 / 2.16.0、pysam 0.24.0 / 0.24.1 | Kraken2、Bracken、MetaPhlAn、HUMAnN | HUMAnN 约束 MetaPhlAn 版本，数据库单独挂载 | `kraken2`、`bracken`、`metaphlan` |
| `hic` | `full` | Python 3.11.18、NumPy 1.26.4、pandas 2.3.3、pysam 0.23.3 | pairtools、cooler、HiCExplorer、chromap、samtools | pairtools 的 NumPy 1.x 依赖与 `bio` 的 NumPy 2.x 分开 | `pairtools`、`cooler`、`bioenv run hic python script.py` |
| `chem` | `full` | Python 3.12.16、RDKit 2026.03.1、OpenBabel 3.2.1、Vina 1.2.7、Meeko 0.8.0、PLIP 3.0.1、Foldseek、PyMOL 3.1.0、GROMACS 2026.3 | OpenBabel、AutoDock Vina、Meeko（PyPI 锁定）、PLIP、Foldseek、PyMOL、GROMACS、PubChemPy、descriptastorus | 结构生物学、分子对接与动力学工具链与主分析环境隔离 | `obabel`、`vina`、`mk_prepare_ligand.py`、`plip`、`foldseek`、`pymol`、`gmx` |
| `bakta` | `full` | Python 3.11.18、Bakta 1.12.2 / 1.11.4、DIAMOND 2.2.9、BLAST 2.17.0 / 2.16.0 | Bakta、pyrodigal、HMMER、Infernal、AMRFinderPlus | Bakta 依赖 libzlib 1.3 与 Python 3.11，与 Prokka 的 zlib 1.2 隔离 | `bakta` |
| `checkm2` | `full` | Python 3.12.15、CheckM2 1.1.0、DIAMOND 2.2.8、LightGBM 4.7.0、TensorFlow 2.18.0 | CheckM2 | CheckM2 依赖特定 DIAMOND 与 ML 栈，独立隔离 | `checkm2` |
| `vep` | `full` | Perl 5.32.1、Ensembl VEP 116.3、Prokka 1.15.6、htslib 1.21 / 1.22.1 | Ensembl VEP、`filter_vep`、Prokka | 独立维护重型 Perl/BioPerl 生态 | `vep`、`filter_vep`、`prokka` |
| `sv-manta` | `full` | Python 2.7.15、Manta 1.6.0 | Manta（`configManta.py`） | Manta 工作流配置器仍依赖 Python 2.7，极简隔离（约 80 MB） | `configManta.py` |
| `sc-ext` | `full` | Python 3.10.22、NumPy 1.23.5、PyTorch 2.13.0、pySCENIC 0.12.1、mofapy2 0.7.5 | pySCENIC、arboreto、mofapy2、harmony-pytorch、airr | pySCENIC 与 arboreto 依赖旧版 NumPy 1.23/Dask 2023，须与 `bio` 隔离；mofapy2 双架构覆盖 MOFA 因子分解 | `pyscenic`、`airr-tools`、`bioenv run sc-ext python script.py` |
| `assay` | `full` | Python 3.12.16、NumPy 1.26.4、fcsparser 0.2.8、pymzML 2.5.11、PyMassSpec 2.7.0.post1、trackpy 0.7 | fcsparser、pymzML、PyMassSpec（导入名 `pyms`，PyPI 锁定）、trackpy、bokeh | Python 流式、质谱与追踪库依赖 NumPy 1.26 及特定依赖，与 `bio` 隔离并补齐 R `flowCore`/`xcms` | `bioenv run assay python script.py` |
| `wf` | `core` | Python 3.12.16、OpenJDK 21.0.13.1、NumPy 2.5.5 | Nextflow、Snakemake | 工作流引擎独立维护 Java/Python，使用本地执行器经包装调用工具 | `nextflow`、`snakemake` |
| `dl` | `dl`（暂不发布） | Python 3.12.16、PyTorch CPU 2.15.0、NumPy 2.5.5、Scanpy 1.12.5、AnnData 0.13.5 | scvi-tools、transformers、Cellpose、fair-esm（导入名 `esm`） | CPU 建模依赖独立；Cellpose 与 fair-esm 由 PyPI 锁定（当前暂不发布，待 GPU 阶段验证） | `bioenv run dl python script.py` |

## 跨架构与旁路

- `linux-64` 对应 x86_64，`linux-aarch64` 对应 ARM64。清单中的环境均已对两个 Linux 平台求解。Apple Silicon 主机使用 ARM64 Linux 容器时，仍以容器的 `bioenv info` 和 `uname -m` 核对架构。
- 默认 `bio` 的 samtools/htslib 为 1.25 / 1.23.1。`variant` 的 htslib 为 1.24 / 1.21，`rnaquant` 的 htslib 为 1.24 / 1.22.1，`seq` 和 `meta` 的 BLAST 为 2.17.0 / 2.16.0。`align` 的 Java 主版本分别为 27 / 25。
- `bio` 解中含传递依赖 PyTorch 2.12.0。需要 scvi-tools、Cellpose、transformers 或 ESM 时须在 `dl` 层或 GPU 旁路镜像运行；当前仅正式发布 `core` 与 `full`，`dl` 层保留定义但暂不发布，待 GPU 服务器阶段统一构建验证。
- 同一包名跨架构或跨环境可能解析到不同 ABI。跨环境传递 BAM、VCF、TSV、H5AD 等文件，复跑时记录产生文件的工具版本。需要指定版本时先验证实际镜像。
- Cell Ranger、DIA-NN、GCTA、AlphaFold/Boltz、QIIME 2，以及设计列出的 monocle3、R 版 MOFA2（Python 侧已由 `sc-ext` 中的 `mofapy2` 覆盖）、preseq、Trinity 均未纳入当前基线。需要时由任务平台分配符合架构、授权及 CPU/GPU 需求的旁路环境。`biomni` 也未在当前 Pixi 工作区中定义。
