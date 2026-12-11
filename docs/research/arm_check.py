"""Check linux-64 / linux-aarch64 availability of candidate conda packages via api.anaconda.org."""
import json, sys, concurrent.futures as cf, urllib.request, os
from packaging.version import Version, InvalidVersion

PROXY = {"https": "http://127.0.0.1:7897", "http": "http://127.0.0.1:7897"}
opener = urllib.request.build_opener(urllib.request.ProxyHandler(PROXY))

BIOCONDA = """samtools bcftools htslib bedtools bwa bwa-mem2 bowtie2 hisat2 star minimap2 salmon kallisto subread rsem stringtie
fastqc multiqc fastp trimmomatic trim-galore cutadapt seqkit seqtk picard gatk4 freebayes deeptools macs2 macs3 homer
ucsc-bedgraphtobigwig blast diamond mmseqs2 hmmer mafft muscle clustalo iqtree fasttree raxml-ng spades megahit prokka bakta
quast busco kraken2 bracken metaphlan humann checkm2 prodigal snpeff ensembl-vep vcftools plink plink2 gcta bedops sambamba mosdepth
qualimap preseq umi_tools cnvkit manta strelka delly sniffles nanoplot flye medaka mageck gseapy pydeseq2 pysam pyfaidx pybedtools
cyvcf2 pyranges viennarna plannotate metaeuk phykit clipkit biokit sra-tools entrez-direct ncbi-datasets-cli gffread agat tabix
bismark chromap cooler hicexplorer pairtools arriba star-fusion rmats transdecoder trinity eggnog-mapper orthofinder cd-hit vsearch
gget scvelo scanpy-scripts bioconductor-deseq2 bioconductor-edger bioconductor-limma bioconductor-clusterprofiler bioconductor-org.hs.eg.db
bioconductor-genomicranges bioconductor-summarizedexperiment bioconductor-singlecellexperiment bioconductor-scater bioconductor-scran
bioconductor-dropletutils bioconductor-complexheatmap bioconductor-enhancedvolcano bioconductor-rtracklayer bioconductor-biomart
bioconductor-chipseeker bioconductor-diffbind bioconductor-dexseq bioconductor-tximport bioconductor-fgsea bioconductor-gsva
bioconductor-dada2 bioconductor-flowcore bioconductor-xcms bioconductor-sva bioconductor-maftools bioconductor-apeglm r-wgcna r-monocle3
bioconductor-annotationhub bioconductor-msigdbr r-msigdbr bioconductor-mofa2 bioconductor-celldex bioconductor-singler
openmm pyscenic harmony-pytorch cellpose scrublet""".split()

CONDAFORGE = """python r-base r-seurat r-tidyverse r-irkernel r-wgcna r-harmony r-ggpubr r-pheatmap r-survival r-survminer r-glmnet
numpy scipy pandas polars pyarrow scikit-learn statsmodels scanpy anndata mudata muon squidpy scvi-tools pytorch rdkit openmm biopython
umap-learn leidenalg python-igraph harmonypy jupyterlab rpy2 lifelines pymc networkx cobra python-libsbml scikit-bio biotite
xgboost lightgbm tensorflow jax duckdb ncbi-datasets-cli r-msigdbr cellpose harmonypy r-enrichr r-factominer weasyprint pandoc imagemagick graphviz openjdk nodejs""".split()

def fetch(ch, name):
    url = f"https://api.anaconda.org/package/{ch}/{name}"
    try:
        with opener.open(url, timeout=60) as r:
            d = json.load(r)
    except Exception as e:
        return ch, name, None, str(e)[:60]
    subdirs = {}
    for f in d.get("files", []):
        sd = f.get("attrs", {}).get("subdir") or f.get("attrs", {}).get("platform")
        subdirs.setdefault(sd, set()).add(f.get("version"))
    def latest(vs):
        best = None
        for v in vs:
            try:
                pv = Version(v)
            except (InvalidVersion, TypeError):
                continue
            if best is None or pv > best[0]:
                best = (pv, v)
        return best[1] if best else (sorted(vs)[-1] if vs else None)
    res = {k: latest(v) for k, v in subdirs.items() if k in ("linux-64", "linux-aarch64", "noarch")}
    return ch, name, res, None

jobs = [("bioconda", n) for n in BIOCONDA] + [("conda-forge", n) for n in CONDAFORGE]
rows = []
with cf.ThreadPoolExecutor(16) as ex:
    for ch, name, res, err in ex.map(lambda a: fetch(*a), jobs):
        rows.append((ch, name, res, err))

def vkey(v):
    try:
        return Version(v)
    except Exception:
        return Version("0")

out = []
for ch, name, res, err in rows:
    if err or res is None:
        status = f"NOT FOUND ({err})"
    elif "noarch" in res and ("linux-64" not in res or vkey(res["noarch"]) >= vkey(res["linux-64"])):
        status = f"noarch {res['noarch']}"
    else:
        x86 = res.get("linux-64"); arm = res.get("linux-aarch64")
        if arm is None:
            status = f"X86-ONLY (linux-64 {x86})"
        elif arm == x86:
            status = f"both {x86}"
        else:
            status = f"arm LAGS: linux-64 {x86} / aarch64 {arm}"
    out.append(f"{ch}\t{name}\t{status}")
print("\n".join(sorted(out)))
