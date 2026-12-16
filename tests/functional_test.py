#!/usr/bin/env python3
"""Exercise the installed analysis stacks with tiny, offline synthetic data."""

import json
import os
from pathlib import Path
import random
import re
import subprocess
import tempfile


ROOT = Path(os.environ.get("BIOENV_ROOT", "/opt/bioenv"))
BIOENV = str(ROOT / "bin" / "bioenv")

PYTHON_ANALYSIS = r"""
import subprocess
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.font_manager import FontProperties
from matplotlib.ft2font import FT2Font
import numpy as np
import pandas as pd
import scanpy as sc
import liana as li
from rdkit import Chem
from rdkit.Chem import Descriptors, rdFingerprintGenerator

rng = np.random.default_rng(7)
counts = rng.poisson(5, (60, 40))
counts[:30, :10] += 20
df = pd.DataFrame(counts, index=[f'cell{i}' for i in range(60)], columns=[f'g{i}' for i in range(40)])
adata = sc.AnnData(df)
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
sc.pp.pca(adata, n_comps=10)
sc.pp.neighbors(adata, n_neighbors=8, n_pcs=10)
sc.tl.leiden(adata, flavor='igraph', n_iterations=2, random_state=7)
assert adata.obsm['X_pca'].shape == (60, 10) and adata.obs['leiden'].nunique() >= 2

# Offline LIANA cell-cell communication check using bundled consensus resource
lr_res = li.rs.select_resource('consensus')
assert len(lr_res) > 4000 and {'ligand', 'receptor'}.issubset(lr_res.columns)
lr_genes = sorted({g for s in pd.concat([lr_res['ligand'].head(80), lr_res['receptor'].head(80)]) for g in s.split('_')})
lr_counts = rng.poisson(6, (40, len(lr_genes))).astype(float)
lr_counts[:20, :len(lr_genes) // 2] += 15
lr_counts[20:, len(lr_genes) // 2:] += 15
lr_adata = sc.AnnData(pd.DataFrame(lr_counts, index=[f'c{i}' for i in range(40)], columns=lr_genes))
lr_adata.obs['cell_type'] = pd.Categorical(['T_CD8'] * 20 + ['T_CD4'] * 20)
sc.pp.normalize_total(lr_adata, target_sum=1e4)
sc.pp.log1p(lr_adata)
li.mt.rank_aggregate(lr_adata, groupby='cell_type', resource_name='consensus', expr_prop=0.1, n_perms=20, use_raw=False, verbose=False)
assert 'liana_res' in lr_adata.uns and len(lr_adata.uns['liana_res']) > 0

aspirin = Chem.MolFromSmiles('CC(=O)Oc1ccccc1C(=O)O')
assert 180.0 < Descriptors.MolWt(aspirin) < 180.3
fingerprint = rdFingerprintGenerator.GetMorganGenerator(radius=2).GetFingerprint(aspirin)
assert fingerprint.GetNumOnBits() > 0

title = '细胞聚类'
font_list = subprocess.check_output(['/usr/bin/fc-list', '-f', '%{file}\n', 'Noto Sans CJK SC'], text=True)
font = next((path for path in sorted(set(font_list.splitlines()))
             if all(FT2Font(path).get_char_index(ord(char)) for char in title)), None)
assert font, 'Noto Sans CJK with Chinese glyphs is unavailable'
fig, ax = plt.subplots()
ax.scatter(*adata.obsm['X_pca'][:, :2].T, c=adata.obs['leiden'].cat.codes)
ax.set_title(title, fontproperties=FontProperties(fname=font))
fig.savefig('python.png')
assert Path('python.png').read_bytes().startswith(b'\x89PNG\r\n\x1a\n')
"""

SEURAT_PCA = r"""
set.seed(7)
counts <- matrix(rpois(120 * 80, lambda=5), 120, 80,
                 dimnames=list(paste0('g', 1:120), paste0('cell', 1:80)))
counts[1:20, 1:40] <- counts[1:20, 1:40] + 25L
obj <- Seurat::CreateSeuratObject(counts)
obj <- Seurat::NormalizeData(obj, verbose=FALSE)
obj <- Seurat::FindVariableFeatures(obj, nfeatures=60, verbose=FALSE)
obj <- Seurat::ScaleData(obj, verbose=FALSE)
obj <- Seurat::RunPCA(obj, npcs=10, verbose=FALSE)
stopifnot(nrow(Seurat::Embeddings(obj, 'pca')) == 80)
"""

R_ANALYSIS = r"""
set.seed(7)
dds <- DESeq2::makeExampleDESeqDataSet(n=100, m=8, betaSD=1)
res <- DESeq2::results(DESeq2::DESeq(dds, quiet=TRUE))
stopifnot(nrow(res) == 100, any(is.finite(res$pvalue)))
""" + SEURAT_PCA + r"""
obj <- Seurat::FindNeighbors(obj, dims=1:8, k.param=10, verbose=FALSE)
obj <- Seurat::FindClusters(obj, random.seed=7, verbose=FALSE)
stopifnot(length(obj$seurat_clusters) == 80, length(unique(obj$seurat_clusters)) >= 2)

scores <- setNames(rnorm(120), paste0('g', 1:120))
scores[1:20] <- scores[1:20] + 6
enrichment <- fgsea::fgsea(list(signal=names(scores)[1:20]), scores, nproc=1)
stopifnot(nrow(enrichment) == 1, is.finite(enrichment$NES), enrichment$NES > 0)
grDevices::png('r.png', type='cairo')
print(ggplot2::ggplot(as.data.frame(enrichment), ggplot2::aes(pathway, NES)) + ggplot2::geom_col())
grDevices::dev.off()
stopifnot(file.info('r.png')$size > 0)
"""


def command(env, *argv, cwd):
    result = subprocess.run([BIOENV, "run", env, "--", *argv], cwd=cwd,
                            stdin=subprocess.DEVNULL, capture_output=True, text=True,
                            errors="replace", timeout=300)
    if result.returncode:
        raise RuntimeError(f"{env}/{argv[0]} exited {result.returncode}\n{(result.stdout + result.stderr)[-4000:]}")
    return result.stdout, result.stderr


def bwa_and_samtools(cwd):
    command("align", "bwa", "index", "ref.fa", cwd=cwd)
    sam, _ = command("align", "bwa", "mem", "-t", "1", "ref.fa", "reads.fq", cwd=cwd)
    (cwd / "reads.sam").write_text(sam, encoding="ascii")
    command("bio", "samtools", "sort", "-o", "reads.bam", "reads.sam", cwd=cwd)
    stats, _ = command("bio", "samtools", "flagstat", "reads.bam", cwd=cwd)
    assert re.search(r"^2 \+ 0 mapped \(", stats, re.MULTILINE), stats


def qc(cwd):
    command("qc", "fastp", "-w", "1", "--dont_eval_duplication", "--disable_adapter_trimming", "-i", "reads.fq",
            "-o", "clean.fq", "-h", "fastp.html", "-j", "fastp.json", cwd=cwd)
    report = json.loads((cwd / "fastp.json").read_text(encoding="utf-8"))
    assert report["summary"]["after_filtering"]["total_reads"] == 2
    assert (cwd / "clean.fq").stat().st_size > 0


def blast(cwd):
    command("seq", "makeblastdb", "-in", "ref.fa", "-dbtype", "nucl", "-out", "testdb", cwd=cwd)
    hits, _ = command("seq", "blastn", "-query", "ref.fa", "-db", "testdb", "-outfmt",
                      "6 qseqid sseqid pident length", cwd=cwd)
    assert "ref\tref\t100.000\t420" in hits, hits


def java_tool(cwd, env, tool, flag, java_version):
    stdout, stderr = command(env, tool, flag, cwd=cwd)
    assert re.search(r"\d+\.\d+", stdout + stderr), stdout + stderr
    stdout, stderr = command(env, "java", "-version", cwd=cwd)
    assert re.search(rf'version "{java_version}(?:[.+-]|\")', stdout + stderr), stdout + stderr


SLIM_PYTHON = r"""
import subprocess
from pathlib import Path

import anndata as ad
import docx
import duckdb
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.font_manager import FontProperties
from matplotlib.ft2font import FT2Font
import mcp
import numpy as np
import pandas as pd
import polars as pl
from pptx import Presentation
import rdata

rng = np.random.default_rng(7)
df = pd.DataFrame({
    'sample': [f's{i}' for i in range(20)],
    'arm': ['ctrl'] * 10 + ['treat'] * 10,
    'time': rng.integers(5, 60, size=20),
    'event': rng.integers(0, 2, size=20),
    'score': rng.normal(10, 2, size=20),
})
df.to_parquet('slim_table.parquet', index=False)
pl_df = pl.read_parquet('slim_table.parquet')
assert pl_df.shape == (20, 5)
avg = duckdb.sql("SELECT arm, avg(score) AS m FROM 'slim_table.parquet' GROUP BY arm").fetchall()
assert len(avg) == 2

adata = ad.AnnData(rng.poisson(5, (30, 12)).astype(np.float32))
adata.obs['cell_type'] = ['T'] * 15 + ['B'] * 15
adata.write_h5ad('slim_mini.h5ad')
backed = ad.read_h5ad('slim_mini.h5ad', backed='r')
assert backed.shape == (30, 12) and backed.obs['cell_type'].nunique() == 2
backed.file.close()

doc = docx.Document()
doc.add_paragraph('bioenv-slim report')
doc.save('slim.docx')
prs = Presentation()
prs.slides.add_slide(prs.slide_layouts[0])
prs.save('slim.pptx')
assert Path('slim.docx').stat().st_size > 0 and Path('slim.pptx').stat().st_size > 0
assert hasattr(rdata, 'read_rds') and hasattr(mcp, '__name__')

title = '轻分析中文测试'
font_list = subprocess.check_output(['/usr/bin/fc-list', '-f', '%{file}\n', 'Noto Sans CJK SC'], text=True)
font = next((path for path in sorted(set(font_list.splitlines()))
             if all(FT2Font(path).get_char_index(ord(char)) for char in title)), None)
assert font, 'Noto Sans CJK with Chinese glyphs is unavailable'
fig, ax = plt.subplots()
ax.plot([1, 2, 3], [3, 5, 4])
ax.set_title(title, fontproperties=FontProperties(fname=font))
fig.savefig('slim_python.png')
assert Path('slim_python.png').read_bytes().startswith(b'\x89PNG\r\n\x1a\n')
"""

SLIM_R = r"""
suppressPackageStartupMessages({
  library(arrow)
  library(data.table)
  library(ggplot2)
  library(survival)
  library(ragg)
})
df <- as.data.table(arrow::read_parquet('slim_table.parquet'))
stopifnot(nrow(df) == 20, all(c('sample', 'arm', 'time', 'event', 'score') %in% names(df)))
fit <- survival::survfit(survival::Surv(time, event) ~ arm, data = df)
stopifnot(length(fit$strata) == 2)
p <- ggplot(df, aes(arm, score)) + geom_boxplot() +
  labs(title = '基础 R 中文绘图') + theme_minimal(base_family = 'Noto Sans CJK SC')
ggsave('slim_r.png', p, device = ragg::agg_png, width = 4, height = 3, dpi = 150)
stopifnot(file.info('slim_r.png')$size > 0)
"""


def slim_runtime_tools(cwd):
    out, _ = command("slim", "node", "-e", "console.log(JSON.stringify({v: process.version, ok: 2 + 2 === 4}))", cwd=cwd)
    parsed = json.loads(out.strip())
    assert parsed["v"].startswith("v22.") and parsed["ok"] is True, parsed
    for argv in (
        ("npm", "--version"),
        ("pnpm", "--version"),
        ("ssh", "-V"),
        ("rsync", "--version"),
        ("tmux", "-V"),
        ("patch", "--version"),
        ("diff", "--version"),
        ("tree", "--version"),
        ("yq", "--version"),
        ("seqkit", "version"),
        ("csvtk", "version"),
        ("pdftoppm", "-v"),
    ):
        command("slim", *argv, cwd=cwd)


def slim_remote_routing(cwd):
    for tool_name, expected_tier, expected_env in (
        ("STAR", "core", "align"),
        ("DESeq2", "core", "bio"),
        ("vina", "full", "chem"),
        ("pyscenic", "full", "sc-ext"),
    ):
        result = subprocess.run([BIOENV, "which", tool_name], cwd=cwd, capture_output=True, text=True, check=True)
        out = result.stdout
        assert f"Compute tier: {expected_tier}" in out and f"Environment: {expected_env}" in out, out
    remote = json.loads(subprocess.check_output([BIOENV, "list", "--remote", "--json"], cwd=cwd, text=True))
    assert len(remote) >= 140, len(remote)


def chem_stack(cwd):
    (cwd / "aspirin.smi").write_text("CC(=O)Oc1ccccc1C(=O)O aspirin\n", encoding="ascii")
    command("chem", "obabel", "aspirin.smi", "-O", "aspirin.pdbqt", "--gen3d", cwd=cwd)
    pdbqt = (cwd / "aspirin.pdbqt").read_text(encoding="ascii", errors="replace")
    assert "ATOM" in pdbqt and "ROOT" in pdbqt, pdbqt[:400]
    out, err = command("chem", "vina", "--version", cwd=cwd)
    assert "AutoDock Vina" in (out + err), out + err
    out, err = command("chem", "foldseek", "version", cwd=cwd)
    assert (out + err).strip(), "empty foldseek version"
    command(
        "chem", "python", "-c",
        "import meeko, descriptastorus; "
        "from descriptastorus.descriptors import rdDescriptors; "
        "res = rdDescriptors.RDKit2D().process('CC(=O)Oc1ccccc1C(=O)O'); "
        "assert res[0] is True and len(res) > 100",
        cwd=cwd,
    )


def sc_ext_stack(cwd):
    command(
        "sc-ext", "python", "-c",
        "import pyscenic, arboreto, mofapy2, harmony, airr, torch; "
        "x = torch.randn(4, 4) @ torch.randn(4, 4); assert x.shape == (4, 4)",
        cwd=cwd,
    )


def assay_stack(cwd):
    command(
        "assay", "python", "-c",
        "import fcsparser, pymzml, pyms, pandas as pd, trackpy as tp; "
        "df = pd.DataFrame({'x': [1.0, 2.0, 1.1, 2.1], 'y': [1.0, 2.0, 1.0, 2.1], 'frame': [0, 0, 1, 1]}); "
        "linked = tp.link(df, search_range=1.0); assert linked['particle'].nunique() == 2",
        cwd=cwd,
    )


def fixtures(cwd):
    rng = random.Random(7)
    ref = "".join(rng.choices("ACGT", k=420))
    (cwd / "ref.fa").write_text(f">ref\n{ref}\n", encoding="ascii")
    fastq = "".join(f"@read{start}\n{ref[start:start + 80]}\n+\n{'I' * 80}\n" for start in (20, 150))
    (cwd / "reads.fq").write_text(fastq, encoding="ascii")


def main():
    manifest = json.loads((ROOT / "tools.json").read_text(encoding="utf-8"))
    with tempfile.TemporaryDirectory(prefix="bioenv-functional-") as directory:
        cwd = Path(directory)
        if manifest["tier"] == "slim":
            tests = [
                ("Python: Polars, DuckDB, AnnData backed, Office, CJK", "slim",
                 lambda: command("slim", "python", "-c", SLIM_PYTHON, cwd=cwd)),
                ("R: tidyverse, data.table, survival, Arrow, ragg CJK", "slim",
                 lambda: command("slim", "Rscript", "--vanilla", "-e", SLIM_R, cwd=cwd)),
                ("Node.js 22 & Agent OS/CLI tools", "slim", lambda: slim_runtime_tools(cwd)),
                ("Remote compute catalog routing (core/full)", "slim", lambda: slim_remote_routing(cwd)),
            ]
            required = {"slim"}
        else:
            fixtures(cwd)
            tests = [
                ("Python: Scanpy, LIANA, RDKit, CJK plot", "bio", lambda: command("bio", "python", "-c", PYTHON_ANALYSIS, cwd=cwd)),
                ("R: DESeq2, Seurat, fgsea, PNG", "bio", lambda: command("bio", "Rscript", "--vanilla", "-e", R_ANALYSIS, cwd=cwd)),
                ("BWA and samtools", "align", lambda: bwa_and_samtools(cwd)),
                ("fastp", "qc", lambda: qc(cwd)),
                ("BLAST", "seq", lambda: blast(cwd)),
                ("Seurat 4 PCA", "r-legacy", lambda: command("r-legacy", "Rscript", "--vanilla", "-e",
                    "stopifnot(packageVersion('Seurat') < '5.0.0')\n" + SEURAT_PCA, cwd=cwd)),
                ("GATK with Java 17", "gatk", lambda: java_tool(cwd, "gatk", "gatk", "--version", 17)),
                ("snpEff with Java 21", "variant", lambda: java_tool(cwd, "variant", "snpEff", "-version", 21)),
                ("CADD: OpenBabel, Vina, Foldseek, descriptastorus", "chem", lambda: chem_stack(cwd)),
                ("Single-cell ext: pySCENIC, mofapy2, harmony", "sc-ext", lambda: sc_ext_stack(cwd)),
                ("Assay: fcsparser, pymzML, PyMassSpec, trackpy", "assay", lambda: assay_stack(cwd)),
            ]
            required = {"bio", "align", "qc"}
            if manifest["tier"] in {"full", "dl"}:
                required.update({"seq", "r-legacy", "gatk", "variant", "chem", "sc-ext", "assay"})
        failures = 0
        print(f"{'Status':6} {'Environment':12} Test", flush=True)
        for name, env, test in tests:
            if env not in manifest["environments"]:
                state = "FAIL" if env in required else "SKIP"
                print(f"{state:6} {env:12} {name} (environment unavailable)", flush=True)
                failures += int(state == "FAIL")
                continue
            try:
                test()
            except (AssertionError, RuntimeError, OSError, ValueError, KeyError, subprocess.TimeoutExpired) as exc:
                failures += 1
                print(f"FAIL   {env:12} {name}\n  {exc}", flush=True)
            else:
                print(f"PASS   {env:12} {name}", flush=True)
        print(f"Functional result: {failures} failure(s)")
        return int(failures != 0)


if __name__ == "__main__":
    raise SystemExit(main())
