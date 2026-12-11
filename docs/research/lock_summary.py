"""Summarize pixi.lock: per env/platform package counts, key versions, download size."""
import yaml, sys, collections
lock = yaml.safe_load(open(sys.argv[1]))
pkgs = {}
for p in lock["packages"]:
    url = p.get("conda") or p.get("pypi")
    pkgs[url] = p
KEY = ["python", "r-base", "numpy", "pandas", "scanpy", "anndata", "r-seurat", "bioconductor-deseq2",
       "bioconductor-clusterprofiler", "samtools", "htslib", "pysam", "openjdk", "gatk4", "snpeff",
       "pytorch", "rdkit", "cnvkit", "quast", "blast", "macs3", "star", "salmon"]
def name_of(url, p):
    if p.get("name"): return p["name"]
    fn = url.rsplit("/", 1)[-1]
    for ext in (".conda", ".tar.bz2"):
        fn = fn.replace(ext, "")
    return fn.rsplit("-", 2)[0]
def ver_of(url, p):
    if p.get("version"): return str(p["version"])
    fn = url.rsplit("/", 1)[-1].replace(".conda", "").replace(".tar.bz2", "")
    return fn.rsplit("-", 2)[1]
for env, ed in lock["environments"].items():
    for plat, lst in ed.get("packages", {}).items():
        n = len(lst); size = 0; keys = {}
        for item in lst:
            url = item.get("conda") or item.get("pypi")
            p = pkgs.get(url, {})
            size += p.get("size", 0) or 0
            nm = name_of(url, p)
            if nm in KEY: keys[nm] = ver_of(url, p)
        print(f"{env:9s} {plat:14s} pkgs={n:4d} dl={size/1e9:5.2f}GB  " + " ".join(f"{k}={v}" for k, v in keys.items()))
