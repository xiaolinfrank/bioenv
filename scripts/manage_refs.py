#!/usr/bin/env python3
"""Manage tiered bioinformatics reference datasets (/refs) from refs/catalog.yaml.

Supports:
  - init: create tiered directory tree + READMEs + academic-registration guides
  - list: inspect catalog tiers, datasets, modes, and sources
  - download: resumable parallel downloads (direct, CellTypist, Biomni S3, Open Targets FTP)
  - verify: validate downloaded files and generate/check SHA256SUMS
  - gen-manifest: emit MANIFEST.yaml (bioenv refs compatible) + STATUS.md
"""

from __future__ import annotations

import argparse
import concurrent.futures
import hashlib
import json
import os
import re
import subprocess
import sys
import threading
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import yaml

REPO_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_CATALOG = REPO_ROOT / "refs-catalog" / "catalog.yaml"

EBI_SEMAPHORE = threading.Semaphore(2)
PRINT_LOCK = threading.Lock()


def log(msg: str, log_file: Path | None = None) -> None:
    ts = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    line = f"[{ts}] {msg}"
    with PRINT_LOCK:
        print(line, flush=True)
        if log_file is not None:
            log_file.parent.mkdir(parents=True, exist_ok=True)
            with log_file.open("a", encoding="utf-8") as fh:
                fh.write(line + "\n")


def load_catalog(path: Path) -> dict[str, Any]:
    with path.open("r", encoding="utf-8") as fh:
        data = yaml.safe_load(fh)
    if not isinstance(data, dict) or "datasets" not in data:
        raise SystemExit(f"Invalid catalog YAML: {path}")
    return data


def human_size(num_bytes: int) -> str:
    val = float(num_bytes)
    for unit in ("B", "KB", "MB", "GB", "TB"):
        if val < 1024.0 or unit == "TB":
            return f"{val:.2f} {unit}" if unit != "B" else f"{int(val)} B"
        val /= 1024.0
    return f"{num_bytes} B"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(4 * 1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def curl_fetch_text(url: str, proxy: str | None = None) -> str:
    env = os.environ.copy()
    if proxy:
        env["https_proxy"] = proxy
        env["http_proxy"] = proxy
    cur_url = url
    for _ in range(4):
        cmd = [
            "curl",
            "-fsSL",
            "--http1.1",
            "--connect-timeout",
            "30",
            "--max-time",
            "60",
            "-A",
            "Mozilla/5.0 (bioenv-refs-manager/1.0)",
            cur_url,
        ]
        res = subprocess.run(cmd, env=env, capture_output=True, text=True)
        if res.returncode == 0:
            return res.stdout
        if res.returncode == 35 and cur_url.startswith("https://ftp.ebi.ac.uk/"):
            cur_url = "http://" + cur_url[len("https://"):]
        time.sleep(2)
    raise RuntimeError(f"curl failed fetching {url}: {(res.stderr or '').strip()}")


def curl_download(url: str, dest: Path, proxy: str | None = None, log_file: Path | None = None) -> tuple[bool, str]:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0:
        return True, f"SKIP (exists {human_size(dest.stat().st_size)})"

    part = dest.with_name(dest.name + ".part")
    env = os.environ.copy()
    if proxy:
        env["https_proxy"] = proxy
        env["http_proxy"] = proxy

    host = urllib.parse.urlparse(url).netloc.lower()
    use_ebi_sem = "ebi.ac.uk" in host
    # Avoid curl's internal --retry with -C - (curl truncates .part on internal retry).
    # Instead, retry in Python so every attempt resumes from exact bytes on disk.
    cur_url = url
    max_attempts = 16
    start = time.monotonic()
    last_err = "unknown error"

    if use_ebi_sem:
        EBI_SEMAPHORE.acquire()
    try:
        for attempt in range(1, max_attempts + 1):
            # Drop stale 0-byte .part before starting
            if part.exists() and part.stat().st_size == 0:
                part.unlink(missing_ok=True)
            before_size = part.stat().st_size if part.exists() else 0
            cmd = [
                "curl",
                "-fL",
                "-C",
                "-",
                "--http1.1",
                "--connect-timeout",
                "30",
                "--speed-time",
                "45",
                "--speed-limit",
                "1024",
                "-sS",
                "-A",
                "Mozilla/5.0 (bioenv-refs-manager/1.0)",
                "-o",
                str(part),
                cur_url,
            ]
            res = subprocess.run(cmd, env=env, capture_output=True, text=True)
            if res.returncode == 0 and part.exists() and part.stat().st_size > 0:
                part.replace(dest)
                elapsed = max(time.monotonic() - start, 0.01)
                sz = dest.stat().st_size
                rate = human_size(int(sz / elapsed))
                return True, f"OK ({human_size(sz)} in {elapsed:.1f}s, {rate}/s)"

            stderr_lines = (res.stderr or "").strip().splitlines()
            last_err = stderr_lines[-1] if stderr_lines else f"curl rc={res.returncode}"
            # HTTP 416 often means file is already completely downloaded on disk
            if res.returncode == 33 or "416" in last_err:
                if part.exists() and part.stat().st_size > 0:
                    part.replace(dest)
                    return True, f"OK ({human_size(dest.stat().st_size)}, resumed complete)"
            # macOS LibreSSL intermittently drops TLS to ftp.ebi.ac.uk via HTTP proxy; fallback to plain HTTP for EBI FTP
            if res.returncode == 35 and cur_url.startswith("https://ftp.ebi.ac.uk/"):
                cur_url = "http://" + cur_url[len("https://"):]
            after_size = part.stat().st_size if part.exists() else 0
            # Do not retry hard 404/403 errors
            if any(code in last_err for code in (" 404", " 403", " 401", "error: 404", "error: 403")):
                break
            sleep_s = 2 if after_size > before_size else min(3 * attempt, 20)
            time.sleep(sleep_s)
        return False, f"FAIL ({last_err})"
    finally:
        if use_ebi_sem:
            EBI_SEMAPHORE.release()


def resolve_files_for_dataset(
    ds_id: str,
    ds: dict[str, Any],
    proxy: str | None = None,
    log_file: Path | None = None,
) -> list[tuple[str, str]]:
    mode = ds.get("mode", "direct")
    if mode == "direct":
        return [(f["name"], f["url"]) for f in ds.get("files", [])]

    if mode == "celltypist_index":
        index_url = ds["index_url"]
        text = curl_fetch_text(index_url, proxy=proxy)
        data = json.loads(text)
        items = [("models.json", index_url)]
        for m in data.get("models", []):
            fn = m.get("filename")
            u = m.get("url")
            if fn and u:
                items.append((f"models/{fn}", u))
        return items

    if mode == "biomni_list":
        list_path = REPO_ROOT / ds["file_list"]
        base_url = ds["base_url"].rstrip("/") + "/"
        names = [ln.strip() for ln in list_path.read_text(encoding="utf-8").splitlines() if ln.strip() and not ln.strip().startswith("#")]
        return [(fn, urllib.parse.urljoin(base_url, fn)) for fn in names]

    if mode == "opentargets_ftp":
        base_url = ds["base_url"].rstrip("/") + "/"
        items: list[tuple[str, str]] = []
        for tbl in ds.get("tables", []):
            tbl_url = f"{base_url}{tbl}/"
            try:
                html = curl_fetch_text(tbl_url, proxy=proxy)
            except Exception as exc:
                log(f"WARN {ds_id}/{tbl}: failed to list {tbl_url}: {exc}", log_file)
                continue
            parquets = sorted(set(re.findall(r'href="(part-[^"]+\.parquet)"', html)))
            for pq in parquets:
                items.append((f"{tbl}/{pq}", f"{tbl_url}{pq}"))
        return items

    return []


def write_checksums(ds_dir: Path) -> int:
    entries: list[tuple[str, str]] = []
    for p in sorted(ds_dir.rglob("*")):
        if not p.is_file():
            continue
        if p.name in ("SHA256SUMS", "README.md", "HOW_TO_DOWNLOAD.md", "HOW_TO_BUILD.md", ".DS_Store") or p.name.endswith(".part"):
            continue
        rel = p.relative_to(ds_dir).as_posix()
        entries.append((sha256_file(p), rel))
    if entries:
        out = ds_dir / "SHA256SUMS"
        out.write_text("".join(f"{h}  {rel}\n" for h, rel in entries), encoding="utf-8")
    return len(entries)


def dir_stats(ds_dir: Path) -> tuple[int, int]:
    if not ds_dir.exists():
        return 0, 0
    count = 0
    total_bytes = 0
    for p in ds_dir.rglob("*"):
        if not p.is_file():
            continue
        if p.name in ("SHA256SUMS", "README.md", "HOW_TO_DOWNLOAD.md", "HOW_TO_BUILD.md", ".DS_Store") or p.name.endswith(".part"):
            continue
        count += 1
        total_bytes += p.stat().st_size
    return count, total_bytes


def init_structure(root: Path, catalog: dict[str, Any]) -> None:
    root.mkdir(parents=True, exist_ok=True)
    (root / "_logs").mkdir(exist_ok=True)

    for tier_key, tier in catalog.get("tiers", {}).items():
        tdir = root / tier["dir"]
        tdir.mkdir(parents=True, exist_ok=True)
        tier_lines = [
            f"# {tier['title']}",
            "",
            tier["summary"],
            "",
            "| 数据集 ID | 目录 | 版本 | 模式 | 许可 | 说明 |",
            "| --- | --- | --- | --- | --- | --- |",
        ]
        for ds_id, ds in catalog["datasets"].items():
            if ds.get("tier") != tier_key:
                continue
            ds_dir = root / ds["path"]
            ds_dir.mkdir(parents=True, exist_ok=True)
            rel = Path(ds["path"]).relative_to(tier["dir"]).as_posix()
            tier_lines.append(
                f"| `{ds_id}` | `{rel}/` | {ds.get('version', '')} | `{ds.get('mode', '')}` | {ds.get('license', '')} | {ds.get('notes', '')} |"
            )
        (tdir / "README.md").write_text("\n".join(tier_lines) + "\n", encoding="utf-8")

    # Write helper instructions for local_build, tool_cli, and manual_academic directories
    local_build_dir = root / catalog["datasets"]["GRCh38_GRCm39_Aligner_Indexes"]["path"]
    (local_build_dir / "HOW_TO_BUILD.md").write_text(
        """# 人/鼠 NGS 比对与定量索引本地构建说明

为避免预建索引与容器工具版本失配（尤其是 `STAR 2.7.11b` 与 `salmon 1.10.3/1.12.1`），本目录索引建议在 Linux 计算节点挂载本 NAS 目录后，直接使用 `bioenv:0.3.0-full` 容器从 `tier0_基础高频库/genomes/{GRCh38,GRCm39}/` 原始 FASTA/GTF 构建：

```bash
# 示例：基于已下载的 GENCODE v50 构建 STAR 2.7.11b 索引与 Salmon decoy-aware 索引
docker run --rm --cpus 16 -v /path/to/生物信息参考数据库_bioenv_refs:/refs bioenv:0.3.0-full bash -lc '
  set -euo pipefail
  mkdir -p /refs/tier1_NGS索引与变异基线/genomes/indexes/GRCh38/{star-2.7.11b,salmon-1.10,bwa,bwa-mem2,bowtie2,hisat2}
  # 1. 解压 FASTA/GTF 到临时高速盘（如 /scratch）
  # 2. STAR --runThreadN 16 --runMode genomeGenerate ...
  # 3. bwa index / bwa-mem2 index / bowtie2-build / hisat2-build / salmon index -d decoys.txt ...
'
```
""",
        encoding="utf-8",
    )

    tool_cli_dir = root / catalog["datasets"]["ToolCLI_Metagenome_Annotation"]["path"]
    (tool_cli_dir / "HOW_TO_DOWNLOAD.md").write_text(
        """# 工具自带 CLI 数据库拉取说明（在 `bioenv:0.3.0-full` 联网容器内执行）

以下数据库由对应生信工具内置命令管理，建议在 Linux 计算节点挂载 `/refs` 可写目录后执行：

```bash
# 1. snpEff (GRCh38.p14 / GRCm39)
bioenv run variant snpEff download -dataDir /refs/tier2_药研数据湖与专业组学/tool_cli_dbs/snpeff GRCh38.p14
bioenv run variant snpEff download -dataDir /refs/tier2_药研数据湖与专业组学/tool_cli_dbs/snpeff GRCm39.105

# 2. MetaPhlAn 4 ChocoPhlAn SGB (~25 GB)
bioenv run meta metaphlan --install --bowtie2db /refs/tier2_药研数据湖与专业组学/tool_cli_dbs/metaphlan4

# 3. HUMAnN 3.9/4 (~55 GB)
bioenv run meta humann_databases --download chocophlan full /refs/tier2_药研数据湖与专业组学/tool_cli_dbs/humann
bioenv run meta humann_databases --download uniref uniref90_ec_filtered_diamond /refs/tier2_药研数据湖与专业组学/tool_cli_dbs/humann
bioenv run meta humann_databases --download utility_mapping full /refs/tier2_药研数据湖与专业组学/tool_cli_dbs/humann

# 4. HOMER hg38 / mm39 (~10 GB)
bioenv run epi perl "$(dirname $(bioenv which findMotifsGenome.pl))/../share/homer/configureHomer.pl" -install hg38 mm39
```
""",
        encoding="utf-8",
    )

    acad_dir = root / catalog["datasets"]["Academic_Registration_Vault"]["path"]
    for sub in ("cosmic", "drugbank", "oncokb", "depmap", "dbnsfp_academic"):
        (acad_dir / sub).mkdir(parents=True, exist_ok=True)
    (acad_dir / "HOW_TO_DOWNLOAD.md").write_text(
        """# 免费学术注册类数据库手动入库指南

本目录用于存放**学术免费但需机构邮箱注册登录后下载**的参考数据库。下载后请放入对应子目录，并执行 `python3 scripts/manage_refs.py gen-manifest --root <本NAS根目录>` 刷新 `MANIFEST.yaml`：

| 子目录 | 数据库 | 学术申请入口 | 推荐下载文件 |
| --- | --- | --- | --- |
| `cosmic/` | COSMIC | https://cancer.sanger.ac.uk/cosmic/register | `Cosmic_MutantCensus_v*_GRCh38.tsv.gz`、`Cosmic_CancerGeneCensus_v*_GRCh38.tsv.gz` |
| `drugbank/` | DrugBank | https://go.drugbank.com/releases/latest | Full Database XML (`drugbank_all_full_database.xml.zip`)、Drug Target Sequences |
| `oncokb/` | OncoKB | https://www.oncokb.org/account/register | Cancer Gene List (`cancerGeneList.tsv`)、Actionable Variants |
| `depmap/` | DepMap | https://depmap.org/portal/data_page/ | `CRISPRGeneEffect.csv`、`OmicsExpressionProteinCodingGenesTPMLogp1.csv`、`Model.csv` |
| `dbnsfp_academic/` | dbNSFP (`a` 学术全量版) | https://www.dbnsfp.org/downloads | `dbNSFP4.9a.zip` / `dbNSFP5.*a.zip`（含 CADD/REVEL/PolyPhen-2 全量打分） |
""",
        encoding="utf-8",
    )

    top_readme = root / "README.md"
    top_readme.write_text(
        """# 生物信息通用参考数据库（`bioenv_refs`）

本目录集中存放并分级维护面向学术科研与 AI 药研智能体（`bioenv` 容器）的生物信息常用参考数据集。
配套维护清单与自动化拉取脚本同步维护在代码仓库 [`xiaolinfrank/bioenv`](https://github.com/xiaolinfrank/bioenv) 的 `refs-catalog/catalog.yaml` 与 `scripts/manage_refs.py`。

## 分级目录总览

| 档位目录 | 定位 | 预估体量 | 说明 |
| --- | --- | ---: | --- |
| `tier0_基础高频库/` | 必选高频基线 | ~25–35 GB | 人/鼠 GENCODE v50/vM39 原始序列与注释、MSigDB v2026.2 全量、Reactome/WikiPathways/GO、ENCODE Blacklist/liftOver/JASPAR 2026、CellTypist 61 模型、PanglaoDB、ClinVar/CIViC/AlphaMissense/gnomAD 约束、Swiss-Prot/Pfam/Rfam/STRING v12、ChEMBL 37 SQLite、ClinPGx、AlphaFold v6 人/鼠蛋白组、SILVA 138.2、BUSCO odb12 |
| `tier1_NGS索引与变异基线/` | 原始测序比对与变异基线 | ~170–210 GB | GATK hg38 Bundle（含 Somatic PoN/gnomAD）、1000G GRCh38 PLINK2 面板、hg19/mm10 兼容序列、以及基于 `bioenv:0.3.0-full` 本地构建的 STAR/Salmon/BWA/BWA-MEM2/Bowtie2/HISAT2/Bismark/Chromap 索引 |
| `tier2_药研数据湖与专业组学/` | 靶点发现、AI 评测与专项组学 | ~180–280 GB | Biomni Data Lake（76 文件）、Open Targets Platform（Parquet）、Kraken2 PlusPF-16、UniRef50、T2T-CHM13v2.0、MetaPhlAn 4 / HUMAnN / snpEff / HOMER（工具 CLI 拉取）及学术注册数据库归档位（COSMIC/DrugBank/OncoKB/DepMap/dbNSFP-a） |
| `tier3_TB级全量参考库/` | TB 级广谱比对全库 | 700 GB – 2+ TB | Kraken2 全量 PlusPF（116 GB）、UniRef90、NCBI `core_nt` 与 `ClusteredNR` |

## 挂载与检索方式（对接 `bioenv` 容器）

容器运行时将本目录以**只读方式**挂载到 `/refs:ro`，AI 智能体与用户通过 `bioenv refs --json` 读取顶层 `MANIFEST.yaml` 发现全部可用数据集、版本与绝对路径：

```bash
docker run -d --name bioenv-task --network none --read-only \\
  -v /path/to/生物信息参考数据库_bioenv_refs:/refs:ro \\
  -v "$PWD/workspace:/workspace" bioenv:0.3.0-full
docker exec bioenv-task bioenv refs --json
```

## 维护与更新命令

在 `bioenv` 代码仓库根目录执行（默认自动断点续传并跳过已完整下载的文件）：

```bash
# 查看全部目录与模式
python3 scripts/manage_refs.py list

# 下载 Tier 0 全部直连数据集（国内建议走代理）
python3 scripts/manage_refs.py download --root "<本NAS目录>" --tier tier0 --workers 4 --proxy http://127.0.0.1:7897

# 下载指定单个数据集（如 Biomni_Data_Lake、GATK_hg38_Bundle、Kraken2_PlusPF_16GB）
python3 scripts/manage_refs.py download --root "<本NAS目录>" --dataset Biomni_Data_Lake GATK_hg38_Bundle --proxy http://127.0.0.1:7897

# 校验并刷新 MANIFEST.yaml 与 STATUS.md
python3 scripts/manage_refs.py gen-manifest --root "<本NAS目录>"
```

当前实时的各数据集落盘状态、文件数与已占用容量见同目录 [`STATUS.md`](STATUS.md) 与 [`MANIFEST.yaml`](MANIFEST.yaml)。
""",
        encoding="utf-8",
    )


def gen_manifest(root: Path, catalog: dict[str, Any]) -> None:
    now_iso = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    manifest: dict[str, Any] = {
        "schema_version": 1,
        "usage_scope": catalog.get("usage_scope", "academic"),
        "generated_at": now_iso,
        "datasets": {},
    }
    status_lines = [
        "# 生物信息参考数据库落盘状态（自动生成）",
        "",
        f"> 更新时间：{datetime.now().strftime('%Y-%m-%d %H:%M:%S')} ｜ 根目录：`{root.name}`",
        "",
        "| 档位 | 数据集 ID | 状态 | 文件数 | 已占空间 | 版本 | 相对路径 |",
        "| --- | --- | :---: | ---: | ---: | --- | --- |",
    ]
    total_files = 0
    total_bytes = 0

    for ds_id, ds in catalog["datasets"].items():
        ds_dir = root / ds["path"]
        n_files, n_bytes = dir_stats(ds_dir)
        has_parts = any(ds_dir.rglob("*.part")) if ds_dir.exists() else False
        mode = ds.get("mode", "direct")
        if n_files > 0 and not has_parts:
            status = "READY"
        elif n_files > 0 and has_parts:
            status = "PARTIAL"
        elif mode == "local_build":
            status = "BUILD_PENDING"
        elif mode == "tool_cli":
            status = "CLI_PENDING"
        elif mode == "manual_academic":
            status = "MANUAL_REGISTER"
        else:
            status = "NOT_DOWNLOADED"

        total_files += n_files
        total_bytes += n_bytes
        status_lines.append(
            f"| `{ds.get('tier', '')}` | `{ds_id}` | **{status}** | {n_files} | {human_size(n_bytes)} | {ds.get('version', '')} | `{ds['path']}` |"
        )

        entry: dict[str, Any] = {
            "tier": ds.get("tier", ""),
            "status": status,
            "version": ds.get("version", ""),
            "path": ds["path"],
            "source": ds.get("source", ""),
            "organism": ds.get("organism", ""),
            "license": ds.get("license", ""),
            "tools": ds.get("tools", []),
            "file_count": n_files,
            "size_bytes": n_bytes,
            "size_human": human_size(n_bytes),
        }
        if ds.get("chr_style"):
            entry["chr_style"] = ds["chr_style"]
        if (ds_dir / "SHA256SUMS").exists():
            entry["checksum_file"] = f"{ds['path'].rstrip('/')}/SHA256SUMS"
        manifest["datasets"][ds_id] = entry

    status_lines.extend(
        [
            "",
            f"**合计已落盘**：{total_files} 个文件，共 **{human_size(total_bytes)}**。",
            "",
        ]
    )

    (root / "MANIFEST.yaml").write_text(
        yaml.safe_dump(manifest, sort_keys=False, allow_unicode=True),
        encoding="utf-8",
    )
    (root / "STATUS.md").write_text("\n".join(status_lines), encoding="utf-8")


def cmd_list(catalog: dict[str, Any]) -> int:
    for tier_key, tier in catalog["tiers"].items():
        print(f"\n=== {tier['title']} ({tier['dir']}) ===")
        for ds_id, ds in catalog["datasets"].items():
            if ds.get("tier") != tier_key:
                continue
            print(f"  - {ds_id:30s} [{ds.get('mode', ''):16s}] {ds.get('version', '')}")
    return 0


def cmd_download(args: argparse.Namespace, catalog: dict[str, Any]) -> int:
    root = Path(args.root)
    init_structure(root, catalog)
    log_file = root / "_logs" / f"download_{datetime.now().strftime('%Y%m%d_%H%M%S')}.log"

    selected: list[str] = []
    if args.dataset:
        for d in args.dataset:
            if d not in catalog["datasets"]:
                raise SystemExit(f"Unknown dataset: {d}")
            selected.append(d)
    elif args.tier:
        tiers = set(args.tier)
        for ds_id, ds in catalog["datasets"].items():
            if ds.get("tier") in tiers:
                selected.append(ds_id)
    else:
        raise SystemExit("Specify --tier or --dataset")

    proxy = args.proxy or os.environ.get("https_proxy") or os.environ.get("HTTPS_PROXY")
    log(f"Start download -> root={root}, datasets={selected}, workers={args.workers}, proxy={proxy or 'direct'}", log_file)

    failures: list[str] = []
    for ds_id in selected:
        ds = catalog["datasets"][ds_id]
        mode = ds.get("mode", "direct")
        if mode not in ("direct", "celltypist_index", "biomni_list", "opentargets_ftp"):
            log(f"SKIP {ds_id} (mode={mode}; see folder instructions)", log_file)
            continue

        ds_dir = root / ds["path"]
        ds_dir.mkdir(parents=True, exist_ok=True)
        try:
            file_pairs = resolve_files_for_dataset(ds_id, ds, proxy=proxy, log_file=log_file)
        except Exception as exc:
            log(f"FAIL {ds_id}: could not resolve file list: {exc}", log_file)
            failures.append(f"{ds_id} (resolve)")
            continue

        log(f"Dataset {ds_id}: {len(file_pairs)} file(s) -> {ds['path']}", log_file)
        ds_failed = 0

        def _worker(pair: tuple[str, str]) -> tuple[str, bool, str]:
            rel, url = pair
            ok, detail = curl_download(url, ds_dir / rel, proxy=proxy, log_file=log_file)
            return rel, ok, detail

        with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as ex:
            futs = {ex.submit(_worker, pair): pair for pair in file_pairs}
            for fut in concurrent.futures.as_completed(futs):
                rel, ok, detail = fut.result()
                log(f"  [{ds_id}] {rel}: {detail}", log_file)
                if not ok:
                    ds_failed += 1
                    failures.append(f"{ds_id}/{rel}: {detail}")

        if ds_failed == 0 and not args.no_checksum:
            n_sum = write_checksums(ds_dir)
            log(f"  [{ds_id}] SHA256SUMS written ({n_sum} files)", log_file)

        gen_manifest(root, catalog)

    log(f"Finished download. Failures: {len(failures)}", log_file)
    for f in failures:
        log(f"  FAILURE: {f}", log_file)
    return 1 if failures else 0


def cmd_verify(args: argparse.Namespace, catalog: dict[str, Any]) -> int:
    root = Path(args.root)
    errors = 0
    for ds_id, ds in catalog["datasets"].items():
        ds_dir = root / ds["path"]
        sum_file = ds_dir / "SHA256SUMS"
        if not sum_file.exists():
            continue
        for line in sum_file.read_text(encoding="utf-8").splitlines():
            line = line.strip()
            if not line:
                continue
            expected, rel = line.split(None, 1)
            target = ds_dir / rel.strip()
            if not target.exists():
                print(f"MISSING {ds_id}/{rel}")
                errors += 1
                continue
            actual = sha256_file(target)
            if actual != expected:
                print(f"MISMATCH {ds_id}/{rel}: expected {expected[:12]} got {actual[:12]}")
                errors += 1
    print(f"Verify finished: {errors} error(s)")
    return 1 if errors else 0


def main() -> int:
    parser = argparse.ArgumentParser(description="Manage tiered bioenv reference datasets.")
    parser.add_argument("--catalog", type=Path, default=DEFAULT_CATALOG, help="Path to catalog.yaml")
    sub = parser.add_subparsers(dest="command", required=True)

    sub.add_parser("list", help="List all tiers and datasets")

    p_init = sub.add_parser("init", help="Initialize tiered NAS folder structure and docs")
    p_init.add_argument("--root", required=True, help="Target reference root directory")

    p_dl = sub.add_parser("download", help="Download datasets by tier or ID")
    p_dl.add_argument("--root", required=True, help="Target reference root directory")
    p_dl.add_argument("--tier", nargs="+", choices=["tier0", "tier1", "tier2", "tier3"], help="Tiers to download")
    p_dl.add_argument("--dataset", nargs="+", help="Specific dataset IDs to download")
    p_dl.add_argument("--workers", type=int, default=4, help="Parallel download workers (default: 4)")
    p_dl.add_argument("--proxy", default=None, help="HTTP/HTTPS proxy URL (e.g. http://127.0.0.1:7897)")
    p_dl.add_argument("--no-checksum", action="store_true", help="Skip SHA256SUMS calculation after download")

    p_ver = sub.add_parser("verify", help="Verify SHA256SUMS in target root")
    p_ver.add_argument("--root", required=True, help="Target reference root directory")

    p_man = sub.add_parser("gen-manifest", help="Generate MANIFEST.yaml and STATUS.md")
    p_man.add_argument("--root", required=True, help="Target reference root directory")

    args = parser.parse_args()
    catalog = load_catalog(args.catalog)

    if args.command == "list":
        return cmd_list(catalog)
    if args.command == "init":
        root = Path(args.root)
        init_structure(root, catalog)
        gen_manifest(root, catalog)
        print(f"Initialized {root}")
        return 0
    if args.command == "download":
        return cmd_download(args, catalog)
    if args.command == "verify":
        return cmd_verify(args, catalog)
    if args.command == "gen-manifest":
        root = Path(args.root)
        gen_manifest(root, catalog)
        print(f"Updated {root / 'MANIFEST.yaml'} and {root / 'STATUS.md'}")
        return 0
    return 1


if __name__ == "__main__":
    sys.exit(main())
