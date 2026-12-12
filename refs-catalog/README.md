# bioenv 参考数据维护目录（`refs-catalog/`）

本目录维护面向学术科研与 AI 药研智能体的集中式参考数据库声明清单与自动化管理工具：

- [`catalog.yaml`](catalog.yaml)：按 `tier0`–`tier3` 分级声明全部参考数据集的版本、来源、直连 URL、学术授权属性、适用工具与构建方式。
- [`biomni_datalake_files.txt`](biomni_datalake_files.txt)：从 `snap-stanford/Biomni` 同步的 76 个数据湖文件清单。
- [`../scripts/manage_refs.py`](../scripts/manage_refs.py)：支持分层目录初始化、断点续传多线程下载（`.part` 原子落盘 + `SHA256SUMS`）、自动生成兼容 `bioenv refs --json` 的 `MANIFEST.yaml` 与 `STATUS.md`。

## 常用维护命令

```bash
# 查看全部分级清单
python3 scripts/manage_refs.py list

# 初始化目标 NAS/存储目录并生成说明文档
python3 scripts/manage_refs.py init --root "/path/to/生物信息参考数据库_bioenv_refs"

# 拉取 Tier 0 全部高频基础库（国内建议走代理加速）
python3 scripts/manage_refs.py download \
  --root "/path/to/生物信息参考数据库_bioenv_refs" \
  --tier tier0 --workers 4 --proxy http://127.0.0.1:7897

# 按需拉取 Tier 1 / Tier 2 指定数据集
python3 scripts/manage_refs.py download \
  --root "/path/to/生物信息参考数据库_bioenv_refs" \
  --dataset GATK_hg38_Bundle PopGen_1000G_GRCh38_PLINK2 Biomni_Data_Lake Kraken2_PlusPF_16GB OpenTargets_Platform_Parquet \
  --workers 4 --proxy http://127.0.0.1:7897

# 校验校验和并刷新 MANIFEST.yaml / STATUS.md
python3 scripts/manage_refs.py verify --root "/path/to/生物信息参考数据库_bioenv_refs"
python3 scripts/manage_refs.py gen-manifest --root "/path/to/生物信息参考数据库_bioenv_refs"
```
