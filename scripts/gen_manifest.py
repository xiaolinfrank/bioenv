#!/usr/bin/env python3
"""Generate the machine-readable and Markdown bioenv tool catalogs."""

import argparse
from collections import defaultdict
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import platform
import re
import shlex
import tomllib
from urllib.parse import unquote, urlsplit

import yaml

from gen_wrappers import ROOT, TIERS, binary_name, load_tools, shadows_bio, wants_wrapper


PLATFORMS = {"x86_64": "linux-64", "amd64": "linux-64",
             "arm64": "linux-aarch64", "aarch64": "linux-aarch64"}
KEY_PACKAGES = ("python", "r-base", "nodejs", "bioconductor-biocversion", "r-seurat", "openjdk", "pytorch")


def normalize(name):
    return re.sub(r"[-_.]+", "-", name).lower()


def package_name_version(kind, url, metadata):
    if "name" in metadata and "version" in metadata:
        return metadata["name"], str(metadata["version"])
    filename = unquote(urlsplit(url).path.rsplit("/", 1)[-1])
    for suffix in (".conda", ".tar.bz2", ".whl", ".tar.gz", ".zip"):
        if filename.endswith(suffix):
            stem = filename.removesuffix(suffix)
            break
    else:
        raise ValueError(f"Unknown package archive: {url}")
    if kind == "conda":
        name, version, _build = stem.rsplit("-", 2)
        return name, version
    if suffix == ".whl":
        return tuple(stem.split("-", 2)[:2])
    return tuple(stem.rsplit("-", 1))


def package_index(lock, platform_name, active):
    metadata = {}
    for entry in lock["packages"]:
        kind = "conda" if "conda" in entry else "pypi"
        metadata[kind, entry[kind]] = entry
    result = {}
    for env in active:
        packages = lock["environments"][env]["packages"][platform_name]
        resolved = {}
        for entry in packages:
            (kind, url), = entry.items()
            name, version = package_name_version(kind, url, metadata[kind, url])
            resolved[normalize(name)] = version
        result[env] = (len(packages), resolved)
    return result


def markdown(manifest):
    if manifest["tier"] == "slim":
        hint = (
            "`bioenv info --json` 查看本机运行时版本。`bioenv list` 查本地轻量工具，"
            "`bioenv list --remote` 查可投送的 `core`/`full` 计算层工具。"
            "`bioenv which STAR` 可直接定位远端所属层级与环境。`bioenv refs` 查看 `/refs` 参考数据。"
        )
    else:
        hint = (
            "`bioenv info --json` 查看环境版本。`bioenv list --domain qc` 按领域查命令。"
            "`bioenv which bwa` 查看入口。`bioenv run align -- bwa` 指定环境。"
            "`bioenv refs` 查看本地参考数据。`bioenv doctor` 检查运行配置。"
        )
    lines = [
        "# bioenv 工具目录", "",
        f"`{manifest['bioenv_version']}` · `{manifest['tier']}` · `{manifest['platform']}` · "
        f"锁文件 `{manifest['lock_sha256']}`", "",
        hint, "",
        "## 环境", "", "| 环境 | 角色 | 用途 | 关键版本 |", "| --- | --- | --- | --- |",
    ]
    for env, data in manifest["environments"].items():
        versions = ", ".join(f"{name} {version}" for name, version in data["key_versions"].items())
        lines.append(f"| `{env}` | {data['role']} | {data['summary']} | {versions or '—'} |")
    domains = defaultdict(list)
    for tool in manifest["cli_tools"]:
        domains[tool["domain"]].append(tool)
    lines += ["", "## 命令"]
    for domain, tools in sorted(domains.items()):
        lines += ["", f"### {domain}", "", "| 调用 | 环境 | 用途 | 示例 |", "| --- | --- | --- | --- |"]
        for tool in tools:
            example = tool["example"].replace("|", r"\|")
            lines.append(f"| `{tool['invocation']}` | `{tool['env']}` | {tool['description']} | `{example}` |")
    for title, key in (("Python 包", "python_packages"), ("R 包", "r_packages")):
        lines += ["", f"## {title}", ""]
        for env, packages in manifest[key].items():
            versions = ", ".join(f"`{name}` {version}" for name, version in packages.items())
            lines.append(f"- `{env}` · {versions}")
    return "\n".join(lines) + "\n"


def build_remote_catalog(tools, lock, platform_name, version, digest):
    """Build a static catalog of core/full compute environments for slim runtime routing."""
    compute_envs = tools["tiers"]["full"]
    core_envs = set(tools["tiers"]["core"])
    index = package_index(lock, platform_name, compute_envs)
    remote = {
        "schema_version": tools["schema_version"],
        "bioenv_version": version,
        "platform": platform_name,
        "lock_sha256": digest[:12],
        "compute_tiers": ["core", "full"],
        "environments": {},
        "cli_tools": [],
        "python_packages": {},
        "r_packages": {},
    }
    for env in compute_envs:
        count, packages = index[env]
        data = tools["environments"][env]
        remote["environments"][env] = {
            "tier": "core" if env in core_envs else "full",
            "role": data["role"],
            "summary": data["summary"],
            "package_count": count,
            "key_versions": {key: packages[normalize(key)] for key in KEY_PACKAGES if normalize(key) in packages},
        }
    for tool in tools["cli_tools"]:
        env, name = tool["env"], tool["name"]
        if env not in index:
            continue
        binary = binary_name(tool, Path("/nonexistent"), dry_run=True)
        invocation = name if (env == "bio" or wants_wrapper(tool)) else shlex.join(["bioenv", "run", env, binary])
        package = tool.get("package", name)
        remote["cli_tools"].append({
            "name": name,
            "env": env,
            "tier": "core" if env in core_envs else "full",
            "domain": tool["domain"],
            "description": tool["description"],
            "example": tool["example"],
            "binary": binary,
            "package": package,
            "resolved_package_version": index[env][1][normalize(package)],
            "invocation": invocation,
        })
    for key in ("python_packages", "r_packages"):
        for env, names in tools[key].items():
            if env in index:
                remote[key][env] = {
                    "tier": "core" if env in core_envs else "full",
                    "packages": {name: index[env][1][normalize(package)] for name, package in names.items()},
                }
    return remote


def generate(args):
    tools = load_tools(args.tools)
    lock_data = args.lock.read_bytes()
    digest = hashlib.sha256(lock_data).hexdigest()
    active = tools["tiers"][args.tier]
    lock = yaml.safe_load(lock_data)
    # Pixi v7 also records its implicit, featureless default environment.
    if lock["environments"].keys() - {"default"} != tools["environments"].keys():
        raise ValueError("Environment names differ between tools.yaml and pixi.lock")
    index = package_index(lock, args.platform, active)
    version = args.version
    if not version:
        pixi = tomllib.loads(args.lock.with_name("pixi.toml").read_text(encoding="utf-8"))
        version = pixi["workspace"]["version"]
    root = args.bioenv_root.resolve()
    envs_dir = root / ".pixi" / "envs"
    result = {
        "schema_version": tools["schema_version"], "bioenv_version": version,
        "tier": args.tier, "platform": args.platform, "lock_sha256": digest[:12],
        "lock_sha256_full": digest, "generated_at": datetime.now(timezone.utc).isoformat(),
        "environments": {}, "cli_tools": [], "python_packages": {}, "r_packages": {},
    }
    for env in active:
        count, packages = index[env]
        data = tools["environments"][env]
        result["environments"][env] = {
            "role": data["role"], "summary": data["summary"], "package_count": count,
            "key_versions": {key: packages[normalize(key)] for key in KEY_PACKAGES if normalize(key) in packages},
        }
    for tool in tools["cli_tools"]:
        env, name = tool["env"], tool["name"]
        if env not in index:
            continue
        prefix = envs_dir / env
        binary = binary_name(tool, prefix, dry_run=not prefix.is_dir())
        collision = wants_wrapper(tool) and shadows_bio(tool, envs_dir)
        if env in {"bio", "slim"} or (wants_wrapper(tool) and not collision):
            invocation, mode = name, "direct"
        elif collision and tool.get("override", False):
            invocation, mode = str(root / "bin" / name), "wrapper"
        else:
            invocation, mode = shlex.join(["bioenv", "run", env, binary]), "run"
        entry = {key: tool[key] for key in ("name", "env", "domain", "description", "example", "version_cmd")}
        package = tool.get("package", name)
        entry.update(binary=binary, package=package, resolved_package_version=index[env][1][normalize(package)],
                     invocation=invocation, invocation_mode=mode, ok_codes=tool.get("ok_codes", [0]))
        result["cli_tools"].append(entry)
    for key in ("python_packages", "r_packages"):
        for env, names in tools[key].items():
            if env in index:
                result[key][env] = {name: index[env][1][normalize(package)] for name, package in names.items()}

    root.mkdir(parents=True, exist_ok=True)
    (root / "tools.json").write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    (root / "TOOLS.md").write_text(markdown(result), encoding="utf-8")
    if args.tier == "slim":
        remote = build_remote_catalog(tools, lock, args.platform, version, digest)
        (root / "remote-catalog.json").write_text(json.dumps(remote, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        print(f"{args.tier}/{args.platform}: generated tools.json, TOOLS.md ({len(result['cli_tools'])} CLI) and remote-catalog.json ({len(remote['cli_tools'])} compute CLI)")
    else:
        print(f"{args.tier}/{args.platform}: generated tools.json and TOOLS.md ({len(result['cli_tools'])} CLI entries)")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tools", type=Path, default=ROOT / "tools.yaml")
    parser.add_argument("--lock", type=Path, default=ROOT / "pixi.lock")
    parser.add_argument("--tier", choices=TIERS, default="core")
    parser.add_argument("--platform", choices=sorted(set(PLATFORMS.values())), default=PLATFORMS.get(platform.machine().lower()))
    parser.add_argument("--bioenv-root", type=Path, default=ROOT)
    parser.add_argument("--version", default=os.environ.get("BIOENV_VERSION"))
    args = parser.parse_args()
    if not args.platform:
        parser.error("Unknown architecture; supply --platform explicitly")
    try:
        generate(args)
    except (KeyError, ValueError, OSError, yaml.YAMLError) as exc:
        parser.exit(1, f"gen_manifest: {exc}\n")


if __name__ == "__main__":
    main()
