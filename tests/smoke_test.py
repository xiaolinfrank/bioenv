#!/usr/bin/env python3
"""Check every catalogued CLI and key Python/R package inside a bioenv image."""

import json
import os
from pathlib import Path
import shlex
import subprocess
import tempfile


ROOT = Path(os.environ.get("BIOENV_ROOT", "/opt/bioenv"))
BIOENV = str(ROOT / "bin" / "bioenv")


def run_checks(manifest, cwd):
    failures = 0
    runtime_env = {**os.environ, "NXF_OFFLINE": "true", "NXF_DISABLE_CHECK_LATEST": "true"}

    def check(name, command, ok_codes=(0,)):
        nonlocal failures
        try:
            result = subprocess.run(command, cwd=cwd, env=runtime_env, capture_output=True, text=True,
                                    errors="replace", stdin=subprocess.DEVNULL, timeout=240)
        except (OSError, subprocess.TimeoutExpired) as exc:
            failures += 1
            print(f"FAIL  {name}: {exc}", flush=True)
            return
        if result.returncode in ok_codes:
            print(f"PASS  {name}", flush=True)
        else:
            failures += 1
            print(f"FAIL  {name}: exit {result.returncode}, expected {list(ok_codes)}", flush=True)
            print((result.stdout + result.stderr)[-4000:])

    if manifest["tier"] == "slim":
        bioenv_probes = (
            ["info", "--json"], ["envs", "--json"],
            ["list", "--domain", "runtime", "--json"],
            ["list", "--remote", "--domain", "qc", "--json"],
            ["which", "node"], ["which", "STAR"], ["which", "vina"], ["which", "DESeq2"],
            ["refs", "--json"], ["doctor"],
        )
    else:
        bioenv_probes = (
            ["info", "--json"], ["envs", "--json"],
            ["list", "--domain", "qc", "--json"],
            ["which", "fastp"], ["refs", "--json"], ["doctor"],
        )
    for command in bioenv_probes:
        check("bioenv " + " ".join(command), [BIOENV, *command])

    for tool in manifest["cli_tools"]:
        name, env, mode = tool["name"], tool["env"], tool["invocation_mode"]
        probe = tool["version_cmd"]
        if mode == "wrapper" or (mode == "run" and name != tool["binary"]):
            first, _, remainder = probe.partition(" ")
            if first == name:
                binary = tool["invocation"] if mode == "wrapper" else tool["binary"]
                probe = shlex.quote(binary) + " " + remainder
        command = ["bash", "-c", probe]
        if mode == "run" or env in {"bio", "slim"}:
            command = [BIOENV, "run", env, "--", *command]
        check(f"CLI {env}/{name}", command, tool["ok_codes"])

    for env, packages in manifest["python_packages"].items():
        code = "import importlib\n" + "\n".join(f"importlib.import_module({name!r})" for name in packages)
        check(f"Python imports {env} ({', '.join(packages)})", [BIOENV, "run", env, "python", "-c", code])
    for env, packages in manifest["r_packages"].items():
        code = "; ".join(f"library({json.dumps(name)}, character.only=TRUE)" for name in packages)
        check(f"R libraries {env} ({', '.join(packages)})", [BIOENV, "run", env, "Rscript", "--vanilla", "-e", code])

    print(f"Smoke result: {failures} failure(s)")
    return int(failures != 0)


def main():
    manifest = json.loads((ROOT / "tools.json").read_text(encoding="utf-8"))
    with tempfile.TemporaryDirectory(prefix="bioenv-smoke-") as cwd:
        return run_checks(manifest, cwd)


if __name__ == "__main__":
    raise SystemExit(main())
