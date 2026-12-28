#!/usr/bin/env python3
"""Build GRKit's canonical committed documentation with the vendored compiler.

Usage: python3 -I tools/build_docs_shared.py OUT/docs
       python3 -I tools/build_docs_shared.py --check-native OUT
"""
from pathlib import Path
import argparse
import json
import os
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent.parent
COMPILER = ROOT / "tools" / "docs-pipeline"
sys.path.insert(0, str(COMPILER))
from pipeline import build, get_profile, BuildError
from validate import validate

KIT = "GRKit"
COMPILER_REVISION = "35975385c1c12a4c01c2fc4638b1da0c60c6327b"


def git(*args):
    return subprocess.check_output(["git", "-C", str(ROOT), *args], text=True,
         env={**os.environ, "GIT_NO_REPLACE_OBJECTS": "1", "GIT_NO_LAZY_FETCH": "1", "GIT_TERMINAL_PROMPT": "0"}).strip()


def config():
    if git("status", "--porcelain", "--untracked-files=no"):
        raise BuildError("Commit tracked changes before building canonical documentation")
    rev = git("rev-parse", "HEAD^{commit}")
    cfg = json.loads((COMPILER / "profiles.json").read_text(encoding="utf-8"))
    profile = cfg["profiles"][KIT]
    profile.update(revision=rev, branch_context="native committed source", native_guide_routes=True)
    profile["pages"].update({
        "docs/shared-ui-pilot.md": "docs/reference/site-build-shared-ui.html",
        "docs/native-documentation.md": "docs/reference/site-build-native-docs.html",
    })
    get_profile(KIT, cfg)
    return cfg


def compiler_provenance(cfg):
    return dict(schema_version=1, compiler_repository="TonyXTYan/TonyXTYan.github.io",
                compiler_revision=COMPILER_REVISION, source_revision=cfg["profiles"][KIT]["revision"], kit=KIT)


def native_check(site):
    site = site.resolve()
    manifest = json.loads((site / "docs/agent-index.json").read_text(encoding="utf-8"))
    cfg = config()
    expected = cfg["profiles"][KIT]
    if json.loads((site / "docs/compiler-provenance.json").read_text(encoding="utf-8")) != compiler_provenance(cfg):
        raise BuildError("Compiler provenance mismatch")
    if manifest["revision"] != expected["revision"] or manifest["kit"] != KIT or manifest["preview_native_links"] or manifest["prefix"] != expected["published_prefix"]:
        raise BuildError("Documentation does not describe this native committed source")
    permitted = set(expected["native_link_targets"])
    for dep in manifest["native_dependencies"]:
        route = dep["route"]
        target = (site / route).resolve()
        if route not in permitted or not target.is_relative_to(site) or not target.is_file():
            raise BuildError("Missing or unapproved native dependency: " + route)
    print(f"Native documentation delegates {len(manifest['native_dependencies'])} existing routes; all present.")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("out", nargs="?", type=Path)
    ap.add_argument("--check-native", type=Path)
    args = ap.parse_args()
    if (args.out is None) == (args.check_native is None):
        ap.error("supply OUT/docs or --check-native OUT")
    if args.check_native:
        native_check(args.check_native)
        return
    out = args.out.resolve()
    if out.name != "docs" or out == ROOT / "docs":
        raise BuildError("Use a separate generated OUT/docs directory, never canonical source docs/")
    if out.exists() and (not out.is_dir() or any(out.iterdir())):
        raise BuildError("Documentation output must be empty; existing native or generated files are not replaced")
    cfg = config()
    with tempfile.TemporaryDirectory(prefix="grkit-docs-") as tmp:
        stage = Path(tmp) / "site"
        build(KIT, ROOT, stage, cfg)
        validate(KIT, ROOT, stage, cfg)
        # Compiler validation covers its own deterministic inventory. Add
        # separate adapter provenance after validation; never mutate its schema.
        (stage / "docs/compiler-provenance.json").write_text(
            json.dumps(compiler_provenance(cfg), sort_keys=True, indent=2) + "\n", encoding="utf-8")
        out.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(prefix=".docs-install-", dir=out.parent) as install:
            candidate = Path(install) / "docs"
            shutil.copytree(stage / "docs", candidate)
            candidate.rename(out)
    print(f"Canonical documentation written to {out} using shared compiler {COMPILER_REVISION[:8]}.")


if __name__ == "__main__":
    try:
        main()
    except (BuildError, AssertionError, OSError, subprocess.CalledProcessError) as exc:
        sys.exit("Documentation build refused: " + str(exc))
