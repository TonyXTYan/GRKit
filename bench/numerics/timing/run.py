#!/usr/bin/env python3
"""Time the kits' old code against the new, job by job.

    python3 run.py SRKIT_OLD GRKIT_OLD SRKIT_NEW GRKIT_NEW

Each argument is a checkout (GRKit's with its `srkit` submodule). Builds the same two programs against each, runs old and new
in turn five times on one thread, and writes the best of each to ../results/timing.csv, in nanoseconds. `spread` is how far
the slowest of the five was above the best. Run it on a machine that does nothing else.
"""
import csv
import os
import pathlib
import subprocess
import sys
import tempfile

HERE = pathlib.Path(__file__).resolve().parent
ROUNDS = 5
CRATES = {"srkit": ["srkit-core", "srkit-gravity"],
          "grkit": ["grkit-metric", "grkit-prec", "grkit-render", "grkit-schwarzschild"]}


def build(kit, version, checkout, out):
    out.mkdir()
    deps = "".join(f'{c} = {{ path = "{pathlib.Path(checkout).resolve()}/crates/{c}" }}\n' for c in CRATES[kit])
    (out / "Cargo.toml").write_text(f"""[package]
name = "timing"
version = "0.0.0"
edition = "2021"
[features]
new = []
[[bin]]
name = "timing"
path = "{HERE}/{kit}.rs"
[dependencies]
libm = "=0.2.15"
{deps}[profile.release]
codegen-units = 1
[workspace]
""")
    subprocess.run(["cargo", "build", "--release", "-q"] + (["--features", "new"] if (kit, version) == ("srkit", "new") else []),
                   cwd=out, check=True)
    return out / "target" / "release" / "timing"


def main():
    if len(sys.argv) != 5:
        sys.exit(__doc__)
    paths = dict(zip([("srkit", "old"), ("grkit", "old"), ("srkit", "new"), ("grkit", "new")], sys.argv[1:]))
    times = {}
    with tempfile.TemporaryDirectory() as tmp:
        exe = {k: build(*k, p, pathlib.Path(tmp) / "-".join(k)) for k, p in paths.items()}
        for _ in range(ROUNDS):
            for k in paths:
                text = subprocess.run([exe[k]], env={**os.environ, "RAYON_NUM_THREADS": "1"}, check=True,
                                      capture_output=True, text=True).stdout
                for line in text.splitlines():
                    job, ns = line.split("\t")
                    times.setdefault((k[0], job), {}).setdefault(k[1], []).append(float(ns))
    with open(HERE.parent / "results" / "timing.csv", "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["kit", "job", "old_ns", "new_ns", "old_over_new", "old_spread", "new_spread"])
        for (kit, job), t in times.items():
            old, new = t.get("old"), t["new"]
            spread = lambda x: f"{max(x) / min(x) - 1:.3f}" if x else ""
            w.writerow([kit, job, min(old) if old else "", min(new), f"{min(old) / min(new):.2f}" if old else "",
                        spread(old), spread(new)])


if __name__ == "__main__":
    main()
