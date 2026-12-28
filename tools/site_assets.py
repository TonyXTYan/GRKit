#!/usr/bin/env python3
"""Put the site's pictures and clips into a built site, and check that none is missing.

They live on the branch assets-only, not on the source branches, which pin one commit of it in assets-only.lock
(site/README.md). The pattern is that of TonyXTYan.github.io.

    python3 -I tools/site_assets.py lock                 print the pinned commit (40 hex digits) or fail
    python3 -I tools/site_assets.py place ASSETS SITE    copy ASSETS/media/ into SITE/media/, never over a file
    python3 -I tools/site_assets.py check SITE           fail if a page of SITE names a file under media/ that it lacks

ASSETS is a checkout of the pinned commit.
"""
import re
import shutil
import sys
from pathlib import Path

LOCK = Path(__file__).resolve().parent.parent / "assets-only.lock"


def lock():
    sha = LOCK.read_text(encoding="ascii").strip()
    if not re.fullmatch(r"[0-9a-f]{40}", sha):
        raise SystemExit(f"{LOCK.name} must hold one full commit id (40 hex digits).")
    print(sha)


def place(assets, site):
    files = sorted(f for f in (Path(assets) / "media").rglob("*") if f.is_file())
    if not files:
        raise SystemExit("The assets checkout has no media/ folder.")
    for f in files:
        dest = Path(site) / f.relative_to(assets)
        if dest.exists():
            raise SystemExit(f"{f.relative_to(assets)} is on the source branch and on assets-only; keep it in one place.")
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(f, dest)
    print(f"Placed {len(files)} files from assets-only.")


def check(site):
    # the page's script names files too, so this reads all of its text and not only its tags
    pages = list(Path(site).glob("*.html")) + [p for name in ("showcase", "library") if (p := Path(site) / name / "index.html").is_file()]
    gone = [(str(p.relative_to(site)), m) for p in sorted(pages) for m in sorted(set(re.findall(r"\bmedia/(?:[\w-]+/)*[\w.-]+", p.read_text(encoding="utf-8"))))
            if not (Path(site) / m).is_file()]
    for page, name in gone:
        print(f"{page} names {name}, which isn't in the pinned assets-only commit.")
    if gone:
        raise SystemExit(1)
    print("Every file the page names under media/ is in place.")


if __name__ == "__main__":
    a = sys.argv[1:]
    todo = {("lock", 1): lock, ("place", 3): place, ("check", 2): check}.get((a[0] if a else "", len(a)))
    if not todo:
        raise SystemExit(__doc__.strip())
    todo(*a[1:])
