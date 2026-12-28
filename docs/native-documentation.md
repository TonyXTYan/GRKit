# Building the native documentation

Canonical repository Markdown is the only authored scientific source. The
shared public Markdown compiler is vendored byte-for-byte at
[upstream commit 35975385](https://github.com/TonyXTYan/TonyXTYan.github.io/tree/35975385c1c12a4c01c2fc4638b1da0c60c6327b/tools/docs-pipeline).
The native adapter uses the *current committed* GRKit Git SHA, not the
compiler's historical preview profile. HTML, native MathML equations, a local
search index, exact copied Markdown and the agent evidence index are generated
from those Git blobs. Do not edit the generated output.

## Local build and review

Install Python 3, Pandoc (the tested version is 3.1.11.1) and the pinned lxml
dependency. Python and compiler versions are recorded in the generated index.
A virtual environment avoids changing system Python.

```sh
python3 -m venv .docs-venv
. .docs-venv/bin/activate
python -m pip install -r tools/docs-pipeline/requirements.txt
labs/tools/build_site.sh /tmp/grkit-review --shared-docs
python3 -I tools/build_docs_shared.py --check-native /tmp/grkit-review
node labs/tests/shared-docs.mjs /tmp/grkit-review
python3 -m http.server -d /tmp/grkit-review
```

To build documentation alone from a clean committed checkout, use
`python3 -I tools/build_docs_shared.py /tmp/grkit-reference/docs`.
The adapter validates a fresh deterministic rebuild before installation and records the compiler and source revisions in a separate provenance record. Use a fresh or empty output directory; existing generated files are not removed.
Standalone documentation delegates lab and showcase links to native routes;
the full opt-in site build supplies and checks these targets. Native labs,
embeds, recorded assets and original layouts retain their existing builders.

Use standard LaTeX math delimiters in Markdown, not code spans for prose
equations. Retain actual code/API identifiers and examples verbatim. Source
identities, explicit assumptions and the distinction between formal proof,
numerical comparison and visual illustration remain authoritative.

The local ordinary build may omit compiled documentation; the Pages and lab
workflow builds explicitly use the canonical documentation flag. The
workflows declare Pandoc and pinned lxml installation, canonical Markdown and
compiler paths, and the native-site gate. No hosted run is needed for a local
candidate review.

See [shared presentation](shared-ui-pilot.md) and the [labs guide](labs.md).

The production Pages and lab-check workflows use the canonical documentation
build and native route gate. The navigation adapter also projects presentation
only (keyboard-scrollable wide MathML and the narrow reading header) via
separate local CSS/JS; its resource digests are recorded in the same delivery
manifest. The original compiler manifest and article bytes remain unchanged.
