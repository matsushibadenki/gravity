import re
from pathlib import Path
from urllib.parse import unquote


ROOT = Path(__file__).resolve().parents[1]
LOCAL_LINK = re.compile(r"\]\(((?:#|\.{1,2}/|\.github/|docs/|experiments/|[\w./-]+\.md)[^\s)]*)\)")


def markdown_fragments(document):
    headings = re.findall(r"^#{1,6} (.+)$", document, re.MULTILINE)
    automatic = {re.sub(r"[^\w -]", "", text.lower()).replace(" ", "-") for text in headings}
    explicit = set(re.findall(r'<a id="([^"]+)"></a>', document))
    return automatic | explicit


def test_roadmap_local_links():
    files = [
        ROOT / "README.md",
        ROOT / "CONTRIBUTING.md",
        ROOT / "roadmap.md",
        *(ROOT / "docs").rglob("*.md"),
    ]
    anchors = {file: markdown_fragments(file.read_text(encoding="utf-8")) for file in files}
    failures = []
    for file in files:
        for link in LOCAL_LINK.findall(file.read_text(encoding="utf-8")):
            path, _, fragment = unquote(link).partition("#")
            target = (file.parent / path).resolve() if path else file
            if not target.exists() or (fragment and fragment not in anchors.get(target, ())):
                failures.append(f"{file.relative_to(ROOT)} -> {link}")
    assert not failures, "\n".join(failures)
