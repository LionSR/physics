"""Check every paper folder against the APP layout and keep the table in README.md current.
usage: python scripts/check.py [--write]"""
import re
import sys
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parent.parent
FILES = ("AGENTS.md", "CLAUDE.md", "README.md", "LICENSE")
FIELDS = ("protocol", "protocol_version", "title", "authors", "paper_format", "version", "domain")
SECTIONS = ("Paper Summary", "Key Results", "Where to Look", "Reader-Help Operating Mode", "Citation")
TEXT = {".md", ".py", ".cpp", ".tex", ".csv", ".txt", ".yml", ".jl", ".sh"}
PRIVATE = re.compile(r"/Users/\w|/home/\w|/private/")


def check(paper):
    """Return the frontmatter of a paper and the list of problems."""
    bad = [f"missing {f}" for f in FILES if not (paper / f).is_file()]
    bad += [] if (paper / "paper").is_dir() else ["missing paper/"]
    if not re.fullmatch(r"[a-z0-9]+(-[a-z0-9]+)*", paper.name):
        bad.append("folder name is not a lowercase slug")
    if bad:
        return {}, bad
    agents = (paper / "AGENTS.md").read_text(encoding="utf-8")
    match = re.match(r"---\n(.*?)\n---\n", agents, re.S)
    meta = yaml.safe_load(match[1]) if match else {}
    bad += [f"frontmatter lacks {k}" for k in FIELDS if not meta.get(k)]
    if meta.get("protocol") != "agentic-publication-protocol":
        bad.append("wrong protocol")
    if (paper / "CLAUDE.md").read_text(encoding="utf-8").strip() != "@AGENTS.md":
        bad.append("CLAUDE.md must contain only @AGENTS.md")
    bad += [f"AGENTS.md lacks the section {s}" for s in SECTIONS if f"## {s}\n" not in agents]
    look = agents.partition("## Where to Look\n")[2].partition("\n## ")[0]
    bad += [f"AGENTS.md points to missing {p}" for p in re.findall(r"`([^`\s]+)`", look) if not (paper / p).exists()]
    if (paper / "code").is_dir():
        bad += [f"missing {f}" for f in ("environment/README.md", "code/figure-reproduction/README.md") if not (paper / f).is_file()]
    if not list((paper / "paper").glob("*.pdf")):
        bad.append("no PDF in paper/")
    for f in paper.rglob("*"):
        if f.suffix in TEXT and not {".venv", "generated"} & set(f.parts) and PRIVATE.search(f.read_text(encoding="utf-8", errors="replace")):
            bad.append(f"machine path in {f.relative_to(paper)}")
    return meta, bad


def main():
    rows, failed = ["| Paper | Authors | Field | Version | Status |", "|---|---|---|---|---|"], False
    for paper in sorted(p for p in (ROOT / "papers").iterdir() if p.is_dir()):
        meta, bad = check(paper)
        for b in bad:
            print(f"{paper.name}: {b}")
        failed |= bool(bad)
        if meta:
            pdf = "main.pdf" if (paper / "paper/main.pdf").exists() else next((paper / "paper").glob("*.pdf")).name
            names = ", ".join(a["name"] for a in meta.get("authors", []))
            status = "Draft" if str(meta["version"]).startswith("0.") else "Released"
            rows.append(f"| [{meta['title']}](papers/{paper.name}/) ([PDF](papers/{paper.name}/paper/{pdf})) | {names} | {meta['domain']} | {meta['version']} | {status} |")
    readme = ROOT / "README.md"
    old = readme.read_text(encoding="utf-8")
    new = re.sub(r"(<!-- papers:begin -->\n).*?(<!-- papers:end -->)", lambda m: m[1] + "\n".join(rows) + "\n" + m[2], old, flags=re.S)
    if new != old and "--write" in sys.argv:
        readme.write_text(new, encoding="utf-8")
    elif new != old:
        print("README.md: table is out of date, run scripts/check.py --write")
        failed = True
    print("failed" if failed else f"{len(rows) - 2} paper(s) ok")
    return failed


if __name__ == "__main__":
    sys.exit(main())
