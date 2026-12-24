"""Check every paper and reproduction against the APP layout and keep the tables in README.md current.
usage: python scripts/check.py [--write]"""
import hashlib
import re
import sys
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parent.parent
FILES = ("AGENTS.md", "CLAUDE.md", "README.md", "LICENSE")
FIELDS = ("protocol", "protocol_version", "title", "short_title", "authors", "paper_format", "version", "domain")
SECTIONS = ("Paper Summary", "Key Results", "Where to Look", "Reader-Help Operating Mode", "Citation")
TEXT = {".md", ".py", ".cpp", ".tex", ".csv", ".txt", ".yml", ".jl", ".sh"}
PRIVATE = re.compile(r"/Users/\w|/home/\w|/private/")
CODE = re.compile(r"```.*?```|`[^`\n]*`", re.S)
FORMULA = re.compile(r"\$\$.*?\$\$|\$[^$\n]+\$", re.S)
UNSHOWN = re.compile(r"\\[,;:!|{}]|<(?=[A-Za-z])")
REPORT = "paper/report.md"
TABLES = {
    "papers": ("| Paper | Authors | Field | Version | Status |", "|---|---|---|---|---|"),
    "reproductions": ("| Experiment | Comparison | Theories | Version | Status |", "|---|---|---|---|---|"),
}


def check(folder, kind):
    """Return the frontmatter of a paper or reproduction and the list of problems."""
    bad = [f"missing {f}" for f in FILES if not (folder / f).is_file()]
    bad += [] if (folder / "paper").is_dir() else ["missing paper/"]
    if not re.fullmatch(r"[a-z0-9]+(-[a-z0-9]+)*", folder.name):
        bad.append("folder name is not a lowercase slug")
    if bad:
        return {}, bad
    agents = (folder / "AGENTS.md").read_text(encoding="utf-8")
    match = re.match(r"---\n(.*?)\n---\n", agents, re.S)
    meta = yaml.safe_load(match[1]) if match else {}
    bad += [f"frontmatter lacks {k}" for k in FIELDS if not meta.get(k)]
    if meta.get("protocol") != "agentic-publication-protocol":
        bad.append("wrong protocol")
    if (folder / "CLAUDE.md").read_text(encoding="utf-8").strip() != "@AGENTS.md":
        bad.append("CLAUDE.md must contain only @AGENTS.md")
    bad += [f"AGENTS.md lacks the section {s}" for s in SECTIONS if f"## {s}\n" not in agents]
    look = agents.partition("## Where to Look\n")[2].partition("\n## ")[0]
    bad += [f"AGENTS.md points to missing {p}" for p in re.findall(r"`([^`\s]+)`", look) if not (folder / p).exists()]
    if (folder / "code").is_dir():
        bad += [f"missing {f}" for f in ("environment/README.md", "code/figure-reproduction/README.md") if not (folder / f).is_file()]
    if kind == "reproductions":
        bad += check_reproduction(folder, meta)
    elif not list((folder / "paper").glob("*.pdf")):
        bad.append("no PDF in paper/")
    for f in folder.rglob("*"):
        if f.suffix not in TEXT or {".venv", "generated"} & set(f.parts):
            continue
        name, text = f.relative_to(folder), f.read_text(encoding="utf-8", errors="replace")
        if PRIVATE.search(text):
            bad.append(f"machine path in {name}")
        if f.suffix == ".md":
            formulas = " ".join(FORMULA.findall(CODE.sub("", text)))
            bad += [f"GitHub does not show {part!r} in a formula of {name}" for part in sorted(set(UNSHOWN.findall(formulas)))]
    return meta, bad


def check_reproduction(folder, meta):
    """Problems with the additions of reproductions/README.md: experiment, theories, report with its figures, and audit."""
    bad = [f"missing {f}" for f in (REPORT, "data/README.md") if not (folder / f).is_file()]
    experiment = meta.get("experiment") or {}
    if not experiment.get("authors") or not re.fullmatch(r"\d{4}\.\d{4,5}v\d+", str(experiment.get("arxiv"))):
        bad.append("frontmatter needs experiment with authors and an arXiv number with its version")
    if not isinstance(meta.get("theories"), list):
        bad.append("frontmatter needs a list of theories")
    if meta.get("audit") and not ({"date", "by", "digest"} <= set(meta["audit"]) and (folder / "supplementary/audit.md").is_file()):
        bad.append("audit needs date, by, digest and supplementary/audit.md")
    if not bad:
        images = re.findall(r"!\[[^\]]*\]\(([^)]+)\)", (folder / REPORT).read_text(encoding="utf-8"))
        bad += [f"{REPORT} shows missing {i}" for i in images if not (folder / "paper" / i).is_file()]
    return bad


def digest(folder):
    """Digest of the report and the data, which an audit covers."""
    files = sorted(p for part in ("paper", "data") for p in (folder / part).rglob("*") if p.is_file() and p.name != ".DS_Store")
    lines = (f"{hashlib.sha256(p.read_bytes()).hexdigest()} {p.relative_to(folder).as_posix()}\n" for p in files)
    return hashlib.sha256("".join(lines).encode()).hexdigest()[:16]


def audit_status(folder, audit):
    """How far a reproduction has been checked by somebody who did not write it."""
    if not audit:
        return "not audited"
    if audit["digest"] != digest(folder):
        return f"changed since the audit of {audit['date']}"
    return f"audited {audit['date']}"


def row(folder, kind, meta):
    """Line of the table in README.md."""
    path = f"{kind}/{folder.name}"
    status = "Draft" if str(meta["version"]).startswith("0.") else "Released"
    if kind == "papers":
        pdf = "main.pdf" if (folder / "paper/main.pdf").exists() else next((folder / "paper").glob("*.pdf")).name
        names = ", ".join(a["name"] for a in meta["authors"])
        return f"| [{meta['title']}]({path}/) ([PDF]({path}/paper/{pdf})) | {names} | {meta['domain']} | {meta['version']} | {status} |"
    experiment = meta["experiment"]
    status += ", " + audit_status(folder, meta.get("audit"))
    link = f"[{experiment['authors']}](https://arxiv.org/abs/{experiment['arxiv']})"
    return f"| {link} | [{meta['title']}]({path}/) ([report]({path}/{REPORT})) | {'; '.join(meta['theories'])} | {meta['version']} | {status} |"


def main():
    readme = ROOT / "README.md"
    old = new = readme.read_text(encoding="utf-8")
    failed, counts = False, []
    for kind, header in TABLES.items():
        rows = list(header)
        for folder in sorted(p for p in (ROOT / kind).iterdir() if p.is_dir()):
            meta, bad = check(folder, kind)
            for b in bad:
                print(f"{folder.name}: {b}")
            failed |= bool(bad)
            if not bad:
                rows.append(row(folder, kind, meta))
                if kind == "reproductions":
                    print(f"{folder.name}: digest {digest(folder)}, {audit_status(folder, meta.get('audit'))}")
        counts.append(f"{len(rows) - 2} {kind}")
        new = re.sub(rf"(<!-- {kind}:begin -->\n).*?(<!-- {kind}:end -->)", lambda m: m[1] + "\n".join(rows) + "\n" + m[2], new, flags=re.S)
    if new != old and "--write" in sys.argv:
        readme.write_text(new, encoding="utf-8")
    elif new != old:
        print("README.md: a table is out of date, run scripts/check.py --write")
        failed = True
    print("failed" if failed else ", ".join(counts) + " ok")
    return failed


if __name__ == "__main__":
    sys.exit(main())
