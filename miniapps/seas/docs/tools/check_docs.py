#!/usr/bin/env python3
"""Check that the docs under docs/ match the code of the same commit.

    python3 docs/tools/check_docs.py [--repo DIR] [--rev REV] [--range BASE..HEAD]
                                     [--worktree BASE] [--all-at-rev]
                                     [--docs-at PATH] [FILES...]

Code links in a doc are RELATIVE, so the doc and the code it cites are always
read at the same commit (on GitHub too). One form (see docs/README.md):

    [`Symbol` · `file.hpp:LINE`](../../../solver/file.hpp#LLINE)

Docs are read from the working tree (FILES default: every *.md under the
docs folder of this script, templates excluded); code from REV (default: the
working tree's HEAD; with --range, the range's HEAD; with --worktree, the
working tree, uncommitted edits included). With --all-at-rev, docs are read
from REV too (every *.md under --docs-at at REV), so a branch head can be
checked after a `git fetch` without checking it out. Docs outside the repo
(a draft) are placed at --docs-at (default miniapps/seas/docs) to resolve
their links.

Per link:
  L1  the target file exists at REV                                  FAIL
  L2  `Symbol` is on line LINE of that file at REV                    FAIL
  L3  the visible `file:LINE` label matches the target's name and line FAIL
Per doc:
  L4  a relative link without #L (another doc, a figure, an image)
      points at a file that does not exist                            FAIL
  L5  a `name.ext:NNN` code reference outside a link                  FAIL
  L6  a theory doc (front matter `kind: theory`) has a code link      FAIL
  D0  no doc to check (e.g. --all-at-rev on a commit without docs)   FAIL
With --range BASE..HEAD:
  R1  a file cited by a doc changed in the range, and the doc's text
      (front matter excluded) did not                                 FAIL
  R2  a source file under miniapps/seas changed, no doc cites it       INFO
With --worktree BASE: R1 and R2 for the uncommitted change against BASE
(working tree, staged and untracked files included), so the check runs
before a commit is made.
Exit status 1 when any FAIL is printed.
"""
import argparse
import os
import posixpath
import re
import subprocess
import sys

LINK = re.compile(r"\[(?P<text>[^\[\]\n]*)\]\((?P<target>[^)\s#:]+)#L(?P<line>\d+)\)")
TICK = re.compile(r"`([^`]+)`")
LABEL = re.compile(r"^(?P<name>[\w./-]+\.\w+):(?P<line>\d+)$")
ANYLINK = re.compile(r"!?\[[^\[\]\n]*\]\((?P<target>[^)\s]+)\)")
WT = "WORKTREE"
LOOSE = re.compile(r"`[\w./-]+\.(?:hpp|cpp|inl|h|py|sh|sbatch|toml):\d+`")
SRC_EXT = (".hpp", ".cpp", ".inl", ".h", ".py", ".sh", ".sbatch", ".toml")


def git(repo, *args, check=True):
    r = subprocess.run(["git", "-C", repo, *args], capture_output=True, text=True)
    if check and r.returncode != 0:
        raise RuntimeError("git " + " ".join(args) + ": " + r.stderr.strip())
    return r


def show(repo, rev, path, cache={}):
    if rev == WT:
        f = os.path.join(repo, path)
        return open(f).read() if os.path.isfile(f) else None
    if (rev, path) not in cache:
        r = git(repo, "show", f"{rev}:{path}", check=False)
        cache[(rev, path)] = r.stdout if r.returncode == 0 else None
    return cache[(rev, path)]


def exists(repo, rev, path):
    """A file at REV (or in the working tree), read as bytes: figures are binary."""
    if rev == WT:
        return os.path.isfile(os.path.join(repo, path))
    return subprocess.run(["git", "-C", repo, "cat-file", "-e", f"{rev}:{path}"],
                          capture_output=True).returncode == 0


def body(text):
    """Text without the YAML front matter."""
    m = re.match(r"---\n.*?\n---\n", text or "", re.S)
    return (text or "")[m.end():] if m else (text or "")


def symbol_of(text):
    for tok in TICK.findall(text):
        if LABEL.match(tok):
            continue
        tok = tok.split("::")[-1].split("(")[0].strip()
        if re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]*", tok):
            return tok
    return None


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("files", nargs="*")
    ap.add_argument("--repo", default=".")
    ap.add_argument("--rev")
    ap.add_argument("--range", dest="rng")
    ap.add_argument("--worktree", metavar="BASE")
    ap.add_argument("--all-at-rev", action="store_true")
    ap.add_argument("--docs-at", default="miniapps/seas/docs")
    a = ap.parse_args()
    if a.all_at_rev and (a.worktree or a.files):
        ap.error("--all-at-rev reads every doc at REV: no FILES, no --worktree")
    if a.rng and a.worktree:
        ap.error("--range and --worktree are exclusive")
    repo = git(a.repo, "rev-parse", "--show-toplevel").stdout.strip()
    base = head = None
    if a.rng:
        base, head = a.rng.split("..")
    if a.worktree:
        base, head = a.worktree, WT
    rev = WT if a.worktree else (a.rev or head or "HEAD")
    ondisk = {}   # repo path of a doc -> its file on disk (drafts outside the repo too)
    docs_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    files = a.files or sorted(
        os.path.join(d, f) for d, _, fs in os.walk(docs_dir) for f in fs
        if f.endswith(".md") and "_templates" not in d
        and "node_modules" not in d.split(os.sep))   # npm packages of tools/report-pdf
    if a.all_at_rev:
        files = [f for f in git(repo, "ls-tree", "-r", "--name-only", rev, a.docs_at).stdout.split()
                 if f.endswith(".md") and "/_templates/" not in f and "/node_modules/" not in f]
    fails = 0
    cited = {}   # repo path of code -> set of repo paths of docs
    for doc in files:
        absdoc = os.path.join(repo, doc) if a.all_at_rev else os.path.abspath(doc)
        if absdoc.startswith(repo + os.sep):
            doc_rp = os.path.relpath(absdoc, repo)
        else:   # a draft outside the repo: its nearest 'docs' folder sits at --docs-at
            root = absdoc
            while os.path.basename(root) != "docs" and os.path.dirname(root) != root:
                root = os.path.dirname(root)
            if os.path.basename(root) != "docs":
                root = docs_dir
            doc_rp = posixpath.join(a.docs_at, os.path.relpath(absdoc, root))
        text = show(repo, rev, doc_rp) if a.all_at_rev else open(doc).read()
        if not a.all_at_rev:
            ondisk[doc_rp] = absdoc
        is_theory = re.search(r"^kind:\s*theory\s*$", text[:600], re.M) is not None
        prose = re.sub(r"```.*?```", "", text, flags=re.S)          # fenced blocks
        prose = re.sub(r"``.+?``|`[^`\n]*`", "", prose)            # inline code spans
        for m in ([] if "/_templates/" in doc_rp else ANYLINK.finditer(prose)):   # templates hold placeholders
            t = m.group("target")
            if re.match(r"^[a-z]+:", t) or t.startswith("#") or re.search(r"#L\d+$", t):
                continue
            t = t.split("#")[0]
            if a.all_at_rev or not os.path.exists(os.path.normpath(os.path.join(os.path.dirname(absdoc), t))):
                rp = posixpath.normpath(posixpath.join(posixpath.dirname(doc_rp), t))
                if not exists(repo, rev, rp):
                    print(f"FAIL L4 {doc_rp}: link target {t} does not exist")
                    fails += 1
        for m in LINK.finditer(text):
            target, line = m.group("target"), int(m.group("line"))
            if re.match(r"^[a-z]+:", target):
                continue
            path = posixpath.normpath(posixpath.join(posixpath.dirname(doc_rp), target))
            where = f"{doc_rp}: {path}:{line}"
            if is_theory:
                print(f"FAIL L6 {where}: a theory doc has no code links")
                fails += 1
            cited.setdefault(path, set()).add(doc_rp)
            for tok in TICK.findall(m.group("text")):
                lm = LABEL.match(tok)
                if lm and (posixpath.basename(lm.group("name")) != posixpath.basename(path)
                           or int(lm.group("line")) != line):
                    print(f"FAIL L3 {where}: label `{tok}` does not match the target")
                    fails += 1
            src = show(repo, rev, path)
            if src is None:
                print(f"FAIL L1 {where}: no such file at {rev}")
                fails += 1
                continue
            lines = src.split("\n")   # not splitlines(): form feeds in sources are not line breaks
            sym = symbol_of(m.group("text"))
            if sym and not (line <= len(lines) and re.search(r"\b" + re.escape(sym) + r"\b",
                                                             lines[line - 1])):
                hits = [i + 1 for i, l in enumerate(lines)
                        if re.search(r"\b" + re.escape(sym) + r"\b", l)][:6]
                print(f"FAIL L2 {where}: `{sym}` is not on line {line} at {rev} (found at {hits})")
                fails += 1
        stripped = LINK.sub("", text)
        for lm in LOOSE.finditer(stripped):
            print(f"FAIL L5 {doc_rp}: code reference {lm.group(0)} is not a link")
            fails += 1
    def doc_now(d):
        if a.worktree and d in ondisk:
            return open(ondisk[d]).read()
        return show(repo, head, d)
    if a.rng or a.worktree:
        span = a.rng or f"{base}..working tree"
        if a.worktree:
            changed = git(repo, "diff", "--name-only", base).stdout.split()
            changed += git(repo, "ls-files", "--others", "--exclude-standard").stdout.split()
        else:
            changed = git(repo, "diff", "--name-only", base, head).stdout.split()
        for path in changed:
            docs = cited.get(path)
            if docs:
                stale = [d for d in sorted(docs) if body(show(repo, base, d)) == body(doc_now(d))]
                for d in stale:
                    print(f"FAIL R1 {path} changed in {span}; {d} cites it and its text did not change")
                    fails += 1
            elif path.startswith("miniapps/seas/") and path.endswith(SRC_EXT) and "/docs/" not in path:
                print(f"INFO R2 {path} changed in {span}; no doc cites it")
    if not files:
        print(f"FAIL D0 no docs found (at {rev} under {a.docs_at})" if a.all_at_rev else "FAIL D0 no docs given or found")
        fails += 1
    nlinks = sum(len(LINK.findall(show(repo, rev, f) if a.all_at_rev else open(f).read())) for f in files)
    print(f"check_docs: {len(files)} doc(s), {nlinks} code link(s) to {len(cited)} file(s), "
          f"code at {rev}; {fails} FAIL")
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
