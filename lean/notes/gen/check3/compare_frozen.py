#!/usr/bin/env python3
"""Compare the non-private declarations of lean/RKGen/*.lean with the frozen versions of commit 2317ef43 (round 3; copied from check2/compare_frozen.py, default commit changed).

Independent check of RKGen round 3, item 1.  Usage (from the repository root or anywhere):

    python3 compare_frozen.py [COMMIT]

For every file of lean/RKGen (and lean/RKGen.lean) in the commit, the file is split into top-level commands.  For each
non-private declaration (theorem, lemma, def, abbrev, structure, instance, inductive, class, opaque) the "frozen text" is

* theorem / lemma / instance: the text from the keyword to the first `:=` (or `|` alternative / `where`) at bracket
  depth 0, i.e. the statement;
* def / abbrev / structure / inductive / class / opaque: the whole command (definitions are frozen with their bodies).

Docstrings are compared separately.  Context commands (variable, open, namespace, section, end, set_option, attribute,
universe, omit, include) are compared as sequences per file, since a changed `variable` line can change a statement
whose text is unchanged.  Whitespace is normalized.  Declarations are keyed by full name (namespace prefix + name).

Output: for each file, the changed statements (old and new text), removed declarations, new public declarations, and
changed docstrings and context commands.
"""
import re
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[4]
COMMIT = sys.argv[1] if len(sys.argv) > 1 else "2317ef43"

DECL_KW = r"(theorem|lemma|def|abbrev|structure|instance|inductive|class|opaque|axiom|example)"
DECL_RE = re.compile(r"^(?:@\[[^\]]*\]\s*)?((?:(?:private|protected|noncomputable|partial|nonrec|unsafe)\s+)*)"
                     + DECL_KW + r"\b\s*([^\s:({\[]*)")
CTX_RE = re.compile(r"^(variable|open|namespace|section|end|noncomputable section|set_option|attribute|universe|"
                    r"omit|include|local|scoped|notation|macro|syntax|mutual)\b")
TOP_RE = re.compile(r"^(/--|/-!|/-|@\[|" + DECL_KW + r"\b|(private|protected|noncomputable|partial)\s|"
                    r"variable\b|open\b|namespace\b|section\b|end\b|set_option\b|attribute\b|universe\b|omit\b|"
                    r"include\b|import\b|mutual\b|#)")


def git_show(path):
    r = subprocess.run(["git", "-C", str(REPO), "show", f"{COMMIT}:{path}"], capture_output=True, text=True)
    return r.stdout if r.returncode == 0 else None


def strip_comments_line(s):
    return re.sub(r"--.*$", "", s)


def split_commands(text):
    """Return a list of (kind, text, docstring) top-level commands."""
    lines = text.split("\n")
    cmds = []
    i = 0
    pending_doc = None
    while i < len(lines):
        ln = lines[i]
        if ln.startswith("/--") or ln.startswith("/-!") or ln.startswith("/-"):
            # block comment / docstring: read to the matching -/ (no nesting assumed beyond depth counting)
            depth = 0
            buf = []
            j = i
            while j < len(lines):
                buf.append(lines[j])
                depth += lines[j].count("/-") - lines[j].count("-/")
                if depth <= 0:
                    break
                j += 1
            doc = "\n".join(buf)
            # a docstring may be followed on the same line by a declaration: not used in these files
            if ln.startswith("/--"):
                pending_doc = doc
            i = j + 1
            continue
        if ln.strip() == "" or ln.startswith("--"):
            i += 1
            continue
        if TOP_RE.match(ln) or CTX_RE.match(ln):
            j = i + 1
            while j < len(lines) and not (TOP_RE.match(lines[j]) and not lines[j].startswith(" ")):
                j += 1
            body = "\n".join(lines[i:j])
            cmds.append((ln, body, pending_doc))
            pending_doc = None
            i = j
            continue
        # continuation line outside any command (should not happen)
        cmds.append(("?", ln, None))
        i += 1
    return cmds


def statement_part(body):
    """Text up to the first `:=`, top-level `|` alternative line, or ` where` at bracket depth 0."""
    depth = 0
    out = []
    k = 0
    s = "\n".join(strip_comments_line(x) for x in body.split("\n"))
    while k < len(s):
        ch = s[k]
        if ch in "([{⟨":
            depth += 1
        elif ch in ")]}⟩":
            depth -= 1
        if depth == 0:
            if s.startswith(":=", k):
                break
            if ch == "\n" and re.match(r"\n\s*\|", s[k:]):
                break
            if re.match(r"\swhere\b", s[k:]):
                break
        out.append(ch)
        k += 1
    return " ".join("".join(out).split())


def norm(s):
    return " ".join("\n".join(strip_comments_line(x) for x in s.split("\n")).split())


def analyze(text):
    decls = {}
    ctx = []
    ns = []
    for head, body, doc in split_commands(text):
        m = DECL_RE.match(head)
        if m:
            mods, kw, name = m.group(1), m.group(2), m.group(3)
            if kw == "example":
                continue
            full = ".".join(ns + [name]) if name else f"<anon {kw}>"
            private = "private" in mods
            if kw in ("theorem", "lemma", "instance"):
                frozen = statement_part(body)
            else:
                frozen = norm(body)
            decls[full] = dict(kind=kw, private=private, frozen=frozen, doc=norm(doc) if doc else None)
            continue
        c = CTX_RE.match(head)
        if c:
            w = head.split()
            if w[0] == "namespace":
                ns.append(w[1])
            elif w[0] == "end" and len(w) > 1 and ns and ns[-1] == w[1]:
                ns.pop()
            ctx.append(norm(body))
    return decls, ctx


def main():
    files = sorted(set(
        subprocess.run(["git", "-C", str(REPO), "ls-tree", "-r", "--name-only", COMMIT, "lean/RKGen/"],
                       capture_output=True, text=True, check=True).stdout.split()
    ) | {str(p.relative_to(REPO)) for p in (REPO / "lean/RKGen").rglob("*.lean")} | {"lean/RKGen.lean"})
    total_changed = 0
    for f in files:
        old = git_show(f)
        newp = REPO / f
        new = newp.read_text() if newp.exists() else None
        print(f"=== {f}: " + ("new file" if old is None else "removed" if new is None
                                 else "unchanged" if old == new else "modified"))
        if old is None or new is None or old == new:
            if old is None and new is not None:
                d, _ = analyze(new)
                pub = [k for k, v in d.items() if not v["private"]]
                print(f"  new file: {len(pub)} public, {len(d) - len(pub)} private declarations")
                for k in pub:
                    print(f"    + {d[k]['kind']} {k}")
            continue
        od, oc = analyze(old)
        nd, nc = analyze(new)
        for k, v in od.items():
            if v["private"]:
                continue
            if k not in nd:
                print(f"  REMOVED {v['kind']} {k}")
                total_changed += 1
                continue
            w = nd[k]
            if w["private"]:
                print(f"  NOW PRIVATE {k}")
                total_changed += 1
            if w["kind"] != v["kind"] or w["frozen"] != v["frozen"]:
                total_changed += 1
                print(f"  CHANGED {v['kind']} {k}\n    old: {v['frozen']}\n    new: {w['frozen']}")
            if w["doc"] != v["doc"]:
                print(f"  docstring changed: {k}\n    old: {v['doc']}\n    new: {w['doc']}")
        added = [k for k in nd if k not in od and not nd[k]["private"]]
        kinds = {}
        for k in added:
            kinds.setdefault(nd[k]["kind"], []).append(k)
        for kd, ks in kinds.items():
            print(f"  new public {kd} ({len(ks)}): " + ", ".join(ks))
        if oc != nc:
            import difflib
            print("  context commands differ:")
            for ln in difflib.unified_diff(oc, nc, lineterm="", n=0):
                if not ln.startswith(("---", "+++", "@@")):
                    print("    " + ln)
    print(f"\nchanged/removed frozen declarations: {total_changed}")


if __name__ == "__main__":
    main()
