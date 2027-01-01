#!/usr/bin/env python3
"""Audit exception usage in the mfem-mgis library.

The library follows a dual-mode convention: functions taking an execution
context (`Context&`) report errors through it and do not throw exceptions,
while exceptions are only allowed in constructors and in functions taking an
`attributes::Throwing` (or `attributes::MayThrow`) dummy attribute. This
script checks that no exception is used -- through `raise`, through a throwing
failure handler obtained with `Context::getThrowingFailureHandler` (usually
bound to a variable named `or_raise`) or through a raw `throw` statement --
outside of constructors and throwing-marked functions.

Usage:
    python3 tools/audit_exceptions.py [--baseline SNAPSHOT] [source_root]

`source_root` defaults to the repository root (the parent of this script's
directory). The sources inspected are `src/*.cxx` and `include/**/*.hxx` +
`include/**/*.ixx`; the tests are not inspected. `include/MFEMMGIS/Config.hxx`
and `include/MFEMMGIS/Config.ixx` are skipped: they define `mfem_mgis::raise`
itself.

With `--baseline SNAPSHOT`, the number of sites to review is compared to the
summary recorded in the tracked snapshot (e.g. `tools/exceptions-audit.txt`):
the command exits with a nonzero status when the current count is greater than
the baseline count, which is how the continuous integration rejects the
addition of new exception sites. A smaller count is reported as an improvement
and the snapshot shall be regenerated.

Method: comments, string and character literals and preprocessor directives
are blanked out, then brace depth is tracked to attribute every usage site to
the innermost enclosing function, constructor or lambda. Block classification
handles templates, access specifiers, attribute macros, qualified and inline
constructors, and rejects brace-initializers and condition fragments.

Known limitations:
- constructor bodies following a member-init-list with brace-initialized
  members (e.g. `X() : a{} { ... }`) are not attributed: their usage sites
  are reported as `FILE-SCOPE` and require manual review;
- functions with a trailing return type (`auto f() -> T {`) are reported as
  `FILE-SCOPE`;
- a `raise` inside a noexcept lambda is attributed to the enclosing function
  unless that lambda is the innermost function-like block.

A line such as `auto or_raise = ctx.getThrowingFailureHandler();` mentions
both the throwing failure handler and the variable bound to it: it is a
single usage site and is reported once, through the handler.

The output lists every usage site that is not allowed, with the enclosing
signature, the source line and a category describing how the exception is
handled (escaping, contained by a try/catch bridge, or risking
`std::terminate` in a noexcept function).
"""

import ast
import re
import sys
from bisect import bisect_right
from pathlib import Path

CONTROL_KW = {"if", "for", "while", "switch", "catch", "else", "try", "do"}
OTHER_KW = {"return", "namespace", "struct", "class", "union", "enum",
            "extern", "typedef", "template"}
THROWING_RE = re.compile(r"attributes::(Throwing|MayThrow)|ThrowingAttribute")
LAMBDA_RE = re.compile(r"\[[^\]]*\]\s*\(")
RAISE_RE = re.compile(r"\braise\s*\(")
ORRAISE_RE = re.compile(r"\bor_raise\b|\bgetThrowingFailureHandler\b")
THROW_RE = re.compile(r"\bthrow\b")

# files defining mfem_mgis::raise itself: the mechanism, not a usage site
SKIP = {"include/MFEMMGIS/Config.hxx", "include/MFEMMGIS/Config.ixx"}


def strip_preprocessor(text):
    """Blank out preprocessor directive lines (handling backslash
    continuations), preserving length and newlines."""
    lines = text.split("\n")
    out = []
    in_directive = False
    for line in lines:
        if in_directive:
            out.append(" " * len(line))
            if not line.rstrip().endswith("\\"):
                in_directive = False
            continue
        if line.lstrip().startswith("#"):
            out.append(" " * len(line))
            if line.rstrip().endswith("\\"):
                in_directive = True
            continue
        out.append(line)
    return "\n".join(out)


def strip_comments_strings(text):
    """Replace comment and string/char literal contents with spaces, keeping
    positions and newlines."""
    out = list(text)
    i = 0
    n = len(text)
    state = "code"
    while i < n:
        c = text[i]
        nxt = text[i + 1] if i + 1 < n else ""
        if state == "code":
            if c == "/" and nxt == "/":
                state = "line_comment"
                out[i] = " "
                out[i + 1] = " "
                i += 2
            elif c == "/" and nxt == "*":
                state = "block_comment"
                out[i] = " "
                out[i + 1] = " "
                i += 2
            elif c == '"':
                state = "string"
                out[i] = " "
                i += 1
            elif c == "'":
                state = "char"
                out[i] = " "
                i += 1
            else:
                i += 1
        elif state == "line_comment":
            if c == "\n":
                state = "code"
            else:
                out[i] = " "
                i += 1
        elif state == "block_comment":
            if c == "*" and nxt == "/":
                state = "code"
                out[i] = " "
                out[i + 1] = " "
                i += 2
            else:
                if c != "\n":
                    out[i] = " "
                i += 1
        elif state == "string":
            if c == "\\":
                out[i] = " "
                if i + 1 < n:
                    out[i + 1] = " " if text[i + 1] != "\n" else text[i + 1]
                i += 2
            elif c == '"':
                state = "code"
                i += 1
            else:
                if c != "\n":
                    out[i] = " "
                i += 1
        elif state == "char":
            if c == "\\":
                out[i] = " "
                if i + 1 < n:
                    out[i + 1] = " " if text[i + 1] != "\n" else text[i + 1]
                i += 2
            elif c == "'":
                state = "code"
                i += 1
            else:
                if c != "\n":
                    out[i] = " "
                i += 1
    return "".join(out)


def classify_block(sig):
    """Classify the block opened by a '{' given the pending text: function,
    constructor, lambda, control statement or other."""
    s = " ".join(sig.split())
    # strip leading template declarations, attributes and specifiers
    changed = True
    while changed and s:
        changed = False
        m = re.match(r"template\s*<", s)
        if m:
            depth = 0
            k = m.end() - 1  # at '<'
            while k < len(s):
                if s[k] == "<":
                    depth += 1
                elif s[k] == ">":
                    depth -= 1
                    if depth == 0:
                        break
                k += 1
            s = s[k + 1:].lstrip()
            changed = True
            continue
        m = re.match(r"\[\[[^\]]*\]\]\s*", s)
        if m:
            s = s[m.end():]
            changed = True
            continue
        m = re.match(
            r"(static|inline|constexpr|explicit|virtual|friend|MFEM_MGIS_EXPORT)"
            r"\s+", s)
        if m:
            s = s[m.end():]
            changed = True
            continue
        m = re.match(r"(public|private|protected)\s*:\s*", s)
        if m:
            s = s[m.end():]
            changed = True
            continue
    if not s:
        return "other", s
    m = re.match(r"(\w+)", s)
    kw = m.group(1) if m else ""
    if kw in CONTROL_KW:
        return "control", s
    if kw in OTHER_KW:
        return "other", s
    # a real body opener follows a closed parameter list, optionally
    # followed by const/noexcept/override/final; this rejects
    # brace-initializers (std::errc{}, f({...})) and condition fragments
    if not re.search(
            r"(\)|\bnoexcept\b|\bconst\b|\boverride\b|\bfinal\b)\s*$", s):
        return "other", s
    if LAMBDA_RE.search(s):
        return "lambda", s
    # the text before the first '(' must be a valid return type + name
    # sequence: this rejects condition fragments like ") || (a) || (b)"
    p = s.find("(")
    head = s[:p]
    if p < 0 or not re.fullmatch(r"[\w:<>,\s\*&]+", head):
        return "other", s
    qm = re.search(r"(\w+)\s*(?:<[^<>]*>)?\s*::\s*(\w+)\s*$", head)
    if qm:
        if qm.group(1) == qm.group(2):
            return "ctor", s
        return "function", s
    # unqualified: free function or inline constructor (the latter is
    # reclassified by the caller using the enclosing class name)
    return "function", s


def parse_file(path):
    """Return the raw text, the stripped text, a line mapper and the list of
    blocks: dict(kind, sig, start, end, line)."""
    raw = path.read_text(errors="replace")
    text = strip_comments_strings(strip_preprocessor(raw))
    newlines = [i for i, c in enumerate(text) if c == "\n"]

    def line_of(off):
        return bisect_right(newlines, off) + 1

    blocks = []
    stack = []
    pending = []
    i = 0
    n = len(text)
    while i < n:
        c = text[i]
        if c == "{":
            kind, sig = classify_block("".join(pending))
            blk = {"kind": kind, "sig": sig, "start": i,
                   "noexcept": "noexcept" in sig, "line": line_of(i)}
            cm = re.match(
                r"(?:struct|class|union|enum)\s+(?:MFEM_MGIS_EXPORT\s+)?"
                r"((?:\w+::)*\w+)", sig)
            if cm:
                # last component of a possibly qualified name
                blk["class_name"] = cm.group(1).rsplit("::", 1)[-1]
            # inline constructor defined inside a class body: the token
            # immediately preceding '(' is the class name
            if kind == "function":
                anc = None
                for ancestor in reversed(stack):
                    if ancestor.get("class_name"):
                        anc = ancestor
                        break
                if anc is not None:
                    nm = re.match(r"(\w+)\s*\(", sig)
                    if nm and nm.group(1) == anc["class_name"]:
                        kind = "ctor"
                        blk["kind"] = "ctor"
            blocks.append(blk)
            stack.append(blk)
            pending = []
        elif c == "}":
            if stack:
                blk = stack.pop()
                blk["end"] = i
            pending = []
        elif c == ";":
            pending = []
        else:
            pending.append(c)
        i += 1
    for blk in blocks:
        blk.setdefault("end", len(text))
    return raw, text, line_of, blocks


def enclosing_function(blocks, off):
    """Innermost function/constructor block containing off, skipping lambda,
    control and other blocks but reporting noexcept-ness of enclosing
    lambdas."""
    best = None
    lambda_noexcept = False
    for blk in blocks:
        if blk["start"] < off < blk["end"]:
            if blk["kind"] in ("function", "ctor"):
                if best is None or blk["start"] > best["start"]:
                    best = blk
            elif blk["kind"] == "lambda" and blk["noexcept"]:
                lambda_noexcept = True
    return best, lambda_noexcept


def categorize(off, func, raw, raw_lines):
    """Categorize a violation site: how the exception is handled."""
    sig = func["sig"] if func else ""
    line = raw.count("\n", 0, off) + 1
    # is the site inside a try { ... } catch ( ... ) block?
    inside_try = False
    if func is not None:
        fstart = raw.count("\n", 0, func["start"])
        fend = raw.count("\n", 0, func["end"])
        last_try = -1
        for ln in range(fstart, min(line, fend + 1)):
            if re.search(r"\btry\b", raw_lines[ln]):
                last_try = ln
        if last_try >= 0:
            for ln in range(last_try, min(fend + 1, len(raw_lines))):
                if re.search(r"\bcatch\b", raw_lines[ln]):
                    if last_try < line <= ln:
                        inside_try = True
                    break
    if func is None:
        return "file scope"
    if func["noexcept"]:
        if inside_try:
            return "noexcept+try/catch bridge"
        return "noexcept WITHOUT catch (terminate risk)"
    if "Context&" in sig or "Context &" in sig:
        if inside_try:
            return "Context function, try/catch bridge"
        return "Context function, exception escapes"
    if inside_try:
        return "unmarked function, try/catch bridge"
    return "unmarked function, exception escapes"


def analyze(path):
    """Return the list of usage sites: (line, kind, klass, sig, txt, cat)."""
    raw, text, line_of, blocks = parse_file(path)
    results = []
    for m in RAISE_RE.finditer(text):
        results.append((m.start(), "raise"))
    oraise = [(m.start(), m.group(0)) for m in ORRAISE_RE.finditer(text)]
    # `auto or_raise = ctx.getThrowingFailureHandler();` mentions both the
    # throwing failure handler and the variable bound to it: this is a single
    # usage site, reported through the handler, so the redundant variable
    # token is dropped when both tokens share a line
    handler_lines = {line_of(off) for off, token in oraise
                     if token == "getThrowingFailureHandler"}
    for off, token in oraise:
        if token == "or_raise" and line_of(off) in handler_lines:
            continue
        results.append((off, "or_raise"))
    for m in THROW_RE.finditer(text):
        results.append((m.start(), "throw"))
    results.sort()
    raw_lines = raw.split("\n")
    out = []
    for off, kind in results:
        func, lam_noex = enclosing_function(blocks, off)
        if func is None:
            klass = "FILE-SCOPE" if not lam_noex else "LAMBDA-NOEXCEPT"
            sig = ""
        elif func["kind"] == "ctor":
            klass = "OK-CTOR"
            sig = func["sig"]
        elif THROWING_RE.search(func["sig"]):
            klass = "OK-THROWING"
            sig = func["sig"]
        else:
            klass = "VIOLATION"
            sig = func["sig"]
        if lam_noex and klass.startswith("OK"):
            # a raise inside a noexcept lambda calls std::terminate even if
            # the enclosing function is allowed to throw
            klass = "VIOLATION-LAMBDA-NOEXCEPT"
        if klass == "FILE-SCOPE" and lam_noex:
            klass = "LAMBDA-NOEXCEPT"
        line = line_of(off)
        txt = (raw_lines[line - 1].strip()[:100]
               if line <= len(raw_lines) else "")
        cat = ""
        if klass in ("VIOLATION", "VIOLATION-LAMBDA-NOEXCEPT"):
            cat = categorize(off, func, raw, raw_lines)
        out.append((line, kind, klass, sig[:160], txt, cat))
    return out


def parse_baseline_counts(path):
    """Extract the class counts recorded in a tracked snapshot."""
    text = path.read_text(errors="replace")
    m = re.search(r"^=== summary: (\{.*\})\s*$", text, re.MULTILINE)
    if not m:
        raise SystemExit(f"no summary line found in {path}")
    return ast.literal_eval(m.group(1))


def count_problems(total):
    """Number of sites to review: everything that is not an OK class."""
    return sum(n for klass, n in total.items() if not klass.startswith("OK"))


def main():
    argv = sys.argv[1:]
    baseline_path = None
    if "--baseline" in argv:
        i = argv.index("--baseline")
        if i + 1 >= len(argv):
            raise SystemExit("--baseline requires a snapshot path")
        baseline_path = Path(argv[i + 1])
        argv = argv[:i] + argv[i + 2:]
    root = (Path(argv[0]).resolve() if argv
            else Path(__file__).resolve().parent.parent)
    files = (sorted((root / "src").rglob("*.cxx"))
             + sorted((root / "include").rglob("*.hxx"))
             + sorted((root / "include").rglob("*.ixx")))
    total = {}
    cats = {}
    problems = []
    for f in files:
        rel = str(f.relative_to(root))
        if rel in SKIP:
            continue
        for line, kind, klass, sig, txt, cat in analyze(f):
            total[klass] = total.get(klass, 0) + 1
            if not klass.startswith("OK"):
                if cat:
                    cats[cat] = cats.get(cat, 0) + 1
                problems.append(
                    f"{rel}:{line} [{kind}] ({klass}) {cat}\n"
                    f"    sig: {sig}\n    txt: {txt}")
    print("=== summary:", total)
    print("=== violation categories:", cats)
    print(f"=== {len(problems)} sites to review:")
    for p in problems:
        print(p)
    if baseline_path is not None:
        baseline = count_problems(parse_baseline_counts(baseline_path))
        current = count_problems(total)
        print(f"=== baseline ({baseline_path}): {baseline} sites to review")
        if current > baseline:
            print(f"=== REGRESSION: {current} sites to review,"
                  f" {current - baseline} more than the baseline."
                  " A change must not add new sites: report the errors"
                  " through the context or mark the function with"
                  " attributes::Throwing / attributes::MayThrow")
            sys.exit(1)
        if current < baseline:
            print(f"=== IMPROVEMENT: {current} sites to review,"
                  f" {baseline - current} fewer than the baseline."
                  f" Regenerate {baseline_path}")


if __name__ == "__main__":
    main()