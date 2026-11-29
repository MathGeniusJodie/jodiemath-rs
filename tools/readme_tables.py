#!/usr/bin/env python3
"""Rewrite readme.md's generated sections from harness output.

usage: tools/readme_tables.py <stats-dir> <readme.md>

<stats-dir> holds the raw output of tools/readme_stats.sh: accuracy.txt
(`accuracy thorough`), powfsearch.txt, clogsearch.txt and
quickbench.<round>.txt (min taken per row), plus machine.txt. Each section
replaces the text between its `<!-- BEGIN generated:NAME -->` /
`<!-- END generated:NAME -->` markers.
"""
import re
import sys
from pathlib import Path

VARIANT_SUFFIXES = (
    "_unchecked", "_checked", "_narrow", "_throughput", "_latency",
    "_pos", "_accurate", "_bounded", "_fast", "_wide",
)
ALIASES = {"log_2": "log2"}
BAND = re.compile(r"^\S+ [\[|]|\(naive\)")


def root(name):
    changed = True
    while changed:
        changed = False
        for s in VARIANT_SUFFIXES:
            if name.endswith(s):
                name, changed = name[: -len(s)], True
    return ALIASES.get(name, name)


def table(header, rows):
    rows = [[str(c).replace("|", "\\|") for c in r] for r in rows]
    header = [str(c).replace("|", "\\|") for c in header]
    widths = [max(len(r[i]) for r in [header] + rows) for i in range(len(header))]
    fmt = lambda r: "| " + " | ".join(
        str(c).ljust(w) if i == 0 else str(c).rjust(w) for i, (c, w) in enumerate(zip(r, widths))
    ) + " |"
    sep = "|" + "|".join(":" + "-" * (w + 1) if i == 0 else "-" * (w + 1) + ":" for i, w in enumerate(widths)) + "|"
    return "\n".join([fmt(header), sep] + [fmt(r) for r in rows])


ULP_ROW = re.compile(r"^(?P<name>.+?)\s+avg ulp\s+[\d.]+\s+max ulp\s+(?P<max>\d+)\s+worst ")
ELAPSED = re.compile(r",?\s*\(?\s*[\d.]+s elapsed\)?")


def accuracy(stats):
    """The (name, max ulp) rows of whole functions, and the section of everything else."""
    rows, other = [], []
    for line in (stats / "accuracy.txt").read_text().splitlines()[1:]:
        m = ULP_ROW.match(line)
        if not m:
            if line.strip() and not line.startswith("total:"):
                line = re.sub(r"\(\s+", "(", ELAPSED.sub("", line).rstrip())
                other.append(line + ")" * (line.count("(") - line.count(")")))
        elif not m["name"].startswith("std ") and not BAND.search(m["name"]):
            rows.append((m["name"], int(m["max"])))

    powf = [l for l in (stats / "powfsearch.txt").read_text().splitlines() if l.startswith("worst over")]
    clog = [l.strip() for l in (stats / "clogsearch.txt").read_text().splitlines()
            if l.strip().startswith(("worst", "PASS", "FAIL"))]
    other += ["", "powfsearch: " + " ".join(powf)] + ["clogsearch: " + l for l in clog]
    return rows, "```\n" + "\n".join(other).strip() + "\n```"


BENCH_ROW = re.compile(r"^(?P<name>.+?)\s+(?P<kind>latency|throughput)\s+(?P<ns>[\d.]+) ns/op")


def speedups(stats):
    """{function: {kind: std ns / ours}} of every benched function std has."""
    rows = {}
    for run in sorted(stats.glob("quickbench.*.txt")):
        for line in run.read_text().splitlines():
            m = BENCH_ROW.match(line)
            if m:
                kinds = rows.setdefault(m["name"], {})
                kinds[m["kind"]] = min(kinds.get(m["kind"], float("inf")), float(m["ns"]))
    std = {k[4:]: v for k, v in rows.items() if k.startswith("std ")}

    out = {}
    for name, ours in rows.items():
        if name.startswith("std "):
            continue
        theirs = next((std[c] for c in (name, ALIASES.get(name, name), root(name)) if c in std), None)
        if theirs:
            out[name] = {kind: theirs[kind] / ours[kind] for kind in ("latency", "throughput")}
    return out


def functions(max_ulps, speedup):
    body = []
    for name, max_ulp in max_ulps:
        # `sin (|x|<2^24*pi)` and `cbrt_fast (+)` are benched under their bare names.
        s = speedup.get(name.split(" ")[0])
        body.append([f"`{name}`", max_ulp]
                    + [f"{s[kind]:.1f}x" if s else "-" for kind in ("latency", "throughput")])
    return table(["function", "max error (ulp)", "latency speedup", "throughput speedup"], body)


def machine(stats):
    return {"machine": "```\n" + (stats / "machine.txt").read_text().strip() + "\n```"}


def main():
    stats, readme = Path(sys.argv[1]), Path(sys.argv[2])
    max_ulps, other = accuracy(stats)
    sections = {
        **machine(stats),
        "functions": functions(max_ulps, speedups(stats)),
        "accuracy-other": other,
    }
    text = readme.read_text()
    for name, body in sections.items():
        pat = re.compile(
            rf"(<!-- BEGIN generated:{re.escape(name)} -->\n).*?(<!-- END generated:{re.escape(name)} -->)",
            re.S,
        )
        if not pat.search(text):
            sys.exit(f"readme has no generated:{name} markers")
        text = pat.sub(lambda m: m[1] + body + "\n" + m[2], text)
    readme.write_text(text)


if __name__ == "__main__":
    main()
