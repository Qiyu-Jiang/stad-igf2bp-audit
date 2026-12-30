#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""show_value.py — one-command value lookup used by VERIFY.md.

Examples
  python verify/show_value.py d2_results/cox_ladder_results.tsv --where family=M2_primary,gene=IGF2BP1 --field n,events
  python verify/show_value.py d1_results/tcga_analysis_cohort.tsv --sum PFI_event
  python verify/show_value.py d2_results/identity_audit.json --key cross_all.max
  python verify/show_value.py d2_results/tcga_32pair_direction.json --where gene=IGF2BP3 --field gene,median_diff,wilcoxon_p
  python verify/show_value.py d1_results/tcga_queue_accounting.txt --cat
Prints the requested fields of matching rows (TSV/JSON list) or the JSON value, and exits 0.
"""
import sys, os, csv, json, argparse, pathlib

sys.stdout.reconfigure(encoding="utf-8")
HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parent


def resolve(p):
    if os.path.isabs(p):
        return p
    for base in (pathlib.Path.cwd(), REPO, HERE):
        q = base / p
        if q.exists():
            return str(q)
    return str(REPO / p)


def num(s):
    try:
        return float(s)
    except Exception:
        return s


def match(row, where):
    for k, v in where.items():
        if k not in row:
            return False
        rv = str(row[k]).strip()
        if rv == str(v):
            continue
        try:
            if abs(float(rv) - float(v)) < 1e-9:
                continue
        except Exception:
            pass
        return False
    return True


ap = argparse.ArgumentParser()
ap.add_argument("file")
ap.add_argument("--where", default="")
ap.add_argument("--field", default="")
ap.add_argument("--key", default="")
ap.add_argument("--sum", default="")
ap.add_argument("--count", action="store_true")
ap.add_argument("--cat", action="store_true")
ap.add_argument("--grep", default="")
ap.add_argument("--rows", type=int, default=20)
a = ap.parse_args()
path = resolve(a.file)
ext = os.path.splitext(path)[1].lower()
where = dict((kv.split("=", 1) + [""])[:2] for kv in a.where.split(",") if kv)

if a.cat or ext in (".txt", ".md"):
    txt = open(path, encoding="utf-8").read()
    if a.grep:
        print("\n".join(l for l in txt.splitlines() if a.grep in l))
    else:
        print(txt)
    sys.exit(0)

if ext == ".json":
    d = json.load(open(path, encoding="utf-8"))
    if a.key:
        cur = d
        for k in a.key.split("."):
            cur = cur[int(k)] if isinstance(cur, list) else cur[k]
        print(cur)
        sys.exit(0)
    if isinstance(d, list):
        rows = [r for r in d if not where or match(r, where)]
    else:
        rows = [d]
    if a.count:
        print(len(rows))
        sys.exit(0)
    for r in rows[:a.rows]:
        if a.field:
            print("\t".join(str(r.get(f, "")) for f in a.field.split(",")))
        else:
            print(json.dumps(r, ensure_ascii=False))
    sys.exit(0)

with open(path, encoding="utf-8") as f:
    rd = csv.DictReader(f, delimiter="\t")
    rows = [r for r in rd if not where or match(r, where)]
if a.count:
    print(len(rows)); sys.exit(0)
if a.sum:
    tot = sum(float(r[a.sum]) for r in rows if r.get(a.sum) not in (None, ""))
    print(f"{a.sum} sum = {tot}")
    sys.exit(0)
def getf(r, f):
    if f in r:
        return r[f]
    g = f.replace("_", " ")
    return r[g] if g in r else ""


for r in rows[:a.rows]:
    print("\t".join(str(getf(r, f)) for f in a.field.split(",")) if a.field else "\t".join(r.values()))
if not rows:
    print("NO MATCHING ROW", file=sys.stderr)
    sys.exit(1)
