#!/usr/bin/env python3
"""Embed the copper collimator correction table (CUR) in index.html.

usage: python3 tools/embed_cu.py mc/cu [index.html]
Reads mc/cu/cu_Lc<L>.json (output of mc/mc_cu.c: efficiencies without (0) and with (1) the copper collimators)
and stores the ratio with/without copper for each chamber length L.
"""
import json, re, sys, glob

def r2(v):
    s = "%.2f" % v
    return "1" if s == "1.00" else ("0" if s == "0.00" else s.lstrip("0") if s.startswith("0.") else s)

d = sys.argv[1]
page = sys.argv[2] if len(sys.argv) > 2 else "index.html"
files = sorted(glob.glob(d + "/cu_Lc*.json"), key=lambda f: int(re.search(r"Lc(\d+)", f).group(1)))
Ls = [int(re.search(r"Lc(\d+)", f).group(1)) for f in files]
data = [json.load(open(f)) for f in files]
E, Z = data[0]["E"], data[0]["z"]
out = "const CUR={Lc:%s,E:%s,z:%s" % (json.dumps(Ls), json.dumps(E).replace(" ", ""), json.dumps(Z).replace(" ", ""))
for det in ("nai", "bgo", "ge"):
    for kind in ("pk", "tot"):
        tab = []
        for dd in data:
            a0, a1 = dd[det][kind + "0"], dd[det][kind + "1"]
            tab.append("[" + ",".join("[" + ",".join(r2(y / x) if x > 2e-4 else "1" for x, y in zip(r0, r1)) + "]" for r0, r1 in zip(a0, a1)) + "]")
        out += ",%s_%s:[%s]" % (det, kind, ",".join(tab))
out += "};"
s = open(page).read()
if "const CUR=" in s:
    s, n = re.subn(r"const CUR=\{.*?\};", lambda m: out, s, count=1, flags=re.S)
else:
    s, n = re.subn(r"(const SIM=\{.*?\}\};)", lambda m: m.group(1) + "\n// ratio of the efficiency with / without the copper collimators (mc/mc_cu.c), per chamber length\n" + out, s, count=1, flags=re.S)
assert n == 1
open(page, "w").write(s)
print("updated", page, len(out), "bytes")
