#!/usr/bin/env python3
"""Build imafft with chosen departures from MAFFT undone, to measure what
each one is worth (docs/BENCHMARKS.md, "Changes that were tried and
dropped").

  python3 -I tools/variant.py OUT_DIR FILE:LINE...

FILE:LINE names a `#ifdef` / `#ifndef CMAFFT_UPSTREAM_QUIRKS` line in src/
(`grep -n CMAFFT_UPSTREAM_QUIRKS src/*`); that switch alone is set to
upstream's behaviour.  The binary is OUT_DIR/imafft (same flags as the
Makefile); score it with qualbench.py / simbench.py --binary.
"""
import os, shutil, subprocess, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if len(sys.argv) < 3:
    sys.exit(__doc__)
src, out, sites = os.path.join(ROOT, "src"), sys.argv[1], sys.argv[2:]
if os.path.exists(out): shutil.rmtree(out)
shutil.copytree(src, os.path.join(out, "src"))
for site in sites:
    f, l = site.split(":"); l = int(l)
    p = os.path.join(out, "src", f)
    lines = open(p).read().split("\n")
    t = lines[l-1]
    if t.startswith("#ifdef CMAFFT_UPSTREAM_QUIRKS"): lines[l-1] = "#if 1 /* reverted */"
    elif t.startswith("#ifndef CMAFFT_UPSTREAM_QUIRKS"): lines[l-1] = "#if 0 /* reverted */"
    elif t.startswith("#if !defined( CMAFFT_UPSTREAM_QUIRKS )"): lines[l-1] = "#if 0 /* reverted */"
    else: sys.exit(f"{site}: not a quirk switch: {t}")
    open(p, "w").write("\n".join(lines))
cfl = "-O3 -std=gnu99 -ffp-contract=off -pthread".split()
srcs = sorted(os.path.join(out, "src", x) for x in os.listdir(os.path.join(out, "src")) if x.endswith(".c"))
subprocess.run(["gcc"] + cfl + ["-o", os.path.join(out, "imafft")] + srcs + ["-lm"], check=True)
print("built", out)
