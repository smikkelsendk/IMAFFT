#!/usr/bin/env python3
"""IMAFFT against CMAFFT (the MAFFT-identical port): alignment quality,
CPU time and peak memory on BAliBASE 3 and on simulated families.

  python3 -I tools/versus.py run --cmafft PATH [--imafft PATH] [--part bali,sim]
        [--only REGEX] [-j JOBS]
  python3 -I tools/versus.py report > docs/BENCHMARKS.md

`run` uses qualbench.py (BAliBASE; `qualbench.py setup` first) and
simbench.py (simulated families) with tags `cm` and `im`; results stay in
bench/qual/{cm,im}/ and bench/sim/<set>/{cm,im}.tsv, so `report` can be
rerun, and `run --only` repeats single rows.  Every run is single-threaded
(--thread 1 / no --thread): CPU time is user + system time of the aligner,
peak memory its maximum resident set (wait4), both per run.

On a CPU with performance and efficiency cores, pin the runs to one
hardware thread per performance core, or CPU times vary by 20% and more
between runs (docs/BENCHMARKS.md was made this way on an i9-13900K):

  taskset -c 0,2,4,6,8,10,12,14 python3 -I tools/versus.py run --cmafft PATH -j 8
"""
import argparse
import os
import platform
import re
import subprocess
import sys
import time
import types

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import qualbench  # noqa: E402
import simbench  # noqa: E402

ROOT = qualbench.ROOT
TAGS = ("cm", "im")

# BAliBASE 3 (386 cases): (qualbench mode, label)
BALI = [
    ("fftns2", "FFT-NS-2 (default)"),
    ("fftnsi", "FFT-NS-i (`--maxiterate 1000`)"),
    ("linsi", "L-INS-i"),
    ("ginsi", "G-INS-i"),
    ("einsi", "E-INS-i"),
    ("parttree", "PartTree (`--parttree`)"),
    ("parttreei", "PartTree + `--maxiterate 2`"),
]

# simulated families: (key, label, simbench settings, [(args label, args)], cases, parallel jobs)
FT = [("FFT-NS-2", ""), ("L-INS-i", "--localpair --maxiterate 1000")]
SIM = [
    ("aa_low", "Protein, 20 seqs x 300, low divergence",
     dict(nseq=20, len=300, sub=0.05, indel=0.02), FT, 40, 0),
    ("aa_mid", "Protein, 20 seqs x 300, medium divergence",
     dict(nseq=20, len=300, sub=0.10, indel=0.02), FT, 40, 0),
    ("aa_high", "Protein, 20 seqs x 300, high divergence",
     dict(nseq=20, len=300, sub=0.15, indel=0.02), FT, 40, 0),
    ("nt_mid", "DNA, 20 seqs x 1000",
     dict(nseq=20, len=1000, sub=0.05, indel=0.01, dna=True), FT, 40, 0),
    ("aa_frag", "Protein, 1 full + 49 fragments (100-300 of 400)",
     dict(nseq=50, len=400, sub=0.05, indel=0.02, frag="100,300"), FT, 20, 0),
    ("aa_1000", "Protein, 1000 seqs x 250",
     dict(nseq=1000, len=250, sub=0.03, indel=0.01),
     [("FFT-NS-2", ""), ("FFT-NS-i (`--maxiterate 2`)", "--maxiterate 2"),
      ("PartTree", "--parttree"), ("PartTree + `--maxiterate 2`", "--parttree --maxiterate 2")], 10, 0),
    ("nt_long", "DNA, 1 x 31 kb + 15 fragments of 3-9 kb",
     dict(nseq=16, len=31000, sub=0.05, indel=0.005, dna=True, frag="3000,9000"), [("FFT-NS-2", "")], 30, 6),
    ("aa_25000", "Protein, 25,000 seqs x 150",
     dict(nseq=25000, len=150, sub=0.02, indel=0.005), [("`--auto`", "--auto")], 3, 3),
]


def sim_args(settings, tag, binary, args, cases, jobs):
    a = types.SimpleNamespace(tag=tag, binary=binary, cases=cases, len=300, nseq=20, dna=False,
                              sub=0.3, indel=0.02, seed=1, frag="", args=args, timeout=7200,
                              j=jobs or os.cpu_count())
    for k, v in settings.items():
        setattr(a, k, v)
    return a


def sim_tag(tag, args):
    """one result file per binary and argument set"""
    return tag + ("_" + re.sub(r"[^A-Za-z0-9]+", "", args) if args else "")


def run(args):
    bins = {"cm": args.cmafft, "im": args.imafft}
    parts = args.part.split(",")
    if "bali" in parts:
        for mode, label in BALI:
            if not re.search(args.only, mode):
                continue
            for tag in args.tags.split(","):
                qualbench.run(argparse.Namespace(tag=tag, suite="balibase", modes=mode, binary=bins[tag],
                                                 filter=".", max_seqs=0, thread=1, timeout=7200, j=args.j))
    if "sim" in parts:
        for key, label, settings, modes, cases, jobs in SIM:
            if not re.search(args.only, key):
                continue
            for mlabel, margs in modes:
                for tag in args.tags.split(","):
                    simbench.sim_main(sim_args(settings, sim_tag(tag, margs), bins[tag], margs, cases,
                                               jobs or args.j))


# ---- report ------------------------------------------------------------------

def load_sim(key, settings, margs, tag):
    a = sim_args(settings, tag, "", margs, 0, 1)
    path = os.path.join(simbench.SIM, simbench.set_name(a), sim_tag(tag, margs) + ".tsv")
    if not os.path.exists(path):
        return None
    res = {}
    with open(path) as f:
        next(f)
        for line in f:
            case, sp, tc, secs, cpu, rss = line.rstrip("\n").split("\t")[:6]
            res[case] = (float(sp) if sp else None, float(tc) if tc else None, float(cpu), float(rss))
    return res


def row(label, a, b, ncases):
    """a, b: case -> (SP, TC, cpu, rss) or None (not run)"""
    if a is None or b is None:
        return None
    cases = sorted(set(a) & set(b))
    both = [c for c in cases if a[c][0] is not None and b[c][0] is not None]
    fa = sum(1 for c in cases if a[c][0] is None)
    fb = sum(1 for c in cases if b[c][0] is None)

    def mean(d, i, cs):
        return sum(d[c][i] for c in cs) / len(cs)

    def fmt_cpu(s):
        return f"{s:.0f} s" if s >= 100 else f"{s:.1f} s"

    def fmt_mem(m):
        return f"{m / 1024:.1f} GiB" if m >= 1024 else f"{m:.0f} MiB"

    if both:
        spa, spb = mean(a, 0, both), mean(b, 0, both)
        tca, tcb = mean(a, 1, both), mean(b, 1, both)
        wins = sum(1 for c in both if b[c][0] > a[c][0] + 1e-9)
        losses = sum(1 for c in both if b[c][0] < a[c][0] - 1e-9)
        sp = f"{spa:.3f} | {spb:.3f} | {spb - spa:+.3f}"
        tc = f"{tca:.3f} | {tcb:.3f}"
        wl = f"{wins} / {losses}" + (f" (p {qualbench.sign_test(wins, losses):.2f})" if wins + losses else "")
    elif fa == len(cases):
        okb = [c for c in cases if b[c][0] is not None]
        sp = f"refused | {mean(b, 0, okb):.3f} |" if okb else "refused | refused |"
        tc = f"- | {mean(b, 1, okb):.3f}" if okb else "- | -"
        wl = "-"
    else:
        sp, tc, wl = "- | - |", "- | -", "-"
    run_a = [c for c in cases if a[c][0] is not None]
    run_b = [c for c in cases if b[c][0] is not None]
    cpu_a = sum(a[c][2] for c in run_a)
    cpu_b = sum(b[c][2] for c in run_b)
    cpu = (f"{fmt_cpu(cpu_a)} | {fmt_cpu(cpu_b)}" + (f" ({cpu_a / cpu_b:.2f}x)" if run_a and cpu_b > 0 else "")
           if run_a else f"- | {fmt_cpu(cpu_b)}")
    mem = (f"{fmt_mem(max(a[c][3] for c in run_a))} | " if run_a else "- | ") \
        + (fmt_mem(max(b[c][3] for c in run_b)) if run_b else "-")
    fails = ""
    if (fa and fa < len(cases)) or (fb and fb < len(cases)):
        fails = f" (failed: {fa} / {fb})"
    return f"| {label}{fails} | {len(cases)} | {sp} | {tc} | {wl} | {cpu} | {mem} |"


HEAD = ("| | cases | SP CMAFFT | SP IMAFFT | change | TC CMAFFT | TC IMAFFT | IMAFFT better / worse "
        "| CPU CMAFFT | CPU IMAFFT | peak mem CMAFFT | peak mem IMAFFT |\n"
        "|---|---:|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|")


def cpu_model():
    try:
        with open("/proc/cpuinfo") as f:
            for line in f:
                if line.startswith("model name"):
                    return line.split(":", 1)[1].strip()
    except OSError:
        pass
    return platform.processor() or platform.machine()


def version(binary):
    try:
        return subprocess.run([binary, "--version"], capture_output=True, text=True).stderr.strip()
    except OSError:
        return "?"


def report(args):
    out = []
    p = out.append
    p("# IMAFFT and CMAFFT compared\n")
    p(f"CMAFFT {version(args.cmafft)} gives MAFFT 7.526's output byte for byte; "
      f"IMAFFT {version(args.imafft)} is the same code with the changes listed in the README "
      "(\"Differences from MAFFT\"). Generated by `tools/versus.py` on "
      f"{time.strftime('%Y-%m-%d')}, {cpu_model()}, {os.cpu_count()} hardware threads.\n")
    p("- **SP** (sum of pairs): the fraction of residue pairs aligned in the reference that the "
      "output aligns too. **TC** (total column): the fraction of reference columns reproduced "
      "exactly. Both are means over the cases; higher is better.")
    p("- **Better / worse**: cases where IMAFFT's SP is higher / lower than CMAFFT's (the rest are "
      "equal); p is a two-sided sign test on those cases, so a large p means the difference "
      "could be chance.")
    p("- **CPU**: user + system time of all runs, one thread each (the ratio is CMAFFT / IMAFFT, "
      "above 1 means IMAFFT is faster). " + args.setup + " **Peak mem**: the largest resident "
      "memory of any single run.")
    p("- *refused*: CMAFFT, like MAFFT, does not run that combination.\n")
    p("## BAliBASE 3\n")
    p("All 386 reference alignments (RV11-RV50); SP and TC from BAliBASE's own `bali_score` "
      "(core blocks).\n")
    p(HEAD)
    for mode, label in BALI:
        a, b = (qualbench.load(t, "balibase", mode) for t in TAGS)
        conv = lambda d: None if d is None else {c: (v[1], v[2], v[4] or 0.0, v[5] or 0.0) for c, v in d.items()}  # noqa: E731
        r = row(label, conv(a), conv(b), 0)
        if r:
            p(r)
    p("\n## Simulated families\n")
    p("Families evolved along a random tree from a random root sequence (substitutions per branch, "
      "insertions and deletions of 1-10 residues), so the true alignment is known "
      "(`tools/simbench.py`); SP and TC are measured against it on all sequences. "
      "Divergence: substitution rate per branch 0.05 / 0.10 / 0.15.\n")
    p(HEAD)
    for key, label, settings, modes, cases, jobs in SIM:
        for mlabel, margs in modes:
            a, b = (load_sim(key, settings, margs, t) for t in TAGS)
            r = row(f"{label}: {mlabel}", a, b, cases)
            if r:
                p(r)
    print("\n".join(out))


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    r.add_argument("--cmafft", required=True)
    r.add_argument("--imafft", default=qualbench.NEW)
    r.add_argument("--part", default="bali,sim")
    r.add_argument("--only", default=".")
    r.add_argument("--tags", default="cm,im", help="which binaries to run (cm, im)")
    r.add_argument("-j", type=int, default=os.cpu_count())
    g = sub.add_parser("report")
    g.add_argument("--cmafft", default=os.path.join(ROOT, "build", "versus", "cm", "build", "cmafft"))
    g.add_argument("--imafft", default=qualbench.NEW)
    g.add_argument("--setup", default="Eight runs at a time, pinned to one hardware thread on each of the "
                   "8 performance cores. Two full batches gave ratios up to 5% apart, so differences of a few "
                   "percent are within run-to-run variation.")
    a = ap.parse_args()
    run(a) if a.cmd == "run" else report(a)


if __name__ == "__main__":
    main()
