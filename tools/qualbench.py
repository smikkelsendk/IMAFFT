#!/usr/bin/env python3
"""Alignment quality on BAliBASE 3 and HomFam (bench/, see realbench.py fetch).

  python3 -I tools/qualbench.py setup
  python3 -I tools/qualbench.py run --tag NAME [--suite balibase|homfam]
        [--modes M,..] [--binary PATH] [--filter REGEX] [--max-seqs N]
        [--thread N] [--timeout S] [-j JOBS]
  python3 -I tools/qualbench.py compare TAG_A TAG_B [--suite S] [--modes M,..]

`setup` builds BAliBASE's own scorer (bali_score 3.01, expat from the
system) into build/bali_score.

`run` aligns every input in every mode with the binary (default
build/imafft) and scores it against the reference:
- BAliBASE: bali_score's SP and TC (core blocks of the .xml reference);
  the output is converted to MSF for it;
- HomFam: the family's reference sequences (the first ones in each input)
  against <fam>_ref.vie: SP = fraction of the reference's aligned residue
  pairs that the output aligns too, TC = fraction of reference columns
  (two or more residues) reproduced exactly.
Results go to bench/qual/<tag>/<suite>_<mode>.tsv (case, group, nseq, SP,
TC, seconds, cpu, rss_mb; SP/TC empty when the run failed).  seconds is
wall time; cpu is user + system time and rss_mb the peak resident memory
of the aligner process (from wait4), which parallel jobs do not distort as
much as wall time.

`compare` prints, per mode and group, the mean SP/TC of both tags, the
difference, wins/losses, and a two-sided sign-test p-value over the cases
whose scores differ.
"""
import argparse
import concurrent.futures
import glob
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
import threading
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BENCH = os.path.join(ROOT, "bench")
QUAL = os.path.join(BENCH, "qual")
BALI_SRC = os.path.join(BENCH, "balibase", "bb3_release", "bali_score_src")
BALI = os.path.join(ROOT, "build", "bali_score")
NEW = os.path.join(ROOT, "build", "imafft")

MODES = {
    "fftns1":   ["--retree", "1", "--maxiterate", "0"],
    "fftns2":   ["--retree", "2", "--maxiterate", "0"],
    "fftnsi":   ["--retree", "2", "--maxiterate", "1000"],
    "nwnsi":    ["--retree", "2", "--maxiterate", "1000", "--nofft"],
    "linsi":    ["--localpair", "--maxiterate", "1000"],
    "ginsi":    ["--globalpair", "--maxiterate", "1000"],
    "einsi":    ["--genafpair", "--ep", "0", "--maxiterate", "1000"],
    "auto":     ["--auto"],
    "parttree": ["--parttree"],
    "parttree200": ["--parttree", "--partsize", "200"],
    "parttree1000": ["--parttree", "--partsize", "1000"],
    "parttreei": ["--parttree", "--maxiterate", "2"],
    "large":    ["--large"],
}


def read_fasta(path):
    names, seqs = [], []
    with open(path) as f:
        for line in f:
            line = line.rstrip("\n\r")
            if line.startswith(">"):
                names.append(line[1:].split()[0] if line[1:].split() else "")
                seqs.append([])
            elif names:
                seqs[-1].append(line.strip())
    return names, ["".join(s) for s in seqs]


def inputs(suite):
    if suite == "balibase":
        return sorted(glob.glob(os.path.join(BENCH, "balibase", "bb3_release", "RV*", "*.tfa")))
    return sorted(glob.glob(os.path.join(BENCH, "homfam", "inputs", "*.fa")))


def case_info(suite, path):
    name = os.path.basename(path).rsplit(".", 1)[0]
    if suite == "balibase":
        group = os.path.basename(os.path.dirname(path))
        if name.startswith("BBS"):
            group += "s"   # the BBS sets: the same families, truncated to the homologous region
        return name, group
    return name, "homfam"


def nseqs(path):
    with open(path) as f:
        return sum(1 for line in f if line.startswith(">"))


# ---- scoring --------------------------------------------------------------

def write_msf(names, seqs, path):
    L = max((len(s) for s in seqs), default=0)
    seqs = [s.ljust(L, "-").replace("-", ".") for s in seqs]
    w = max(len(n) for n in names)
    with open(path, "w") as f:
        f.write(f"PileUp\n\n   MSF: {L}  Type: P  Check: 0  ..\n\n")
        for n in names:
            f.write(f" Name: {n.ljust(w)}  Len: {L}  Check: 0  Weight: 1.0\n")
        f.write("\n//\n\n")
        for start in range(0, L, 50):
            for n, s in zip(names, seqs):
                block = s[start:start + 50]
                f.write(n.ljust(w) + "  " + " ".join(block[i:i + 10] for i in range(0, len(block), 10)) + "\n")
            f.write("\n")


def score_balibase(path, out_fasta):
    xml = path.rsplit(".", 1)[0] + ".xml"
    names, seqs = read_fasta(out_fasta)
    if not names:
        return None
    with tempfile.NamedTemporaryFile("w", suffix=".msf", delete=False) as t:
        msf = t.name
    try:
        write_msf(names, seqs, msf)
        p = subprocess.run([BALI, xml, msf], capture_output=True, text=True, timeout=600)
        for line in reversed(p.stdout.splitlines()):
            m = re.match(r"^auto \S+ (\S+) (\S+)$", line.strip())
            if m:
                return float(m.group(1)), float(m.group(2))
        return None
    finally:
        os.remove(msf)


def residue_columns(seq):
    """column of each residue (gaps: '-' or '.')"""
    return [i for i, c in enumerate(seq) if c not in "-."]


def score_pairs(ref_names, ref_seqs, test):
    """SP and TC of the test alignment (dict name -> aligned row) against
    the reference rows."""
    rows = [(residue_columns(r), residue_columns(test[n])) for n, r in zip(ref_names, ref_seqs)]
    for (rc, tc), n in zip(rows, ref_names):
        if len(rc) != len(tc):
            raise ValueError(f"{n}: {len(rc)} residues in the reference, {len(tc)} in the output")
    # reference columns: (sequence, residue index) per column
    refcol = {}
    testcol = []
    for k, (rc, tc) in enumerate(rows):
        for idx, col in enumerate(rc):
            refcol.setdefault(col, []).append((k, idx))
        testcol.append(tc)
    pairs = good = cols = goodcols = 0
    for col, members in refcol.items():
        if len(members) < 2:
            continue
        cols += 1
        tcols = [testcol[k][idx] for k, idx in members]
        allsame = all(c == tcols[0] for c in tcols)
        goodcols += allsame
        # residue pairs: count those in the same test column
        counts = {}
        for c in tcols:
            counts[c] = counts.get(c, 0) + 1
        m = len(members)
        pairs += m * (m - 1) // 2
        good += sum(v * (v - 1) // 2 for v in counts.values())
    return good / pairs if pairs else 0.0, goodcols / cols if cols else 0.0


def score_homfam(path, out_fasta):
    fam = os.path.basename(path).rsplit(".", 1)[0]
    ref_names, ref_seqs = read_fasta(os.path.join(BENCH, "homfam", "raw", fam + "_ref.vie"))
    names, seqs = read_fasta(out_fasta)
    test = dict(zip(names, seqs))
    if any(n not in test for n in ref_names):
        return None
    return score_pairs(ref_names, [s.upper() for s in ref_seqs], test)


# ---- running --------------------------------------------------------------

def run_measured(argv, stdin, stdout, timeout):
    """Run argv; returns (exit status or None after the timeout, wall
    seconds, CPU seconds (user + system), peak RSS in MiB)."""
    t0 = time.time()
    p = subprocess.Popen(argv, stdin=stdin, stdout=stdout, stderr=subprocess.DEVNULL)
    killed = []
    timer = threading.Timer(timeout, lambda: (killed.append(1), p.kill()))
    timer.start()
    try:
        _, status, ru = os.wait4(p.pid, 0)
    finally:
        timer.cancel()
    p.returncode = os.waitstatus_to_exitcode(status)   # reaped: Popen must not wait again
    return (None if killed else p.returncode), time.time() - t0, ru.ru_utime + ru.ru_stime, ru.ru_maxrss / 1024.0


def run_case(args, suite, mode, path, outdir):
    name, group = case_info(suite, path)
    out = os.path.join(outdir, name + ".fa")
    with open(path, "rb") as fin, open(out, "wb") as fout:
        rc, secs, cpu, rss = run_measured([args.binary, "--quiet", "--thread", str(args.thread)] + MODES[mode] + ["-"],
                                          fin, fout, args.timeout)
    score = None
    if rc == 0:
        score = (score_balibase if suite == "balibase" else score_homfam)(path, out)
    return name, group, nseqs(path), score, secs, cpu, rss


def run(args):
    if not os.path.exists(BALI) and args.suite == "balibase":
        sys.exit("build/bali_score missing: run `qualbench.py setup` first")
    paths = [p for p in inputs(args.suite) if re.search(args.filter, os.path.basename(p))]
    if args.max_seqs:
        paths = [p for p in paths if nseqs(p) <= args.max_seqs]
    if not paths:
        sys.exit("no inputs (run `realbench.py fetch` first?)")
    os.makedirs(os.path.join(QUAL, args.tag), exist_ok=True)
    for mode in args.modes.split(","):
        outdir = os.path.join(QUAL, args.tag, f"{args.suite}_{mode}")
        os.makedirs(outdir, exist_ok=True)
        t0 = time.time()
        # largest first: the long cases start early
        paths.sort(key=lambda p: -os.path.getsize(p))
        with concurrent.futures.ThreadPoolExecutor(args.j) as ex:
            res = list(ex.map(lambda p: run_case(args, args.suite, mode, p, outdir), paths))
        res.sort()
        tsv = os.path.join(QUAL, args.tag, f"{args.suite}_{mode}.tsv")
        with open(tsv, "w") as f:
            f.write("case\tgroup\tnseq\tSP\tTC\tseconds\tcpu\trss_mb\n")
            for name, group, n, score, secs, cpu, rss in res:
                sp, tc = ("", "") if score is None else (f"{score[0]:.4f}", f"{score[1]:.4f}")
                f.write(f"{name}\t{group}\t{n}\t{sp}\t{tc}\t{secs:.2f}\t{cpu:.2f}\t{rss:.1f}\n")
        scored = [r[3] for r in res if r[3] is not None]
        failed = len(res) - len(scored)
        sp = sum(s[0] for s in scored) / max(len(scored), 1)
        tc = sum(s[1] for s in scored) / max(len(scored), 1)
        print(f"{args.tag} {args.suite} {mode}: {len(scored)} cases, SP {sp:.4f} TC {tc:.4f}"
              + (f", {failed} failed" if failed else "") + f" ({time.time() - t0:.0f} s)", flush=True)


# ---- comparing ------------------------------------------------------------

def load(tag, suite, mode):
    """case -> (group, SP, TC, seconds, cpu, rss_mb); SP/TC None for a
    failed run, cpu/rss None in files written before they were recorded"""
    path = os.path.join(QUAL, tag, f"{suite}_{mode}.tsv")
    res = {}
    if not os.path.exists(path):
        return None
    with open(path) as f:
        next(f)
        for line in f:
            v = line.rstrip("\n").split("\t")
            case, group, n, sp, tc, secs = v[:6]
            cpu, rss = (float(v[6]), float(v[7])) if len(v) >= 8 else (None, None)
            res[case] = (group, float(sp) if sp else None, float(tc) if tc else None, float(secs), cpu, rss)
    return res


def sign_test(wins, losses):
    n = wins + losses
    if n == 0:
        return 1.0
    k = min(wins, losses)
    p = sum(math.comb(n, i) for i in range(k + 1)) / 2 ** n * 2
    return min(p, 1.0)


def compare(args):
    for mode in args.modes.split(","):
        a, b = load(args.tag_a, args.suite, mode), load(args.tag_b, args.suite, mode)
        if a is None or b is None:
            continue
        cases = sorted(set(a) & set(b))
        groups = sorted({a[c][0] for c in cases}) + ["all"]
        print(f"\n{args.suite} {mode}: {args.tag_a} -> {args.tag_b}")
        print(f"  {'group':8} {'n':>4}  {'SP a':>7} {'SP b':>7} {'dSP':>8} {'TC a':>7} {'TC b':>7} {'dTC':>8}  "
              f"{'SP +/-':>8} {'p':>6}  {'time a':>7} {'time b':>7}")
        for g in groups:
            cs = [c for c in cases if g == "all" or a[c][0] == g]
            fail_a = sum(1 for c in cs if a[c][1] is None)
            fail_b = sum(1 for c in cs if b[c][1] is None)
            cs2 = [c for c in cs if a[c][1] is not None and b[c][1] is not None]
            if not cs2:
                continue
            n = len(cs2)
            spa = sum(a[c][1] for c in cs2) / n
            spb = sum(b[c][1] for c in cs2) / n
            tca = sum(a[c][2] for c in cs2) / n
            tcb = sum(b[c][2] for c in cs2) / n
            wins = sum(1 for c in cs2 if b[c][1] > a[c][1] + 1e-9)
            losses = sum(1 for c in cs2 if b[c][1] < a[c][1] - 1e-9)
            ta = sum(a[c][3] for c in cs)
            tb = sum(b[c][3] for c in cs)
            fails = f"  failed {fail_a}/{fail_b}" if fail_a or fail_b else ""
            print(f"  {g:8} {n:>4}  {spa:7.4f} {spb:7.4f} {spb - spa:+8.4f} {tca:7.4f} {tcb:7.4f} {tcb - tca:+8.4f}  "
                  f"{wins:>3}/{losses:<4} {sign_test(wins, losses):6.3f}  {ta:7.1f} {tb:7.1f}{fails}")


def setup(args):
    build = os.path.join(ROOT, "build", "bali_score_src")
    shutil.rmtree(build, ignore_errors=True)
    shutil.copytree(BALI_SRC, build, ignore=shutil.ignore_patterns("expat-*", "*.o", "bali_score"))
    util = os.path.join(build, "util.c")
    with open(util) as f:
        text = f.read()
    # gets() is gone from current C libraries; it only reads interactive answers
    text = text.replace("gets(outstr);", "if(!fgets(outstr,1000,stdin))outstr[0]=0;")
    with open(util, "w") as f:
        f.write(text)
    srcs = [os.path.join(build, s) for s in ("readxml.c", "init.c", "util.c", "bali_score.c")]
    subprocess.run(["cc", "-std=gnu89", "-O2", "-w", "-o", BALI] + srcs + ["-lexpat", "-lm"], check=True)
    print(f"built {BALI}")


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("setup")
    r = sub.add_parser("run")
    r.add_argument("--tag", required=True)
    r.add_argument("--suite", default="balibase", choices=["balibase", "homfam"])
    r.add_argument("--modes", default="fftns2,fftnsi,linsi")
    r.add_argument("--binary", default=NEW)
    r.add_argument("--filter", default=".")
    r.add_argument("--max-seqs", type=int, default=0)
    r.add_argument("--thread", type=int, default=1)
    r.add_argument("--timeout", type=int, default=3600)
    r.add_argument("-j", type=int, default=os.cpu_count())
    c = sub.add_parser("compare")
    c.add_argument("tag_a")
    c.add_argument("tag_b")
    c.add_argument("--suite", default="balibase", choices=["balibase", "homfam"])
    c.add_argument("--modes", default=",".join(MODES))
    a = ap.parse_args()
    {"setup": setup, "run": run, "compare": compare}[a.cmd](a)


if __name__ == "__main__":
    main()
