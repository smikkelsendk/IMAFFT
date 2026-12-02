#!/usr/bin/env python3
"""Simulated families with a known true alignment, for cases the real
benchmarks do not cover (e.g. sequences longer than 30 kb, where the
linear-memory aligner runs).

  python3 -I tools/simbench.py run --tag NAME [--binary PATH] [--cases N]
        [--len L] [--nseq N] [--dna] [--sub S] [--indel I] [--seed S]
        [--args "..."] [-j JOBS]

Each case: a random root sequence evolves down a random binary tree
(substitutions, insertions and deletions of 1-10 residues per branch;
--frag: all but the first sequence cut to a random window);
the true alignment follows every residue back to its root column (an
inserted residue gets a column of its own).  The alignment is scored
like HomFam in qualbench.py (SP: fraction of true residue pairs
reproduced, TC: fraction of true columns with two or more residues
reproduced exactly).  Inputs, truth and outputs go to bench/sim/.
"""
import argparse
import concurrent.futures
import os
import random
import subprocess
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import qualbench  # noqa: E402

ROOT = qualbench.ROOT
SIM = os.path.join(ROOT, "bench", "sim")
AA = "ARNDCQEGHILKMFPSTWYV"
NT = "ACGT"


def evolve(rng, alpha, nseq, length, sub, indel):
    """sequences as lists of (residue, column key); a key orders the true
    alignment's columns: an inserted run gets keys between its neighbours'"""
    root = [(rng.choice(alpha), float(i + 1)) for i in range(length)]
    end = float(length + 1)
    pool = [root]
    while len(pool) < nseq:
        parent = pool.pop(rng.randrange(len(pool)))
        for _ in range(2):
            child = []
            i = 0
            while i <= len(parent):
                nextkey = parent[i][1] if i < len(parent) else end
                r = rng.random()
                if i < len(parent) and r < indel / 2:   # deletion of 1-10 residues
                    i += rng.randint(1, 10)
                    continue
                if r < indel:                          # insertion before parent[i]
                    prevkey = child[-1][1] if child else 0.0
                    m = rng.randint(1, 10)
                    for k in range(m):
                        child.append((rng.choice(alpha), prevkey + (nextkey - prevkey) * (k + 1) / (m + 1)))
                if i < len(parent):
                    c, key = parent[i]
                    child.append((rng.choice(alpha) if rng.random() < sub else c, key))
                i += 1
            if not child:
                child = [(rng.choice(alpha), end / 2)]
            pool.append(child)
    return pool[:nseq]


def true_alignment(seqs):
    cols = sorted({key for s in seqs for _, key in s})
    index = {c: k for k, c in enumerate(cols)}
    rows = []
    for s in seqs:
        row = ["-"] * len(cols)
        for c, key in s:
            row[index[key]] = c
        rows.append("".join(row))
    return rows


def make_case(args, k):
    rng = random.Random(args.seed * 100003 + k)
    alpha = NT if args.dna else AA
    seqs = evolve(rng, alpha, args.nseq, args.len, args.sub, args.indel)
    if args.frag:
        # all but the first sequence: a random window of lo..hi residues
        lo, hi = map(int, args.frag.split(","))
        for i in range(1, len(seqs)):
            w = min(len(seqs[i]), rng.randint(lo, hi))
            start = rng.randint(0, len(seqs[i]) - w)
            seqs[i] = seqs[i][start:start + w]
    names = [f"s{i}" for i in range(len(seqs))]
    d = os.path.join(SIM, args.set)
    os.makedirs(d, exist_ok=True)
    inp = os.path.join(d, f"case{k}.fa")
    truth = os.path.join(d, f"case{k}.true.fa")
    if not os.path.exists(inp):
        with open(inp, "w") as f:
            for n, s in zip(names, seqs):
                f.write(f">{n}\n{''.join(c for c, _ in s)}\n")
        with open(truth, "w") as f:
            for n, r in zip(names, true_alignment(seqs)):
                f.write(f">{n}\n{r}\n")
    return inp, truth


def run_case(args, k):
    inp, truth = make_case(args, k)
    outdir = os.path.join(SIM, args.set, args.tag)
    os.makedirs(outdir, exist_ok=True)
    out = os.path.join(outdir, f"case{k}.fa")
    t0 = time.time()
    with open(out, "wb") as f:
        p = subprocess.run([args.binary, "--quiet"] + args.args.split() + [inp], stdout=f, stderr=subprocess.DEVNULL)
    secs = time.time() - t0
    if p.returncode:
        return k, None, secs
    tn, ts = qualbench.read_fasta(truth)
    on, os_ = qualbench.read_fasta(out)
    return k, qualbench.score_pairs(tn, ts, dict(zip(on, os_))), secs


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    r.add_argument("--tag", required=True)
    r.add_argument("--binary", default=qualbench.NEW)
    r.add_argument("--cases", type=int, default=10)
    r.add_argument("--len", type=int, default=300)
    r.add_argument("--nseq", type=int, default=20)
    r.add_argument("--dna", action="store_true")
    r.add_argument("--sub", type=float, default=0.3)
    r.add_argument("--indel", type=float, default=0.02)
    r.add_argument("--seed", type=int, default=1)
    r.add_argument("--frag", default="", help="MIN,MAX: sequences 2.. cut to a random window of that many residues")
    r.add_argument("--args", default="")
    r.add_argument("-j", type=int, default=os.cpu_count())
    a = ap.parse_args()
    a.set = f"{'nt' if a.dna else 'aa'}_n{a.nseq}_l{a.len}_s{a.sub}_i{a.indel}_seed{a.seed}" + (f"_frag{a.frag.replace(',', '-')}" if a.frag else "")
    with concurrent.futures.ThreadPoolExecutor(a.j) as ex:
        res = sorted(ex.map(lambda k: run_case(a, k), range(a.cases)))
    for k, s, secs in res:
        print(f"case{k}\t" + ("failed" if s is None else f"{s[0]:.4f}\t{s[1]:.4f}") + f"\t{secs:.1f}s")
    ok = [s for _, s, _ in res if s]
    if ok:
        print(f"{a.tag} {a.set} {a.args!r}: SP {sum(s[0] for s in ok) / len(ok):.4f} "
              f"TC {sum(s[1] for s in ok) / len(ok):.4f} ({len(ok)}/{len(res)})")


if __name__ == "__main__":
    main()
