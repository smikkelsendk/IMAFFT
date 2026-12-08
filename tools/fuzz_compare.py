#!/usr/bin/env python3
"""Randomised comparison of imafft against upstream MAFFT.

  python3 -I tools/fuzz_compare.py [-n CASES] [-s SEED] [-j JOBS] [--options SET] [--thread N]

Generates random inputs (protein or nucleotide, varying size, divergence,
length, input gaps, short sequences) and random option combinations from
the chosen SET, runs both programs and reports any difference in stdout or
exit status.  --oracle self compares imafft with its own --thread 0 run
instead of upstream (for imafft's deliberate departures).  imafft refuses some input upstream accepts (status 2, no
output; see src/validate.h): such a case counts as REJECT, not DIFF, and
its reason is printed.  With --thread N, imafft (only) runs with --thread N: its
output must not depend on the thread count.  Failing inputs are kept in build/fuzz/ for reproduction.

Upstream's results are cached in build/fuzz_cache/ (keyed on the input,
the --add input and the options), so rerunning a seed only runs imafft:
`make quick` uses fixed seeds for that reason.  --no-cache bypasses it.
"""
import argparse
import concurrent.futures
import hashlib
import os
import random
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
REF = os.path.join(ROOT, "ref", "bin", "mafft")
NEW = os.environ.get("IMAFFT", os.path.join(ROOT, "build", "imafft"))
if not os.path.exists(NEW) and os.path.exists(NEW + ".exe"):   # Windows
    NEW += ".exe"
OUT = os.environ.get("FUZZ_OUT", os.path.join(ROOT, "build", "fuzz"))
CACHE = os.path.join(ROOT, "build", "fuzz_cache")
TIMEOUT = 600
NEW_EXTRA = []   # --thread N for imafft only
USE_CACHE = [True]
SELF_ORACLE = [False]   # --oracle self: imafft --thread 0 is the reference
EXPORT = [None]   # --export DIR: write cached cases as a standalone test bundle
CACHE_ONLY = [False]   # --cache-only: never run the oracle (other platforms)
PACK = [None]          # --pack FILE: append the cache stems used, one per line
MAX_SIZE = [0]   # --max-size: skip cases with more residues than this

AA = "ARNDCQEGHILKMFPSTWYV"
NT = "ACGT"

OPTION_SETS = {
    # options imafft supports in milestone 1
    "m1": [
        [], ["--retree", "1"], ["--retree", "2"], ["--retree", "3"], ["--nofft"],
        ["--fft"], ["--6merpair"],
        ["--bl", "30"], ["--bl", "45"], ["--bl", "80"], ["--bl", "100"],
        ["--jtt", "100"], ["--tm", "250"], ["--kimura", "1"], ["--kappa", "4"],
        ["--op", "2.5"], ["--op", "0.5"], ["--ep", "0.3"], ["--exp", "0.1"],
        ["--fmodel"], ["--nwildcard"], ["--averagelinkage"], ["--minimumlinkage"],
        ["--mixedlinkage", "0.5"], ["--unweight"], ["--leavegappyregion"],
        ["--amino"], ["--nuc"], ["--reorder"], ["--clustalout"], ["--phylipout"],
        ["--linelength", "-1"], ["--linelength", "80"],
    ],
}
# milestone 2: iterative refinement, combined with the M1 options
OPTION_SETS["m2"] = OPTION_SETS["m1"]
# milestone 3: L/G/E-INS-1/i, with the M1 options and the pairwise-stage gap parameters
OPTION_SETS["m3"] = OPTION_SETS["m1"] + [
    ["--lop", "-3.0"], ["--lep", "0.2"], ["--lexp", "-0.2"], ["--LOP", "-4.0"], ["--LEXP", "-0.1"],
    ["--gop", "-1.0"], ["--gep", "0.3"], ["--gexp", "-0.05"],
    ["--gep", "1.0"],   # negative pair scores: stale/crashing guide trees upstream
]
# local/genaf gap parameters of either sign (a positive --lop once broke the vector fill)
OPTION_SETS["m3gap"] = OPTION_SETS["m3"] + [
    ["--lop", "1.0"], ["--lop", "0.5"], ["--lop", "0"], ["--lop", "-0.5"], ["--lexp", "0.1"], ["--lexp", "0"],
    ["--lep", "-0.2"], ["--lep", "0"],
]
# milestone 4: --adjustdirection*, --anysymbol/--preservecase, --auto (with M3 options)
OPTION_SETS["m4dir"] = OPTION_SETS["m3"] + [["--localpair"], ["--globalpair"], ["--maxiterate", "2"],
                                           ["--anysymbol"], ["--preservecase"]]
OPTION_SETS["m4any"] = OPTION_SETS["m3"] + [["--localpair"], ["--genafpair"], ["--maxiterate", "2"],
                                           ["--adjustdirection"]]
OPTION_SETS["m4auto"] = OPTION_SETS["m3"] + [["--anysymbol"], ["--adjustdirection"]]
# --add: options combined with adding sequences to an existing alignment
OPTION_SETS["m4add"] = OPTION_SETS["m1"] + [["--keeplength"], ["--keeplength"], ["--anysymbol"],
                                           ["--adjustdirection"], ["--retree", "1"],
                                           ["--maxiterate", "2"], ["--maxiterate", "1000"], ["--retree", "0"]]
# --addfragments / --addfull / --addlong (multipair); --6merpair would select
# the ktuple variant, which imafft does not support yet
OPTION_SETS["m4frag"] = [x for x in OPTION_SETS["m1"] if x != ["--6merpair"]] + [
    ["--keeplength"], ["--keeplength"], ["--anysymbol"], ["--adjustdirection"], ["--multipair"],
    ["--lop", "-3.0"], ["--lexp", "-0.2"], ["--lep", "0.2"]]
# milestone 5: --parttree / --dpparttree (splittbfast), with the M1 options
OPTION_SETS["m5"] = OPTION_SETS["m1"] + [
    ["--partsize", "3"], ["--partsize", "5"], ["--partsize", "10"], ["--partsize", "1"],
    ["--groupsize", "2"], ["--groupsize", "3"], ["--groupsize", "10"], ["--groupsize", "1"],
    ["--anysymbol"], ["--adjustdirection"], ["--maxiterate", "1"], ["--retree", "0"],
    ["--inputorder"], ["--reorder"]]
# M8: the compact ("very compact") guide tree of --large / --memsavetree
OPTION_SETS["m8large"] = OPTION_SETS["m1"] + [
    ["--anysymbol"], ["--adjustdirection"], ["--maxiterate", "2"], ["--inputorder"], ["--reorder"]]
# M8: --retree 0 (guide tree only) with every strategy.  --large is left out
# of the sets with pair options (that combination is refused); m8large has it
OPTION_SETS["m8retree"] = OPTION_SETS["m3"] + [
    ["--localpair"], ["--globalpair"], ["--genafpair"], ["--auto"],
    ["--maxiterate", "2"], ["--anysymbol"], ["--adjustdirection"], ["--reorder"], ["--reorder"]]
# M8: --treeout (the .tree file is compared) with the strategies that support it
OPTION_SETS["m8treeout"] = OPTION_SETS["m3"] + [
    ["--localpair"], ["--globalpair"], ["--genafpair"], ["--auto"], ["--retree", "0"],
    ["--maxiterate", "2"], ["--maxiterate", "1000"], ["--anysymbol"], ["--adjustdirection"], ["--reorder"]]
# M8: --aamatrix (user-defined matrices from tests/data)
OPTION_SETS["m8aamatrix"] = OPTION_SETS["m3"] + [
    ["--localpair"], ["--globalpair"], ["--genafpair"], ["--maxiterate", "2"], ["--auto"],
    ["--parttree"], ["--anysymbol"], ["--retree", "0"]]
# M8: --add with L/G/E-INS (tbfast), and --addfragments/--addfull/--addlong
# with --localpair (all pairs, addsingle without -d) or --6merpair
OPTION_SETS["m8addpair"] = OPTION_SETS["m3"] + [
    ["--keeplength"], ["--keeplength"], ["--anysymbol"], ["--adjustdirection"], ["--reorder"]]
OPTION_SETS["m8fragpair"] = OPTION_SETS["m3"] + [
    ["--keeplength"], ["--keeplength"], ["--anysymbol"], ["--adjustdirection"], ["--reorder"]]
# M8: --mapout (the <addfile>.map file is compared) with every way of adding
OPTION_SETS["m8mapout"] = OPTION_SETS["m3"] + [
    ["--localpair"], ["--localpair"], ["--globalpair"], ["--6merpair"], ["--anysymbol"],
    ["--adjustdirection"], ["--reorder"], ["--maxiterate", "2"]]
# M10: --merge (prealigned sub-MSAs and a table; see make_merge_input)
OPTION_SETS["m10merge"] = OPTION_SETS["m3"] + [
    ["--localpair"], ["--globalpair"], ["--genafpair"], ["--maxiterate", "2"], ["--maxiterate", "1000"],
    ["--auto"], ["--treeout"], ["--retree", "0"], ["--adjustdirection"], ["--anysymbol"], ["--reorder"]]
# M10: --add with --large / --memsavetree (the compact guide tree)
OPTION_SETS["m10largeadd"] = OPTION_SETS["m1"] + [["--keeplength"], ["--keeplength"], ["--anysymbol"],
                                                ["--adjustdirection"], ["--retree", "1"], ["--retree", "0"],
                                                ["--mapout"], ["--treeout"], ["--reorder"], ["--auto"]]
# M10: --unalignlevel (G-INS-1; the forced group picks the level)
OPTION_SETS["m10unalign"] = OPTION_SETS["m1"] + [
    ["--gop", "-1.0"], ["--gep", "0.3"], ["--gep", "1.0"], ["--gexp", "-0.05"], ["--anysymbol"], ["--adjustdirection"],
    ["--treeout"], ["--retree", "0"], ["--reorder"]]
# --addprofile (an aligned group added as one profile), progressive/refined
# and with the pair strategies (tbfast)
OPTION_SETS["m11profile"] = OPTION_SETS["m1"] + [
    ["--keeplength"], ["--mapout"], ["--anysymbol"], ["--adjustdirection"], ["--retree", "1"],
    ["--maxiterate", "2"], ["--maxiterate", "1000"], ["--retree", "0"], ["--treeout"], ["--large"],
    ["--auto"], ["--reorder"]]
OPTION_SETS["m11profilepair"] = OPTION_SETS["m3"] + [
    ["--keeplength"], ["--mapout"], ["--anysymbol"], ["--adjustdirection"], ["--treeout"],
    ["--retree", "0"], ["--reorder"]]
# one of these is added to every case of the set
FORCED = {
    "m10unalign": [["--globalpair", "--unalignlevel", u] + it for u in ("0.1", "0.3", "0.5", "0.8", "0.95", "1.0", "0", "0.0")
                   for it in ([], ["--maxiterate", "1000"], ["--maxiterate", "2"])]
                  + [["--globalpair", "--allowshift"] + it + u for it in ([], ["--maxiterate", "1000"], ["--maxiterate", "2"])
                     for u in ([], [], ["--unalignlevel", "0"], ["--unalignlevel", "0.3"])]
                  + [["--globalpair", "--shiftpenalty", sp, "--maxiterate", "2"] for sp in ("1.5", "5", "20", "0.5", "x")]
                  + [["--localpair", "--allowshift"], ["--genafpair", "--allowshift"], ["--allowshift"]]
                  + [["--localpair", "--unalignlevel", "0.5"], ["--globalpair", "--unalignlevel", "1.5"],
                     ["--unalignlevel", "0.5"], ["--auto", "--unalignlevel", "0.3"]],
    "m10largeadd": [["--large"], ["--memsavetree"]],
    "m8mapout": [["--mapout"]],
    "m8addpair": [[p] + it for p in ["--localpair", "--globalpair", "--genafpair"]
                  for it in [[], ["--maxiterate", "1000"], ["--maxiterate", "2"]]],
    "m8fragpair": [["--localpair"], ["--localpair"], ["--6merpair"]],
    "m8aamatrix": [["--aamatrix", os.path.join(ROOT, "tests", "data", f)]
                   for f in ("aamtx_square.txt", "aamtx_freq.txt", "aamtx_norescale.txt")],
    "m8treeout": [["--treeout"]],
    "m8retree": [["--retree", "0"]],
    "m8large": [["--large"], ["--memsavetree"]],
    "m5": [["--parttree"], ["--parttree"], ["--dpparttree"]],
    "m4dir": [["--adjustdirection"], ["--adjustdirectionaccurately"]],
    "m4any": [["--anysymbol"], ["--preservecase"]],
    "m4auto": [["--auto"]],
    "m11profilepair": [[p] + it for p in ["--localpair", "--globalpair", "--genafpair"]
                       for it in [[], ["--maxiterate", "1000"], ["--maxiterate", "2"]]],
    "m3gap": [[p] + it for p in ["--localpair", "--localpair", "--genafpair"]
              for it in [[], ["--maxiterate", "1000"], ["--maxiterate", "2"]]],
    "m3": [[p] + it for p in ["--localpair", "--globalpair", "--genafpair"]
           for it in [[], ["--maxiterate", "1000"], ["--maxiterate", "2"], ["--maxiterate", "16"]]],
    "m2": [["--maxiterate", "1000"], ["--maxiterate", "1000"], ["--maxiterate", "2"],
           ["--maxiterate", "1"], ["--maxiterate", "5"], ["--maxiterate", "20"]],
}


def evolve(rng, alpha, nseq, length, sub, indel):
    root = [rng.choice(alpha) for _ in range(length)]
    pool = [root]
    while len(pool) < nseq:
        parent = pool.pop(rng.randrange(len(pool)))
        for _ in range(2):
            child = []
            for c in parent:
                r = rng.random()
                if r < indel / 2:
                    continue
                if r < indel:
                    child.extend(rng.choice(alpha) for _ in range(rng.randint(1, 5)))
                child.append(rng.choice(alpha) if rng.random() < sub else c)
            pool.append(child or [rng.choice(alpha)])
    rng.shuffle(pool)
    return ["".join(s) for s in pool[:nseq]]


COMP = str.maketrans("ACGTUacgtuRYKMrykmBDHVbdhv", "TGCAAtgcaaYRMKyrmkVHDBvhdb")
ODD = "BZJOU*.@#1$~xX?"


def make_input(rng, optset="m1"):
    nuc = rng.random() < (0.85 if optset == "m4dir" else 0.4)
    alpha = NT if nuc else AA
    nseq = rng.choice([2, 3, 4, 5, 8, 13, 20, 40, 75])
    if optset in ("m5", "m8large"):
        nseq = rng.choice([2, 3, 5, 8, 20, 40, 75, 120, 250])
    length = rng.choice([5, 12, 40, 100, 300, 800] + ([2500] if nseq < 10 else []))
    seqs = evolve(rng, alpha, nseq, length, rng.uniform(0.02, 0.5), rng.uniform(0.0, 0.06))
    if optset in ("m5", "m8large") and rng.random() < 0.3:  # identical sequences
        for _ in range(rng.randint(1, nseq)):
            seqs[rng.randrange(nseq)] = seqs[rng.randrange(nseq)]
    out = []
    for i, s in enumerate(seqs):
        if rng.random() < 0.1:
            s = s.lower()
        if rng.random() < 0.1:  # pre-existing gaps
            s = "".join(c + ("-" if rng.random() < 0.05 else "") for c in s)
        if nuc and rng.random() < 0.05:
            s = s[:3] + "N" + s[4:]
        if not nuc and rng.random() < 0.05:
            s = s[:3] + "X" + s[4:]
        if optset.startswith("m4") and nuc and rng.random() < 0.3:  # reverse complement
            s = s.translate(COMP)[::-1]
            if rng.random() < 0.3:
                s = s.replace("T", "U").replace("t", "u")
        if optset in ("m4any", "m4auto") and rng.random() < 0.3:  # unusual symbols
            s = "".join(rng.choice(ODD) if rng.random() < 0.03 else c for c in s)
        name = f"s{i} random title {rng.randint(0, 999)}"
        if (optset.startswith("m4") or optset in ("m5", "m8treeout")) and rng.random() < 0.05:
            name = "long" * rng.randint(60, 70)
        if optset == "m8treeout" and rng.random() < 0.3:  # characters the tree labels filter
            name = "".join(rng.choice("ab_Z9/=-{}();:,. |[]'*_oe_") for _ in range(rng.randint(1, 30)))
        width = rng.choice([60, 70, 1000])
        out.append(">" + name + "\n" + "\n".join(s[j:j + width] for j in range(0, len(s), width)) + "\n")
    return "".join(out)


def make_add_input(rng):
    """An existing alignment (equal lengths, gap runs, some all-gap columns)
    and new unaligned sequences derived from the same root."""
    nuc = rng.random() < 0.4
    alpha = NT if nuc else AA
    length = rng.choice([10, 40, 100, 300, 800])
    root = [rng.choice(alpha) for _ in range(length)]
    norg = rng.choice([1, 2, 3, 5, 10, 25])
    nadd = rng.choice([1, 1, 2, 3, 6, 15])
    sub, gap = rng.uniform(0.02, 0.4), rng.uniform(0.0, 0.3)
    base = []
    for i in range(norg):
        row, inrun = [], False
        for c in root:
            inrun = rng.random() < (0.7 if inrun else gap / 4)
            row.append("-" if inrun else (rng.choice(alpha) if rng.random() < sub else c))
        base.append(row)
    for _ in range(rng.randint(0, 3)):  # all-gap columns
        k = rng.randrange(len(root) + 1)
        for row in base:
            row.insert(k, "-")
    adds = evolve(rng, alpha, nadd, length, sub, rng.uniform(0.0, 0.08))
    if rng.random() < 0.3:  # fragments
        adds = [a[rng.randrange(len(a)):][:rng.randint(3, 60)] or a for a in adds]
    width = rng.choice([60, 1000])

    def fasta(name, s):
        return ">" + name + "\n" + "\n".join(s[j:j + width] for j in range(0, len(s), width)) + "\n"
    org = "".join(fasta(f"base{i} t", "".join(r)) for i, r in enumerate(base))
    new = "".join(fasta(f"new{i}", a) for i, a in enumerate(adds))
    if rng.random() < 0.2:
        new = "\n" + new.replace("\n>", "\n\n>")  # empty lines are dropped
    return org, new


def make_profile_input(rng):
    """An existing alignment and an aligned profile (--addprofile).  The
    profile's group root is the base root with few or many substitutions
    or unrelated, so it is sometimes not a cluster of the guide tree
    (upstream stops with exit 1).  Sometimes a profile row is not aligned."""
    nuc = rng.random() < 0.4
    alpha = NT if nuc else AA
    length = rng.choice([10, 40, 100, 300, 800])
    root = [rng.choice(alpha) for _ in range(length)]
    sub, gap = rng.uniform(0.02, 0.4), rng.uniform(0.0, 0.3)

    def group(groot, n, s):
        rows = []
        for _ in range(n):
            row, inrun = [], False
            for c in groot:
                inrun = rng.random() < (0.7 if inrun else gap / 4)
                row.append("-" if inrun else (rng.choice(alpha) if rng.random() < s else c))
            rows.append(row)
        for _ in range(rng.randint(0, 3)):  # all-gap columns
            k = rng.randrange(len(groot) + 1)
            for row in rows:
                row.insert(k, "-")
        return ["".join(r) for r in rows]
    base = group(root, rng.choice([1, 2, 3, 5, 10, 25]), sub)
    d = rng.choice([0.0, 0.1, 0.3, 0.6, 1.0])
    proot = [rng.choice(alpha) if rng.random() < d else c for c in root]
    if rng.random() < 0.3:  # different length (indels against the base)
        proot = proot[rng.randrange(1 + len(proot) // 5):]
        proot += [rng.choice(alpha) for _ in range(rng.randint(0, 20))]
    prof = group(proot, rng.choice([1, 1, 2, 3, 5, 12]), sub / 2)
    if len(prof) > 1 and rng.random() < 0.03:  # not aligned
        prof[-1] = prof[-1][:-1]
    width = rng.choice([60, 1000])

    def fasta(name, s):
        return ">" + name + "\n" + "\n".join(s[j:j + width] for j in range(0, len(s), width)) + "\n"
    org = "".join(fasta(f"base{i} t", r) for i, r in enumerate(base))
    new = "".join(fasta(f"prof{i}", r) for i, r in enumerate(prof))
    return org, new


def make_merge_input(rng):
    """Sub-MSAs (aligned rows from a group root, gap runs, all-gap columns)
    and unaligned single sequences, shuffled, with the table for --merge.
    Some tables are malformed or name an unaligned group on purpose."""
    nuc = rng.random() < 0.4
    alpha = NT if nuc else AA
    length = rng.choice([10, 40, 100, 300, 800])
    root = [rng.choice(alpha) for _ in range(length)]
    sub, gap = rng.uniform(0.02, 0.4), rng.uniform(0.0, 0.3)
    rows, groups = [], []
    for g in range(rng.choice([1, 2, 2, 3, 4, 6])):
        groot = [rng.choice(alpha) if rng.random() < sub else c for c in root]
        size = rng.choice([1, 2, 2, 3, 5, 8])
        grows = []
        for _ in range(size):
            row, inrun = [], False
            for c in groot:
                inrun = rng.random() < (0.7 if inrun else gap / 4)
                row.append("-" if inrun else (rng.choice(alpha) if rng.random() < sub / 2 else c))
            grows.append(row)
        for _ in range(rng.randint(0, 3)):  # all-gap columns
            k = rng.randrange(len(groot) + 1)
            for row in grows:
                row.insert(k, "-")
        if size > 1 and rng.random() < 0.03:  # not aligned
            grows[-1] = grows[-1][:-1]
        grows = ["".join(r) for r in grows]
        if nuc and rng.random() < 0.3:  # the whole group reversed
            grows = [r.translate(COMP)[::-1] for r in grows]
        if rng.random() < 0.1:
            grows = [r.lower() for r in grows]
        groups.append([len(rows) + i for i in range(size)])
        rows += grows
    singles = evolve(rng, alpha, rng.choice([0, 1, 2, 4, 8]), length, sub, rng.uniform(0.0, 0.06))
    rows += singles
    order = list(range(len(rows)))
    rng.shuffle(order)
    pos = {old: new for new, old in enumerate(order)}
    width = rng.choice([60, 1000])
    text = "".join(">seq%d t\n" % pos[o] + "\n".join(rows[o][j:j + width] for j in range(0, len(rows[o]), width)) + "\n"
                   for o in order)
    lines = []
    for g in groups:
        nums = [pos[m] + 1 for m in g]
        rng.shuffle(nums)
        if rng.random() < 0.1:
            nums[0] = -nums[0]  # preserve all-gap columns
        lines.append(rng.choice([" ", "  ", "\t"]).join(map(str, nums)) + rng.choice(["", " ", " # comment"]))
    r = rng.random()
    if r < 0.02 and lines:
        lines.append(lines[0].split()[0])  # a sequence in two groups
    elif r < 0.04:
        lines.append(str(len(rows) + 1))  # no such sequence
    elif r < 0.05:
        lines.append("1 x 2")  # format error
    if rng.random() < 0.1:
        lines.insert(0, "# table")
    if rng.random() < 0.1:
        lines.insert(rng.randrange(len(lines) + 1), "")
    table = rng.choice(["\n", "\r\n"]).join(lines) + rng.choice(["\n", ""])
    return text, table


def run(cmd, errs=None):
    """(status, stdout); stderr goes to errs (a list) if given.  A <input>.tree file (--treeout) and an
    <addfile>.map file (--mapout) are appended to stdout and removed, so
    they are compared (and cached) too."""
    extra = [(cmd[-1] + ".tree", b"\n==TREE==\n")]
    extra += [(a + ".map", b"\n==MAP==\n") for a in cmd if a.endswith(".add.fa")]
    try:
        p = subprocess.run(cmd, capture_output=True, timeout=TIMEOUT)
    except subprocess.TimeoutExpired:
        return "timeout", b""
    out = p.stdout
    if errs is not None:
        errs.append(p.stderr)
    for path, tag in extra:
        if os.path.exists(path):
            with open(path, "rb") as f:
                out += tag + f.read()
            os.remove(path)
    return p.returncode, out


def ref_run(opts, text, addtext, cmd):
    """The oracle's (status, stdout), cached on disk."""
    if not USE_CACHE[0]:
        return run(cmd)
    def key(o):
        h = hashlib.sha1(repr(o).encode() + b"\0" + text.encode() + b"\0" + addtext.encode())
        return os.path.join(CACHE, h.hexdigest())
    # the key does not depend on where the checkout is (add/merge/matrix file paths)
    def portable(a):
        for prefix, tag in ((OUT, "@OUT@"), (ROOT, "@ROOT@")):
            if a.startswith(prefix + os.sep):
                return tag + a[len(prefix):].replace(os.sep, "/")
        return a
    stem = key([portable(a) for a in opts])
    for s in (stem, key(opts)):   # key(opts): entries from before the change
        try:
            with open(s + ".rc") as f:
                rc = f.read().strip()
            with open(s + ".out", "rb") as f:
                res = (rc if rc == "timeout" else int(rc)), f.read()
        except FileNotFoundError:
            continue
        if s != stem:
            for ext in (".rc", ".out"):
                with open(s + ext, "rb") as f, open(stem + ext + ".tmp", "wb") as g:
                    g.write(f.read())
                os.replace(stem + ext + ".tmp", stem + ext)
        if PACK[0]:
            with open(PACK[0], "a") as f:
                f.write(os.path.basename(stem) + "\n")
        return res
    if CACHE_ONLY[0]:
        return "nocache", b""
    rc, out = run(cmd)
    os.makedirs(CACHE, exist_ok=True)
    with open(stem + ".out.tmp", "wb") as f:
        f.write(out)
    os.replace(stem + ".out.tmp", stem + ".out")
    with open(stem + ".rc.tmp", "w") as f:
        f.write(str(rc))
    os.replace(stem + ".rc.tmp", stem + ".rc")
    if PACK[0]:
        with open(PACK[0], "a") as f:
            f.write(os.path.basename(stem) + "\n")
    return rc, out


def export_case(name, opts, path, extra, ref):
    """Write the case to the bundle EXPORT[0] (see tools/mkbundle.py): its
    inputs to data/, upstream's stdout, .tree and .map to expected/, and a
    line `name|rc|treefile|mapfile|args` to cases.fuzz (paths relative to
    the bundle, '-' for none)."""
    d = EXPORT[0]
    rc, out = ref
    out, _, mp = out.partition(b"\n==MAP==\n") if b"\n==MAP==\n" in out else (out, None, None)
    out, _, tr = out.partition(b"\n==TREE==\n") if b"\n==TREE==\n" in out else (out, None, None)
    for ext, data in ((".out", out), (".tree", tr), (".map", mp)):
        if data is not None:
            with open(os.path.join(d, "expected", name + ext), "wb") as f:
                f.write(data)
    def local(a):
        if os.path.isabs(a) and os.path.exists(a):
            with open(a, "rb") as f, open(os.path.join(d, "data", os.path.basename(a)), "wb") as g:
                g.write(f.read())
            return "data/" + os.path.basename(a)
        return a
    args = [local(a) for a in opts + [path]]
    tree = args[-1] + ".tree"
    mapf = local(extra[1]) + ".map" if extra and extra[1].endswith(".add.fa") else "-"
    with open(os.path.join(d, "cases.fuzz"), "a") as f:
        f.write(f"{name}|{rc}|{tree}|{mapf}|{' '.join(args)}\n")


def one(case):
    idx, seed, optset = case
    rng = random.Random(seed)
    extra = []
    addtext = ""
    if optset in ("m4add", "m4frag", "m8addpair", "m8fragpair", "m8mapout", "m10largeadd"):
        text, addtext = make_add_input(rng)
        addpath = os.path.join(OUT, f"{optset}_{seed}.add.fa")
        with open(addpath, "w") as f:
            f.write(addtext)
        addopt = ("--add" if optset in ("m4add", "m8addpair", "m10largeadd") else
                  rng.choice(["--add", "--addfragments", "--addfull", "--addlong"]) if optset == "m8mapout" else
                  rng.choice(["--addfragments", "--addfull", "--addlong"]))
        extra = [addopt, addpath]
    elif optset in ("m11profile", "m11profilepair"):
        text, addtext = make_profile_input(rng)
        addpath = os.path.join(OUT, f"{optset}_{seed}.add.fa")
        with open(addpath, "w") as f:
            f.write(addtext)
        extra = ["--addprofile", addpath]
    elif optset == "m10merge":
        text, addtext = make_merge_input(rng)
        tabpath = os.path.join(OUT, f"{optset}_{seed}.tab")
        with open(tabpath, "w", newline="") as f:
            f.write(addtext)
        extra = ["--merge", tabpath]
    else:
        text = make_input(rng, optset)
    opts = []
    for _ in range(rng.choice([0, 1, 1, 2, 3])):
        opts += rng.choice(OPTION_SETS[optset])
    if optset in FORCED:
        opts += rng.choice(FORCED[optset])
    opts += extra
    if MAX_SIZE[0] and sum(len(l) for l in (text + addtext).splitlines()
                           if not l.startswith(">")) > MAX_SIZE[0]:
        return idx, True, opts, None, "big", None
    path = os.path.join(OUT, f"{optset}_{seed}.fa")   # unique across concurrent runs
    with open(path, "w") as f:
        f.write(text)
    if SELF_ORACLE[0]:
        # imafft's own single-threaded result; .tree/.map files are moved
        # into the output by run(), so the two runs do not see each other's
        ref = run([NEW, "--thread", "0"] + opts + [path])
    else:
        ref = ref_run(opts, text, addtext, [REF] + opts + [path])
    if ref[0] in ("timeout", "nocache"):  # too slow for the oracle / not in the cache
        os.remove(path)
        if extra:
            os.remove(extra[1])
        return idx, True, opts, path, ref[0], None
    if EXPORT[0]:
        mine = run([NEW] + opts + [path])
        if mine == (2, b""):   # refused by imafft's input checks: expect that
            ref = mine
        export_case(f"{optset}_{seed}", opts, path, extra, ref)
        os.remove(path)
        if extra:
            os.remove(extra[1])
        return idx, True, opts, path, ref[0], ref[0]
    errs = []
    new = run([NEW] + NEW_EXTRA + opts + [path], errs)
    ok = ref == new
    if new[0] == 2 and new[1] == b"":   # refused by imafft's input checks
        why = [l for l in errs[0].decode(errors="replace").splitlines() if l.startswith("imafft: ")]
        ok = "reject"
        new = (why[-1] if why else "(no imafft: message)",)
    if ok:
        os.remove(path)
        if extra:
            os.remove(extra[1])
    return idx, ok, opts, path, ref[0], new[0]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("-n", type=int, default=100)
    ap.add_argument("-s", type=int, default=1)
    ap.add_argument("-j", type=int, default=os.cpu_count())
    ap.add_argument("--options", default="m1", choices=sorted(OPTION_SETS))
    ap.add_argument("--thread", type=int, default=None)
    ap.add_argument("--oracle", choices=["upstream", "self"], default="upstream",
                    help="self: compare with imafft --thread 0 (thread determinism of imafft's own behaviour)")
    ap.add_argument("--no-cache", action="store_true", help="always run the oracle")
    ap.add_argument("--cache-only", action="store_true",
                    help="never run the oracle; cases not in the cache are skipped (other platforms)")
    ap.add_argument("--pack", default=None, help="append the cache entries used to this file")
    ap.add_argument("--cache", default=None, help="the oracle cache directory (default build/fuzz_cache)")
    ap.add_argument("--max-size", type=int, default=0,
                    help="skip cases with more residues than this (quick runs)")
    ap.add_argument("--export", default=None,
                    help="with --cache-only: write the cached cases to this test bundle directory")
    a = ap.parse_args()
    if a.export:
        EXPORT[0] = a.export
        a.cache_only = True
        a.j = 1   # cases.fuzz in case order
        for sub in ("data", "expected"):
            os.makedirs(os.path.join(a.export, sub), exist_ok=True)
    USE_CACHE[0] = not a.no_cache
    MAX_SIZE[0] = a.max_size
    CACHE_ONLY[0] = a.cache_only
    if a.cache:
        global CACHE
        CACHE = a.cache
    PACK[0] = a.pack
    if a.thread is not None:
        NEW_EXTRA[:] = ["--thread", str(a.thread)]
    SELF_ORACLE[0] = a.oracle == "self"
    os.makedirs(OUT, exist_ok=True)
    cases = [(i, a.s * 1000003 + i, a.options) for i in range(a.n)]
    fails = skipped = big = nocache = rejected = 0
    with concurrent.futures.ThreadPoolExecutor(a.j) as ex:
        for idx, ok, opts, path, rrc, nrc in ex.map(one, cases):
            if rrc == "big":
                big += 1
                continue
            if rrc == "nocache":
                nocache += 1
                continue
            if rrc == "timeout":
                skipped += 1
                print(f"SKIP case {idx}: oracle timed out ({' '.join(opts)})")
            if ok == "reject":
                rejected += 1
                print(f"REJECT case {idx}: {' '.join(opts)} (rc ref {rrc}): {nrc}")
                continue
            if not ok:
                fails += 1
                print(f"DIFF case {idx}: {' '.join(opts)} {path} (rc ref {rrc}, new {nrc})")
    n = a.n - big - nocache
    n -= rejected
    print(f"{n - fails - skipped}/{n - skipped} identical" + (f" ({skipped} skipped)" if skipped else "")
          + (f" ({rejected} refused by imafft's input checks)" if rejected else "")
          + (f" ({big} over --max-size)" if big else "")
          + (f" ({nocache} not in the cache)" if nocache else ""))
    sys.exit(1 if fails or (CACHE_ONLY[0] and nocache) else 0)


if __name__ == "__main__":
    main()
