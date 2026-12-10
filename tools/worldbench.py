#!/usr/bin/env python3
"""Real-world benchmarks: typical MAFFT jobs on public data.

  python3 -I tools/worldbench.py fetch
  python3 -I tools/worldbench.py run --bin NAME=PATH [--bin NAME=PATH ...]
        [--size quick|full] [--threads 0,8] [--cases REGEX] [--repeat N]
        [--timeout S]
  python3 -I tools/worldbench.py list

Each case is one common use of MAFFT (see CASES): SARS-CoV-2 genomes
(--auto, placement onto the reference with --keeplength --addfragments,
a few thousand genomes), bacterial 16S rRNA (FFT-NS-i), fungal ITS
(L-INS-i), mammalian mitochondrial genomes (G-INS-i), human protein
kinases, full length with their other domains (E-INS-i), a large protein
family (--auto, scored against its structural reference) and new
sequences added to a curated alignment (--add).

`fetch` downloads the data into bench/world/.  The sequences of each data
set are pinned by an accession list in tools/worldbench/<set>.acc (with
the sequence versions) and checked against tools/worldbench/sha256.txt.
When a list does not exist yet, `fetch` selects the sequences (the
queries in DATASETS; an even spread over the hits, see `spread`) and
writes it: commit the lists and sha256.txt so every later fetch gets the
same sequences.  The HomFam cases use bench/homfam (realbench.py fetch).

`run` aligns every case with every binary at each thread count and
prints wall time, CPU time (user + system) and peak memory; with
--repeat N the fastest of N runs is shown.  Outputs are kept in
bench/out/world/<name>/; the `same` column says which binaries gave the
same output.  The protein family case is also scored (SP/TC against the
HomFam structural reference, as qualbench.py).  `quick` sizes fit an
8 GB Raspberry Pi; `full` is for a workstation.  Results: a TSV in
bench/results/.
"""
import argparse
import hashlib
import json
import os
import re
import subprocess
import sys
import threading
import time
import urllib.parse
import urllib.request

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BENCH = os.path.join(ROOT, "bench")
WORLD = os.path.join(BENCH, "world")
PINS = os.path.join(ROOT, "tools", "worldbench")
SUMS = os.path.join(PINS, "sha256.txt")
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
UNIPROT = "https://rest.uniprot.org/uniprotkb/"
UA = {"User-Agent": "worldbench"}

SARS2_REF = "NC_045512.2"


def sars2_months():
    for y in range(2020, 2025):
        for m in range(1, 13):
            if (y, m) >= (2020, 3):
                yield y, m


# Data sets: how a new accession list is chosen (`query` hits, filtered,
# then `n` spread evenly over them).  Every case uses a subset of a set.
DATASETS = {
    # SARS-CoV-2 complete genomes, 200 per month of publication,
    # March 2020 to December 2024; at most 0.5 % N, other ambiguity
    # codes at most 30
    "sars2": dict(db="nuccore", n=6000, minlen=29700, maxlen=29950, maxn=150, maxamb=30,
                  queries=[f'txid2697049[Organism:noexp] AND "complete genome"[Title] AND 29700:29950[SLEN] '
                           f'AND ("{y}/{m:02d}/01"[PDAT] : "{y}/{m:02d}/{31 if m in (1, 3, 5, 7, 8, 10, 12) else 30 if m != 2 else 28}"[PDAT])'
                           for y, m in sars2_months()],
                  per_query=200),
    # the reference genome (Wuhan-Hu-1), the frame of --keeplength
    "sars2ref": dict(db="nuccore", fixed=[SARS2_REF]),
    # RefSeq 16S rRNA of bacteria (NCBI targeted loci, BioProject 33175)
    "16s": dict(db="nuccore", n=1000, minlen=1400, maxlen=1650, maxn=0, maxamb=5,
                queries=["33175[BioProject]"]),
    # RefSeq fungal ITS (NCBI targeted loci, BioProject 177353)
    "its": dict(db="nuccore", n=600, minlen=450, maxlen=900, maxn=0, maxamb=5,
                queries=["177353[BioProject]"]),
    # RefSeq complete mitochondrial genomes of mammals
    "mito": dict(db="nuccore", n=60, minlen=15500, maxlen=17500, maxn=50, maxamb=50,
                 queries=['Mammalia[Organism] AND mitochondrion[filter] AND refseq[filter] AND "complete genome"[Title]']),
    # human protein kinases (Pfam PF00069), Swiss-Prot, full length
    "kinase": dict(db="uniprot", n=200, minlen=250, maxlen=2000,
                   queries=["(xref:pfam-PF00069) AND (organism_id:9606) AND (reviewed:true)"]),
}

# Cases: data, MAFFT arguments, sequences per size (quick, full).  With
# `add`, the sequences of that set are added (option `addopt`) to the
# alignment or sequences of `data`.
CASES = [
    dict(name="sars2-50", what="50 SARS-CoV-2 genomes, --auto",
         data="sars2", args=["--auto"], n=(50, 50)),
    dict(name="sars2-place", what="SARS-CoV-2 genomes placed on the reference (Nextstrain style)",
         data="sars2ref", add="sars2", addopt="--addfragments",
         args=["--auto", "--keeplength"], n=(200, 2000)),
    dict(name="sars2-many", what="SARS-CoV-2 genomes at scale, --auto",
         data="sars2", args=["--auto"], n=(500, 4000)),
    dict(name="16s", what="bacterial 16S rRNA, FFT-NS-i",
         data="16s", args=["--retree", "2", "--maxiterate", "1000"], n=(200, 1000)),
    dict(name="its", what="fungal ITS, L-INS-i",
         data="its", args=["--localpair", "--maxiterate", "1000"], n=(100, 300)),
    dict(name="mito", what="mammalian mitochondrial genomes, G-INS-i",
         data="mito", args=["--globalpair", "--maxiterate", "1000"], n=(8, 25)),
    dict(name="kinase", what="human protein kinases, full length (multi-domain), E-INS-i",
         data="kinase", args=["--genafpair", "--ep", "0", "--maxiterate", "1000"], n=(40, 120)),
    dict(name="family", what="large protein family (HomFam), --auto; SP/TC vs structure",
         homfam=("glob", "ghf13"), args=["--auto"], score=True),
    dict(name="add", what="new sequences added to a curated alignment (HomFam), --add",
         homfam_add="Rhodanese", args=[], addopt="--add", n=(500, 4000)),
]


# ---------------------------------------------------------------- fetch

def get(url, data=None, tries=4):
    for k in range(tries):
        try:
            req = urllib.request.Request(url, data=data, headers=UA)
            with urllib.request.urlopen(req, timeout=600) as r:
                return r.read()
        except Exception as e:      # network hiccup: wait and retry
            if k == tries - 1:
                raise
            print(f"  retry ({e})", file=sys.stderr)
            time.sleep(5 * (k + 1))
    return b""


def ncbi(tool, **params):
    params["tool"] = "worldbench"
    time.sleep(0.4)                 # NCBI: at most 3 requests a second
    return get(EUTILS + tool + ".fcgi", urllib.parse.urlencode(params).encode())


def ncbi_search(term, retmax):
    accs, start = [], 0
    while True:
        r = json.loads(ncbi("esearch", db="nuccore", term=term, retmax=min(retmax - len(accs), 10000),
                            retstart=start, idtype="acc", retmode="json"))["esearchresult"]
        ids = r.get("idlist", [])
        accs += ids
        start += len(ids)
        if not ids or len(accs) >= min(retmax, int(r["count"])):
            return accs


def parse_fasta(text):
    recs, name, seq = [], None, []
    for line in text.splitlines():
        if line.startswith(">"):
            if name is not None:
                recs.append((name, "".join(seq)))
            name, seq = line[1:].split()[0], []
        elif name is not None:
            seq.append(line.strip())
    if name is not None:
        recs.append((name, "".join(seq)))
    return recs


def fetch_seqs(db, accs):
    """{accession: sequence} for accession.version list accs"""
    out = {}
    for i in range(0, len(accs), 200):
        part = accs[i:i + 200]
        if db == "nuccore":
            text = ncbi("efetch", db="nuccore", id=",".join(part), rettype="fasta", retmode="text").decode()
            recs = parse_fasta(text)
        else:
            text = get(UNIPROT + "accessions?" + urllib.parse.urlencode(
                {"accessions": ",".join(a.split(".")[0] for a in part), "format": "fasta"})).decode()
            # >sp|P00533|EGFR_HUMAN ... SV=2: the key is accession.SV
            recs = []
            for name, s in parse_fasta(text):
                acc = name.split("|")[1]
                m = re.search(r"SV=(\d+)", text[text.index(name):text.index(name) + 400])
                recs.append((f"{acc}.{m.group(1) if m else 1}", s))
        out.update(recs)
        print(f"  {len(out)}/{len(accs)}", file=sys.stderr)
    return out


def uniprot_search(query):
    text = get(UNIPROT + "stream?" + urllib.parse.urlencode({"query": query, "format": "fasta"})).decode()
    recs = []
    for block in text.split(">")[1:]:
        head, _, body = block.partition("\n")
        acc = head.split("|")[1]
        m = re.search(r"SV=(\d+)", head)
        recs.append((f"{acc}.{m.group(1) if m else 1}", body.replace("\n", "")))
    return recs


def spread(items, n):
    """n items spread evenly over items (all of them if fewer)"""
    if len(items) <= n:
        return list(items)
    return [items[(2 * k + 1) * len(items) // (2 * n)] for k in range(n)]


def usable(ds, s):
    s = s.upper()
    if not ds.get("minlen", 0) <= len(s) <= ds.get("maxlen", 10 ** 9):
        return False
    if ds["db"] == "uniprot":
        return True
    n = s.count("N")
    amb = len(s) - n - sum(s.count(c) for c in "ACGT")
    return n <= ds["maxn"] and amb <= ds["maxamb"]


def select(name, ds):
    """choose the accessions of a new data set; returns {acc: seq}"""
    if "fixed" in ds:
        return fetch_seqs(ds["db"], ds["fixed"])
    if ds["db"] == "uniprot":
        recs = sorted(uniprot_search(ds["queries"][0]))
        return dict(spread([r for r in recs if usable(ds, r[1])], ds["n"]))
    hits = []
    for q in ds["queries"]:
        got = ncbi_search(q, ds.get("per_query", 100000))
        print(f"  {name}: {len(got)} hits for {q[:70]}...", file=sys.stderr)
        hits += sorted(got) if "per_query" not in ds else got
    hits = list(dict.fromkeys(hits))
    # fetch twice what is needed, spread over the hits, and keep the usable
    cand = spread(hits, 2 * ds["n"])
    seqs = fetch_seqs(ds["db"], cand)
    good = [a for a in cand if a in seqs and usable(ds, seqs[a])]
    keep = spread(good, ds["n"])
    return {a: seqs[a] for a in keep}


def write_fasta(path, recs):
    with open(path + ".part", "w") as f:
        for n, s in recs:
            f.write(f">{n}\n")
            for i in range(0, len(s), 60):
                f.write(s[i:i + 60] + "\n")
    os.replace(path + ".part", path)


def sha256(path):
    with open(path, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def read_sums():
    sums = {}
    if os.path.exists(SUMS):
        with open(SUMS) as f:
            for line in f:
                h, n = line.split()
                sums[n] = h
    return sums


def fetch(args):
    os.makedirs(WORLD, exist_ok=True)
    os.makedirs(PINS, exist_ok=True)
    sums = read_sums()
    bad = []
    for name, ds in DATASETS.items():
        fa = os.path.join(WORLD, name + ".fa")
        pin = os.path.join(PINS, name + ".acc")
        if os.path.exists(fa) and name in sums and sha256(fa) == sums[name]:
            print(f"{name}: present")
            continue
        if os.path.exists(pin):
            with open(pin) as f:
                accs = [l.strip() for l in f if l.strip()]
            print(f"{name}: fetching {len(accs)} pinned sequences", file=sys.stderr)
            seqs = fetch_seqs(ds["db"], accs)
            missing = [a for a in accs if a not in seqs]
            if missing:
                sys.exit(f"{name}: {len(missing)} accessions not returned, e.g. {missing[:3]}")
        else:
            print(f"{name}: selecting a new set", file=sys.stderr)
            seqs = select(name, ds)
            accs = list(seqs)
            with open(pin, "w") as f:
                f.write("".join(a + "\n" for a in accs))
        write_fasta(fa, [(a, seqs[a].upper()) for a in accs])
        h = sha256(fa)
        if name in sums and sums[name] != h:
            bad.append(name)
            print(f"{name}: sha256 differs from tools/worldbench/sha256.txt (sequences changed upstream?)")
        sums.setdefault(name, h)
        print(f"{name}: {len(accs)} sequences")
    with open(SUMS, "w") as f:
        f.write("".join(f"{sums[n]}  {n}\n" for n in sorted(sums)))
    if bad:
        sys.exit(1)


# ---------------------------------------------------------------- inputs

def read_fasta(path):
    with open(path) as f:
        return parse_fasta(f.read())


def homfam_raw(fam, kind):
    return os.path.join(BENCH, "homfam", "raw", f"{fam}_{kind}.vie")


def case_inputs(case, size):
    """[main input, add file or None] for a case, written to bench/world/in/"""
    d = os.path.join(WORLD, "in")
    os.makedirs(d, exist_ok=True)
    k = 0 if size == "quick" else 1
    name = f"{case['name']}-{size}"
    main = os.path.join(d, name + ".fa")
    add = None
    if "homfam" in case:
        fam = case["homfam"][k]
        return os.path.join(BENCH, "homfam", "inputs", fam + ".fa"), None, fam
    if "homfam_add" in case:
        fam = case["homfam_add"]
        ref = [(n, s.replace(".", "-").upper()) for n, s in read_fasta(homfam_raw(fam, "ref"))]
        # upstream MAFFT rejects U (selenocysteine) and other rare letters
        test = [(n, s) for n, s in read_fasta(homfam_raw(fam, "test-only"))
                if not set(s.upper()) & set("UOJ")]
        new = spread(test, case["n"][k])
        add = os.path.join(d, name + ".add.fa")
        if not os.path.exists(add):
            write_fasta(main, ref)
            write_fasta(add, new)
        return main, add, fam
    # made once, so a copy of bench/world/in/ is enough on another machine
    if "add" in case:
        add = os.path.join(d, name + ".add.fa")
        if not os.path.exists(add):
            write_fasta(main, read_fasta(os.path.join(WORLD, case["data"] + ".fa")))
            write_fasta(add, spread(read_fasta(os.path.join(WORLD, case["add"] + ".fa")), case["n"][k]))
        return main, add, None
    if not os.path.exists(main):
        write_fasta(main, spread(read_fasta(os.path.join(WORLD, case["data"] + ".fa")), case["n"][k]))
    return main, None, None


def describe(path):
    recs = read_fasta(path)
    return len(recs), sum(len(s) for _, s in recs) // max(len(recs), 1)


# ---------------------------------------------------------------- run

def run_measured(argv, stdout, timeout):
    """(exit status or None after the timeout, wall s, CPU s, peak RSS MiB)

    The peak memory comes from /usr/bin/time: a child starts with its
    parent's peak, which here holds the input data."""
    t0 = time.time()
    rssf = os.path.join(WORLD, ".rss")
    p = subprocess.Popen(["/usr/bin/time", "-q", "-o", rssf, "-f", "%M"] + argv,
                         stdin=subprocess.DEVNULL, stdout=stdout, stderr=subprocess.DEVNULL)
    killed = []
    timer = threading.Timer(timeout, lambda: (killed.append(1), p.kill()))
    timer.start()
    try:
        _, status, ru = os.wait4(p.pid, 0)
    finally:
        timer.cancel()
    p.returncode = os.waitstatus_to_exitcode(status)
    try:
        with open(rssf) as f:
            rss = int(f.read().split()[-1]) / 1024.0
    except (OSError, ValueError, IndexError):
        rss = float("nan")
    return (None if killed else p.returncode), time.time() - t0, ru.ru_utime + ru.ru_stime, rss


def score(fam, out):
    sys.path.insert(0, os.path.join(ROOT, "tools"))
    import qualbench
    names, seqs = qualbench.read_fasta(out)
    test = dict(zip(names, seqs))
    rn, rs = qualbench.read_fasta(homfam_raw(fam, "ref"))
    if any(n not in test for n in rn):
        return None
    return qualbench.score_pairs(rn, [s.upper() for s in rs], test)


def run(args):
    bins = []
    for b in args.bin:
        name, _, path = b.partition("=")
        if not path or not os.path.exists(path):
            sys.exit(f"--bin {b}: give NAME=PATH of an existing binary")
        bins.append((name, os.path.abspath(path)))
    threads = [int(t) for t in args.threads.split(",")]
    cases = [c for c in CASES if re.search(args.cases, c["name"])]
    os.makedirs(os.path.join(BENCH, "results"), exist_ok=True)
    tsv_path = os.path.join(BENCH, "results", time.strftime("%Y%m%d-%H%M%S") + f"-world-{args.size}.tsv")
    tsv = open(tsv_path, "w")
    tsv.write("case\tnseq\tavglen\tbinary\tthreads\tstatus\twall_s\tcpu_s\trss_MiB\tsame_as\tSP\tTC\n")
    print(f"{'case':<13}{'nseq':>6}{'len':>7} {'binary':<10}{'thr':>4}{'wall s':>9}{'cpu s':>9}{'MiB':>7}  same/quality",
          flush=True)
    for case in cases:
        try:
            main, add, fam = case_inputs(case, args.size)
        except FileNotFoundError as e:
            print(f"{case['name']:<13}  missing input ({e.filename}): run fetch", flush=True)
            continue
        n, ln = describe(add or main)
        for t in threads:
            outs = {}
            for name, path in bins:
                d = os.path.join(BENCH, "out", "world", name)
                os.makedirs(d, exist_ok=True)
                out = os.path.join(d, f"{case['name']}-{args.size}.t{t}.fa")
                argv = [path, "--thread", str(t)] + case["args"]
                if add:
                    argv += [case.get("addopt", "--add"), add]
                argv.append(main)
                best = None
                for _ in range(args.repeat):
                    with open(out, "wb") as f:
                        r = run_measured(argv, f, args.timeout)
                    if best is None or (r[0] == 0 and r[1] < best[1]):
                        best = r
                st, wall, cpu, rss = best
                h = sha256(out) if st == 0 else None
                same = next((o for o, oh in outs.items() if oh == h), "") if h else ""
                outs[name] = h
                qual = ""
                sp = tc = ""
                if case.get("score") and st == 0:
                    s = score(fam, out)
                    if s:
                        sp, tc = f"{s[0]:.4f}", f"{s[1]:.4f}"
                        qual = f"SP {s[0]:.3f} TC {s[1]:.3f}"
                status = "ok" if st == 0 else "timeout" if st is None else f"exit {st}"
                shown = (f"= {same}" if same else "") + (" " if same and qual else "") + qual
                if st != 0:
                    shown = status
                print(f"{case['name']:<13}{n:>6}{ln:>7} {name:<10}{t:>4}{wall:>9.2f}{cpu:>9.2f}{rss:>7.0f}  {shown}",
                      flush=True)
                tsv.write(f"{case['name']}\t{n}\t{ln}\t{name}\t{t}\t{status}\t{wall:.3f}\t{cpu:.3f}\t{rss:.1f}"
                          f"\t{same}\t{sp}\t{tc}\n")
                tsv.flush()
    tsv.close()
    print(f"\nresults: {os.path.relpath(tsv_path, ROOT)}")


def list_cases(args):
    for c in CASES:
        sizes = "" if "n" not in c else f"  quick {c['n'][0]}, full {c['n'][1]}"
        print(f"{c['name']:<13}{c['what']}{sizes}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("fetch")
    sub.add_parser("list")
    r = sub.add_parser("run")
    r.add_argument("--bin", action="append", required=True, help="NAME=PATH (repeat; the first is the baseline)")
    r.add_argument("--size", choices=["quick", "full"], default="quick")
    r.add_argument("--threads", default="0")
    r.add_argument("--cases", default=".")
    r.add_argument("--repeat", type=int, default=1)
    r.add_argument("--timeout", type=float, default=7200)
    args = ap.parse_args()
    if args.cmd == "fetch":
        fetch(args)
    elif args.cmd == "list":
        list_cases(args)
    else:
        run(args)


if __name__ == "__main__":
    main()
