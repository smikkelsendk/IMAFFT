#!/usr/bin/env python3
"""Real-data harness: upstream MAFFT vs imafft on BAliBASE 3 and HomFam.

  python3 -I tools/realbench.py fetch
  python3 -I tools/realbench.py run [--suite balibase|homfam] [--modes M,..]
        [--threads 0,16] [--filter REGEX] [--min-seqs N] [--max-seqs N]
        [--ins-max-seqs N] [--timeout S] [-j JOBS] [--no-time]

`fetch` downloads both datasets into the git-ignored bench/ directory:
BAliBASE 3.0 (lbgi.fr; every BB/BBS *.tfa is one input) and HomFam
(the 2011 files of Zenodo record 3899933; clustal.org refuses scripts).
A HomFam input is the family's reference sequences, without gaps,
followed by its test sequences.

`run` aligns every input in every mode with upstream (`ref/bin/mafft
--thread 0`) and with imafft for each thread count in --threads, checks
that every imafft output equals upstream byte for byte (stdout and exit
status) and prints wall time and peak memory (max RSS over the process
and its children).  Upstream results are cached in bench/out/ref/ (keyed
on the input's contents and the mode's arguments), so a rerun after a
imafft change only runs imafft.  Each run appends a TSV to bench/results/.

Timings are only meaningful with -j 1 and an otherwise idle machine; use
-j > 1 (and --no-time) for identity checks such as `make realcheck`.
Exit status: 0 if every output is identical, 1 otherwise.
"""
import argparse
import concurrent.futures
import glob
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tarfile
import time
import urllib.request
import zipfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BENCH = os.path.join(ROOT, "bench")
REF = os.path.join(ROOT, "ref", "bin", "mafft")
NEW = os.environ.get("IMAFFT", os.path.join(ROOT, "build", "imafft"))

BALIBASE_URL = "https://www.lbgi.fr/balibase/BalibaseDownload/BAliBASE_R1-5.tar.gz"
HOMFAM_URL = "https://zenodo.org/api/records/3899933/files/HOMFAM_CLE.zip/content"

MODES = {
    "auto":     ["--auto"],
    "fftns2":   ["--retree", "2", "--maxiterate", "0"],
    "fftnsi":   ["--retree", "2", "--maxiterate", "1000"],
    "linsi":    ["--localpair", "--maxiterate", "1000"],
    "ginsi":    ["--globalpair", "--maxiterate", "1000"],
    "einsi":    ["--genafpair", "--ep", "0", "--maxiterate", "1000"],
    "parttree": ["--parttree"],
}
INS_MODES = {"linsi", "ginsi", "einsi"}


# ---------------------------------------------------------------- fetch

def download(url, dest):
    if os.path.exists(dest):
        return
    print(f"downloading {url}", file=sys.stderr)
    req = urllib.request.Request(url, headers={"User-Agent": "realbench"})
    with urllib.request.urlopen(req, timeout=600) as r, open(dest + ".part", "wb") as f:
        shutil.copyfileobj(r, f)
    os.rename(dest + ".part", dest)


def read_fasta(path):
    recs, name, seq = [], None, []
    with open(path) as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    recs.append((name, "".join(seq)))
                name, seq = line[1:], []
            elif name is not None:
                seq.append(line.strip())
    if name is not None:
        recs.append((name, "".join(seq)))
    return recs


def fetch():
    dl = os.path.join(BENCH, "dl")
    os.makedirs(dl, exist_ok=True)
    bali_tgz = os.path.join(dl, "BAliBASE_R1-5.tar.gz")
    hom_zip = os.path.join(dl, "HOMFAM_CLE.zip")
    download(BALIBASE_URL, bali_tgz)
    download(HOMFAM_URL, hom_zip)

    bali = os.path.join(BENCH, "balibase")
    if not os.path.isdir(os.path.join(bali, "bb3_release")):
        os.makedirs(bali, exist_ok=True)
        with tarfile.open(bali_tgz) as t:
            t.extractall(bali, filter="data")

    raw = os.path.join(BENCH, "homfam", "raw")
    os.makedirs(raw, exist_ok=True)
    with zipfile.ZipFile(hom_zip) as z:
        for n in z.namelist():
            if re.fullmatch(r"HOMFAM/fam_[^/]+/[^/]+_(ref|test-only)\.vie", n):
                out = os.path.join(raw, os.path.basename(n))
                if not os.path.exists(out):
                    with z.open(n) as src, open(out, "wb") as dst:
                        shutil.copyfileobj(src, dst)
    inp = os.path.join(BENCH, "homfam", "inputs")
    os.makedirs(inp, exist_ok=True)
    for test in sorted(glob.glob(os.path.join(raw, "*_test-only.vie"))):
        fam = os.path.basename(test)[:-len("_test-only.vie")]
        recs = [(n, s.replace("-", "").replace(".", ""))
                for n, s in read_fasta(os.path.join(raw, fam + "_ref.vie"))]
        recs += read_fasta(test)
        with open(os.path.join(inp, fam + ".fa"), "w") as f:
            for n, s in recs:
                f.write(f">{n}\n")
                for i in range(0, len(s), 60):
                    f.write(s[i:i + 60] + "\n")
    print(f"BAliBASE: {len(inputs('balibase'))} inputs, HomFam: {len(inputs('homfam'))} inputs")


# ---------------------------------------------------------------- run

def inputs(suite):
    if suite == "balibase":
        return sorted(glob.glob(os.path.join(BENCH, "balibase", "bb3_release", "RV*", "*.tfa")))
    return sorted(glob.glob(os.path.join(BENCH, "homfam", "inputs", "*.fa")))


def case_name(path):
    return os.path.splitext(os.path.basename(path))[0]


def stats(path):
    n = tot = 0
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                n += 1
            else:
                tot += len(line.strip())
    return n, (tot // n if n else 0)


def timed_run(argv, stdin_path, timeout):
    """Run argv; return (status or None on timeout, stdout, wall s, max RSS MiB).

    The RSS comes from GNU time (%M: the maximum over the process and its
    reaped descendants, i.e. upstream's largest helper program).  It is not
    taken from our own wait4: a child forked from Python starts with
    Python's RSS, which ru_maxrss keeps after exec.
    """
    import tempfile
    import threading
    with open(stdin_path, "rb") as fin, tempfile.TemporaryFile() as fout, \
            tempfile.NamedTemporaryFile("r") as ftime:
        t0 = time.monotonic()
        p = subprocess.Popen(["/usr/bin/time", "-f", "%M", "-o", ftime.name] + argv, stdin=fin, stdout=fout, stderr=subprocess.DEVNULL,
                             start_new_session=True)
        expired = []
        def kill():
            expired.append(1)
            try:
                os.killpg(p.pid, 9)
            except ProcessLookupError:
                pass
        timer = threading.Timer(timeout, kill)
        timer.start()
        _, wstatus, _ = os.wait4(p.pid, 0)
        timer.cancel()
        p.returncode = os.waitstatus_to_exitcode(wstatus)
        wall = time.monotonic() - t0
        fout.seek(0)
        out = fout.read()
        tlines = ftime.read().split()
    if expired:
        return None, b"", wall, 0.0
    return p.returncode, out, wall, (int(tlines[-1]) / 1024.0 if tlines else 0.0)


def ref_result(path, mode, timeout, timed):
    """Upstream's output, from the cache or from a run.

    timed: the caller needs a clean timing (-j 1); an entry cached by a
    parallel run is then run again.
    """
    with open(path, "rb") as f:
        h = hashlib.sha1(f.read() + repr(MODES[mode]).encode()).hexdigest()[:16]
    d = os.path.join(BENCH, "out", "ref", mode)
    os.makedirs(d, exist_ok=True)
    stem = os.path.join(d, f"{case_name(path)}.{h}")
    if os.path.exists(stem + ".json"):
        with open(stem + ".json") as f:
            meta = json.load(f)
        if (meta["status"] is not None or meta["timeout"] >= timeout) and \
                (meta.get("timed") or not timed):
            with open(stem + ".out", "rb") as f:
                return meta, f.read()
    st, out, wall, rss = timed_run([REF, "--thread", "0"] + MODES[mode] + ["-"], path, timeout)
    meta = {"status": st, "wall": wall, "rss": rss, "timeout": timeout, "timed": timed}
    with open(stem + ".out", "wb") as f:
        f.write(out)
    with open(stem + ".json", "w") as f:
        json.dump(meta, f)
    return meta, out


def run_case(path, mode, threads, timeout, timed):
    meta, ref_out = ref_result(path, mode, timeout, timed)
    row = {"case": case_name(path), "mode": mode, "ref": meta, "new": {}}
    if meta["status"] is None:
        return row      # upstream timed out: nothing to compare against
    for t in threads:
        st, out, wall, rss = timed_run([NEW, "--thread", str(t)] + MODES[mode] + ["-"],
                                       path, max(timeout, 4 * meta["wall"]))
        same = st == meta["status"] and out == ref_out
        row["new"][t] = {"status": st, "wall": wall, "rss": rss, "same": same}
        if not same:
            keep = os.path.join(BENCH, "out", "diff", mode)
            os.makedirs(keep, exist_ok=True)
            with open(os.path.join(keep, f"{case_name(path)}.t{t}.out"), "wb") as f:
                f.write(out)
    return row


def run(args):
    if not os.path.exists(NEW):
        sys.exit(f"{NEW} not found (make first)")
    modes = args.modes.split(",")
    for m in modes:
        if m not in MODES:
            sys.exit(f"unknown mode {m}; modes: {','.join(MODES)}")
    threads = [int(t) for t in args.threads.split(",")]
    jobs = []
    for path in inputs(args.suite):
        if args.filter and not re.search(args.filter, case_name(path)):
            continue
        n, ln = stats(path)
        if n < args.min_seqs or (args.max_seqs and n > args.max_seqs):
            continue
        for m in modes:
            if m in INS_MODES and n > args.ins_max_seqs:
                continue
            jobs.append((path, m, n, ln))
    if not jobs:
        sys.exit("no inputs (run `fetch` first?)")

    os.makedirs(os.path.join(BENCH, "results"), exist_ok=True)
    tsv_path = os.path.join(BENCH, "results",
                            time.strftime("%Y%m%d-%H%M%S") + f"-{args.suite}.tsv")
    tsv = open(tsv_path, "w")
    tsv.write("case\tmode\tnseq\tavglen\tref_status\tref_s\tref_MiB"
              + "".join(f"\tt{t}_same\tt{t}_s\tt{t}_MiB" for t in threads) + "\n")

    show_time = not args.no_time
    hdr = f"{'case':<16}{'mode':<9}{'nseq':>6}{'len':>6}"
    if show_time:
        hdr += f"{'ref s':>9}{'MiB':>7}" + "".join(f"{'t' + str(t) + ' s':>9}{'MiB':>7}{'x':>6}" for t in threads)
    hdr += "  result"
    print(hdr, flush=True)

    totals = {m: {"n": 0, "same": 0, "skip": 0, "ref": 0.0, **{t: 0.0 for t in threads}} for m in modes}
    bad = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.jobs) as ex:
        futs = {ex.submit(run_case, p, m, threads, args.timeout,
                              args.jobs == 1 and not args.no_time): (p, m, n, ln) for p, m, n, ln in jobs}
        for fut in concurrent.futures.as_completed(futs):
            p, m, n, ln = futs[fut]
            row = fut.result()
            ref = row["ref"]
            tot = totals[m]
            line = f"{row['case']:<16}{m:<9}{n:>6}{ln:>6}"
            rec = [row["case"], m, str(n), str(ln), str(ref["status"]), f"{ref['wall']:.3f}", f"{ref['rss']:.1f}"]
            if ref["status"] is None:
                tot["skip"] += 1
                if show_time:
                    line += f"{'>' + str(args.timeout):>9}"
                print(line + "  SKIP (upstream timeout)", flush=True)
                tsv.write("\t".join(rec) + "\n")
                continue
            tot["n"] += 1
            tot["ref"] += ref["wall"]
            if show_time:
                line += f"{ref['wall']:>9.2f}{ref['rss']:>7.0f}"
            ok = True
            for t in threads:
                r = row["new"][t]
                ok &= r["same"]
                tot[t] += r["wall"]
                if show_time:
                    line += f"{r['wall']:>9.2f}{r['rss']:>7.0f}{ref['wall'] / max(r['wall'], 1e-3):>6.2f}"
                rec += [str(int(r["same"])), f"{r['wall']:.3f}", f"{r['rss']:.1f}"]
            tot["same"] += ok
            if not ok:
                bad.append((row["case"], m, [t for t in threads if not row["new"][t]["same"]]))
            print(line + ("  ok" if ok else "  DIFF"), flush=True)
            tsv.write("\t".join(rec) + "\n")
            tsv.flush()
    tsv.close()

    print()
    print(f"{'mode':<9}{'cases':>6}{'same':>6}{'skip':>6}" +
          (f"{'ref s':>10}" + "".join(f"{'t' + str(t) + ' s':>10}{'x':>6}" for t in threads) if show_time else ""))
    for m in modes:
        t_ = totals[m]
        line = f"{m:<9}{t_['n']:>6}{t_['same']:>6}{t_['skip']:>6}"
        if show_time:
            line += f"{t_['ref']:>10.1f}" + "".join(
                f"{t_[t]:>10.1f}{t_['ref'] / max(t_[t], 1e-3):>6.2f}" for t in threads)
        print(line)
    print(f"\nresults: {os.path.relpath(tsv_path, ROOT)}")
    for c, m, ts in bad:
        print(f"DIFF {c} {m} threads {ts} (outputs in bench/out/diff/{m}/)")
    return 1 if bad else 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("fetch")
    r = sub.add_parser("run")
    r.add_argument("--suite", choices=["balibase", "homfam"], default="balibase")
    r.add_argument("--modes", default=",".join(MODES))
    r.add_argument("--threads", default="0,16", help="imafft thread counts (comma separated)")
    r.add_argument("--filter", help="regex on the case name")
    r.add_argument("--min-seqs", type=int, default=0)
    r.add_argument("--max-seqs", type=int, default=0)
    r.add_argument("--ins-max-seqs", type=int, default=200, help="skip L/G/E-INS above this")
    r.add_argument("--timeout", type=int, default=1800, help="upstream time limit per case (s)")
    r.add_argument("-j", "--jobs", type=int, default=1)
    r.add_argument("--no-time", action="store_true", help="identity only: no timing columns")
    a = ap.parse_args()
    if a.cmd == "fetch":
        fetch()
        return 0
    return run(a)


if __name__ == "__main__":
    sys.exit(main())
