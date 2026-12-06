#!/usr/bin/env python3
"""Standalone test bundles for other platforms: no bash/python/upstream
needed there, only the bundle's runner and cmafft.

  python3 -I tools/mkbundle.py [windows] [macos]     (Linux, ref/bin/mafft not needed)

  build/cmafft-windows-x86_64.zip  cmafft.exe (make windows-compat), run_tests.bat
  build/cmafft-macos.tar.gz        src/, build.sh, run_tests.sh

Both build cmafft with CMAFFT_UPSTREAM_QUIRKS (upstream's behaviour where
the release build departs from it), since the expected outputs are
upstream's.

Both hold the same cases: the regression corpus (tests/cases.txt, the
supported ones) and the portcheck fuzz sets (tools/portcheck.sh: PORTN
cases per set at PORTSEED, from upstream's cached outputs in
build/fuzz_cache/; run `tools/portcheck.sh pack` first if any are
missing), some again with --thread 4.  cases.txt has one case per line:
    name|exit status|tree file|map file|arguments
paths relative to the bundle, '-' for no file; expected/<name>.out (.tree,
.map) are upstream MAFFT's outputs on Linux x86-64.
"""
import os
import re
import shutil
import subprocess
import sys
import tarfile
import zipfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BUILD = os.path.join(ROOT, "build")
TESTS = os.path.join(ROOT, "tests")
SETS = ("m1 m2 m3 m4add m4frag m4dir m4any m4auto m5 m8large m8retree m8treeout m8aamatrix "
        "m8addpair m8fragpair m8mapout m10merge m10largeadd m10unalign m11profile m11profilepair").split()
THREADSETS = "m2 m3 m5 m8fragpair m11profile".split()
N = os.environ.get("PORTN", "100")
SEED = os.environ.get("PORTSEED", "71")
MAXSIZE = os.environ.get("PORTMAX", "20000")
ADDOPTS = ("--add", "--addfragments", "--addfull", "--addlong", "--addprofile")


def corpus(stage):
    """The supported regression cases, as bundle lines."""
    keep = re.compile(open(os.path.join(TESTS, "supported_cases")).read().strip())
    lines = []
    for raw in open(os.path.join(TESTS, "cases.txt")):
        raw = raw.strip()
        if not raw or raw.startswith("#"):
            continue
        name, args = (x.strip() for x in raw.split("|", 1))
        if not keep.search(name):
            continue
        if "<(" in args:   # shell process substitution: run_tests.sh only
            continue
        words = args.split()
        private = "--treeout" in words or "--mapout" in words
        out = []
        for w in words:
            if w.startswith("$D/"):
                f = w[3:]
                # side files are written next to the input: a private copy
                dst = f"{name}__{f}" if private else f
                src = os.path.join(TESTS, "data", f)
                if os.path.exists(src) and not os.path.exists(os.path.join(stage, "data", dst)):
                    os.makedirs(os.path.dirname(os.path.join(stage, "data", dst)), exist_ok=True)
                    shutil.copyfile(src, os.path.join(stage, "data", dst))
                w = "data/" + dst
            out.append(w)
        tree = mapf = "-"
        exp = os.path.join(TESTS, "expected", name)
        for ext in (".out", ".rc"):
            shutil.copyfile(exp + ext, os.path.join(stage, "expected", name + ext))
        if private:
            tree = out[-1] + ".tree"
            for i, w in enumerate(out[:-1]):
                if w in ADDOPTS:
                    mapf = out[i + 1] + ".map"
            # tests/expected/<name>.tree: "== <file>" + contents, for each
            if os.path.exists(exp + ".tree"):
                text = open(exp + ".tree", "rb").read()
                parts = re.split(rb"(?m)^== (\S+)\n", text)
                for fname, body in zip(parts[1::2], parts[2::2]):
                    ext = ".tree" if fname.endswith(b".tree") else ".map"
                    with open(os.path.join(stage, "expected", name + ext), "wb") as g:
                        g.write(body)
        rc = open(exp + ".rc").read().strip()
        lines.append(f"{name}|{rc}|{tree}|{mapf}|{' '.join(out)}")
    return lines


def fuzz(stage):
    path = os.path.join(stage, "cases.fuzz")
    for s in SETS:
        r = subprocess.run([sys.executable, "-I", os.path.join(ROOT, "tools", "fuzz_compare.py"),
                            "-n", N, "-s", SEED, "--options", s, "--max-size", MAXSIZE,
                            "--export", stage], capture_output=True, text=True)
        print(f"  {s}: {r.stdout.strip().splitlines()[-1]}")
        if r.returncode:
            sys.exit(f"{s}: not all cases are in build/fuzz_cache (run tools/portcheck.sh pack)")
    lines = [l for l in open(path).read().splitlines() if l.split("|")[1] != "timeout"]
    os.remove(path)
    threaded = []
    for l in lines:
        name, rc, tree, mapf, args = l.split("|", 4)
        if name.rsplit("_", 1)[0] in THREADSETS:
            for ext in (".out", ".tree", ".map"):
                e = os.path.join(stage, "expected", name + ext)
                if os.path.exists(e):
                    shutil.copyfile(e, os.path.join(stage, "expected", "t4_" + name + ext))
            threaded.append(f"t4_{name}|{rc}|{tree}|{mapf}|--thread 4 {args}")
    return lines + threaded


def stage_common():
    stage = os.path.join(BUILD, "bundle", "common")
    shutil.rmtree(stage, ignore_errors=True)
    for sub in ("data", "expected"):
        os.makedirs(os.path.join(stage, sub))
    print("regression corpus")
    lines = corpus(stage)
    print(f"  {len(lines)} cases")
    print("fuzz sets")
    lines += fuzz(stage)
    # the .rc files are folded into cases.txt
    for f in os.listdir(os.path.join(stage, "expected")):
        if f.endswith(".rc"):
            os.remove(os.path.join(stage, "expected", f))
    with open(os.path.join(stage, "cases.txt"), "w", newline="\n") as f:
        f.write("\n".join(lines) + "\n")
    print(f"{len(lines)} cases in all")
    return stage


def copytree(src, dst):
    shutil.copytree(src, dst)


def windows(common):
    exe = os.path.join(BUILD, "win", "cmafft-compat.exe")
    subprocess.run(["make", "-C", ROOT, "windows-compat"], check=True)
    name = "cmafft-windows-x86_64"
    d = os.path.join(BUILD, "bundle", name)
    shutil.rmtree(d, ignore_errors=True)
    copytree(os.path.join(common, "data"), os.path.join(d, "data"))
    copytree(os.path.join(common, "expected"), os.path.join(d, "expected"))
    shutil.copyfile(exe, os.path.join(d, "cmafft.exe"))
    with open(os.path.join(common, "cases.txt")) as f, \
         open(os.path.join(d, "cases.txt"), "w", newline="\r\n") as g:
        g.write(re.sub(r"data/[^\s|]*", lambda m: m.group(0).replace("/", "\\"), f.read()))
    for f in ("run_tests.bat", "README.txt"):
        text = open(os.path.join(ROOT, "tools", "bundle", "windows", f)).read()
        with open(os.path.join(d, f), "w", newline="\r\n") as g:
            g.write(text)
    out = os.path.join(BUILD, name + ".zip")
    with zipfile.ZipFile(out, "w", zipfile.ZIP_DEFLATED) as z:
        for base, _, files in os.walk(d):
            for f in sorted(files):
                p = os.path.join(base, f)
                z.write(p, os.path.relpath(p, os.path.dirname(d)))
    print(f"wrote {out} ({os.path.getsize(out) >> 10} KiB)")


def macos(common):
    name = "cmafft-macos"
    d = os.path.join(BUILD, "bundle", name)
    shutil.rmtree(d, ignore_errors=True)
    copytree(os.path.join(common, "data"), os.path.join(d, "data"))
    copytree(os.path.join(common, "expected"), os.path.join(d, "expected"))
    os.makedirs(os.path.join(d, "src"))
    for f in sorted(os.listdir(os.path.join(ROOT, "src"))):
        if f.endswith((".c", ".h")):
            shutil.copyfile(os.path.join(ROOT, "src", f), os.path.join(d, "src", f))
    shutil.copyfile(os.path.join(common, "cases.txt"), os.path.join(d, "cases.txt"))
    for f in ("build.sh", "run_tests.sh", "README.txt"):
        shutil.copyfile(os.path.join(ROOT, "tools", "bundle", "unix", f), os.path.join(d, f))
        if f.endswith(".sh"):
            os.chmod(os.path.join(d, f), 0o755)
    out = os.path.join(BUILD, name + ".tar.gz")
    with tarfile.open(out, "w:gz") as t:
        t.add(d, arcname=name)
    print(f"wrote {out} ({os.path.getsize(out) >> 10} KiB)")


def main():
    targets = sys.argv[1:] or ["windows", "macos"]
    if any(t not in ("windows", "macos") for t in targets):
        sys.exit(__doc__)
    common = stage_common()
    for t in targets:
        {"windows": windows, "macos": macos}[t](common)


if __name__ == "__main__":
    main()
