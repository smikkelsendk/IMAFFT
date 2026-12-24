# IMAFFT

**Iterative Multiple Alignment with Fast Fourier Transform**: a fast
multiple sequence aligner in a single C binary, with FFT-based progressive
and iterative alignment, deterministic multithreading and a native Windows
build. The command is `imafft`.

IMAFFT is derived from MAFFT 7.526 (Katoh & Standley 2013, *Mol. Biol.
Evol.* 30:772-780) and accepts MAFFT's command-line options, but it is
**not byte-compatible** with MAFFT: a few of MAFFT's limits are lifted
where benchmarks show better alignments, speed or memory use (see
[Differences from MAFFT](#differences-from-mafft)). It is an independent project, not an
official MAFFT release and not endorsed by MAFFT's author. For output
identical to MAFFT's, use [CMAFFT](https://github.com/smikkelsendk/CMAFFT),
the exact port IMAFFT grew out of. Please cite MAFFT for the algorithms.

## Why

- **One executable.** MAFFT is a shell script driving about a dozen helper
  programs that talk through temporary files. IMAFFT is one binary with no
  script, no helpers, no temp files and no installation step: copy it and run.
- **Native Windows build.** A static `imafft.exe` that runs from `cmd` or
  PowerShell: no Cygwin, MSYS2 or WSL needed.
- **MAFFT's algorithms, with measured improvements.** The code started as an
  exact port (CMAFFT): built with upstream's behaviour (`imafft-quirks`, a
  test build), its output is still identical, byte for byte, to MAFFT 7.526
  on Linux (checked on the BAliBASE 3 benchmark in 7 modes and on tens of
  thousands of random cases; see [Testing](#testing)). `imafft` changes
  MAFFT's behaviour only where a benchmark shows a gain in quality, speed,
  memory or accepted input, and each change was measured on its own. The
  output is the same on every platform IMAFFT builds on.
- **Stricter about bad input.** MAFFT quietly drops what it cannot read
  (digits in sequences, text before the first title, junk in a `--merge`
  table or an option value) and aligns the rest, sometimes exiting 0 with
  no output at all. IMAFFT stops with a message instead; see
  [Input checks](#input-checks).
- **Faster, and deterministic with threads.** With `--thread N` the expensive
  stages run in parallel and the output is still identical to the
  single-threaded result, for every N. (MAFFT's own threaded iterative
  refinement gives results that can vary between runs.)
- **In the browser too.** [`web/`](web/) is a page around the WebAssembly
  build, with an alignment viewer; the sequences stay on your computer.

## IMAFFT compared with CMAFFT (MAFFT-identical)

Single-threaded, i9-13900K; SP = fraction of reference residue pairs
reproduced (higher is better). Full tables, method and caveats:
[docs/BENCHMARKS.md](docs/BENCHMARKS.md).

| input | mode | SP CMAFFT | SP IMAFFT | CPU time | peak memory |
|---|---|---:|---:|---|---|
| BAliBASE 3 (386) | FFT-NS-2 / FFT-NS-i / L-INS-i | 0.826 / 0.856 / 0.871 | 0.826 / 0.856 / 0.871 | 1.0x / 1.12x faster / 1.0x | same |
| BAliBASE 3 (386) | PartTree | 0.828 | 0.829 | same | same |
| BAliBASE 3 (386) | PartTree + `--maxiterate 2` | refused | 0.854 | 1/3 of FFT-NS-i's | same |
| simulated, 1000 proteins | FFT-NS-2 / FFT-NS-i | 0.717 / 0.728 | 0.717 / 0.728 | 1.44x / 1.47x faster | same |
| simulated, 1000 proteins | PartTree | 0.687 | 0.704 | same | same |
| simulated, 25,000 proteins | `--auto` | 0.697 | 0.710 | 2.90x faster | 1.8 -> 2.1 GiB |
| simulated, 31 kb DNA + fragments | FFT-NS-2 | 0.640 | 0.646 (30 cases, p 0.85) | 3.61x faster | 0.8 -> 3.2 GiB |

In short: the same quality where MAFFT already does well, better
PartTree and very large `--auto` runs, faster on larger inputs, and more
memory where that buys speed or quality.

The CPU times in this table are against CMAFFT v7.526-2. CMAFFT v7.526-4
has since taken every IMAFFT speedup that keeps MAFFT's output, so the
two now run at the same speed on most jobs; IMAFFT stays ahead where it
departs from MAFFT, e.g. 4000 SARS-CoV-2 genomes with `--auto`: 2.1x on
one thread, 6.8x with 8 threads (docs/BENCHMARKS.md, real-world cases).

## Performance

Wall time on an Intel i9-13900K, compared with MAFFT 7.526 run the default
way (single-threaded). IMAFFT's alignments are MAFFT's here apart from a
few cases (PartTree's larger groups change every PartTree output).

BAliBASE 3, the 24 inputs with at least 80 sequences, total time:

| mode | MAFFT | 1 thread | 16 threads |
|---|---|---|---|
| `--auto` (L-INS-i here) | 146.5 s | 25.0 s (5.9x) | 10.4 s (14x) |
| FFT-NS-2 (default) | 8.7 s | 2.1 s (4.2x) | 1.5 s (5.7x) |
| FFT-NS-i | 77.8 s | 21.1 s (3.7x) | 7.4 s (10x) |
| L-INS-i | 190.8 s | 35.1 s (5.4x) | 14.9 s (13x) |
| G-INS-i | 176.7 s | 30.7 s (5.8x) | 13.1 s (13x) |
| E-INS-i | 191.5 s | 35.4 s (5.4x) | 14.3 s (13x) |
| `--parttree` | 8.9 s | 2.0 s (4.5x) | 2.2 s (4.1x) |

Larger inputs (HomFam families and others; measured with v1.0.0's
predecessor, CMAFFT v7.526-1; real-world jobs with the current version are
in [docs/BENCHMARKS.md](docs/BENCHMARKS.md)):

| input | MAFFT | 1 thread | 16 threads |
|---|---|---|---|
| FFT-NS-2, 9 HomFam families (93-13,277 sequences) | 77.6 s | 40.5 s (1.9x) | 6.4 s (12x) |
| `--auto`, HomFam rrm (27,610 sequences) | 225 s | 92 s (2.4x) | 12 s (19x) |
| `--addfragments`, 300 aligned + 1000 fragments | 46.7 s | 32.6 s (1.4x) | 3.6 s (13x) |

Expect roughly 3.5-6x on one thread and 6-14x with 16 threads, more on
large inputs; very small inputs mostly gain MAFFT's script start-up time
(~0.2 s per run). Threads cost memory: with 16 threads a few hundred MiB on
typical inputs (MAFFT single-threaded: tens of MiB), and 1-2 GiB for
iterative refinement of long alignments (thousands of columns). Refinement
uses at most 8 threads (4 for L/G/E-INS-i and long alignments) unless
`--threadit N` says otherwise. L/G/E-INS-i on long sequences need full DP
matrices per thread, about 14 bytes per cell of the longest sequence
squared (25 mitochondrial genomes of ~17,000 bases, G-INS-i: ~4 GB per
thread, ~5 GB on one); IMAFFT then uses fewer threads than asked, so that
they fit in half of the memory.

## Getting it

Prebuilt binaries for Linux (x86-64, arm64), macOS (Apple Silicon, Intel) and
Windows (x86-64) are attached to the
[releases](https://github.com/smikkelsendk/IMAFFT/releases).

Building needs only a C99 compiler and pthreads:

```sh
make                 # -> build/imafft (build/imafft.exe on Windows)
```

- **Linux** (x86-64 or ARM): `make`.
- **macOS**: Xcode command line tools (`xcode-select --install`), then `make`.
  Use a recent Xcode: builds with Apple clang 13 (Xcode 13) give wrong DNA
  alignments when optimised (correct at `-O0`; Apple clang 16 is fine; the
  cause is not pinned down yet).
- **Windows**: MSYS2, UCRT64 shell: `pacman -S make mingw-w64-ucrt-x86_64-gcc`,
  then `make` (a static `imafft.exe`). Or cross-compile on Linux with
  `make windows` (MinGW-w64 UCRT toolchain, e.g. Fedora's `ucrt64-gcc`).

The web page needs [Emscripten](https://emscripten.org/) (tested with 7.0.5):

```sh
make web             # web/imafft-{st,mt}.{js,wasm}
make serve           # serves web/ at http://127.0.0.1:8000 with the headers threads need
```

`web/` is then a static site; [web/README.md](web/README.md) has the details.

Keep `-ffp-contract=off` (set in the Makefile) when changing flags: fused
multiply-add, the default on ARM, changes the floating-point results and so
the alignments.

## Usage

The options are MAFFT's:

```sh
imafft input.fa > aligned.fa                          # FFT-NS-2
imafft --auto --thread 16 input.fa > aligned.fa
imafft --localpair --maxiterate 1000 input.fa > out   # L-INS-i
imafft --add new.fa --keeplength existing.aln > out
imafft --help
```

MAFFT's shortcut commands are not separate programs; use the options they
stand for:

| MAFFT | IMAFFT |
|---|---|
| `linsi` | `--localpair --maxiterate 1000` |
| `ginsi` | `--globalpair --maxiterate 1000` |
| `einsi` | `--genafpair --maxiterate 1000` |
| `fftnsi` | `--maxiterate 2` |
| `fftns` | (no options) |
| `nwns` / `nwnsi` | `--nofft` / `--nofft --maxiterate 2` |

`--thread -1` uses all cores; without `--thread`, IMAFFT runs on one thread,
as MAFFT does. A larger `--thread` count than the machine has cores is
lowered to the core count.

### Input checks

Where MAFFT accepts malformed input without a word, IMAFFT refuses it with
`imafft: <file>: <reason>` and **exit status 2** (status 1 stays for the
errors MAFFT itself reports). IMAFFT refuses:

- an input with no sequences, or non-blank text before the first `>` line;
- a sequence with no characters, or (outside an existing alignment for
  `--add*`, `--addprofile` or `--merge`) with only gaps;
- characters other than letters, `-`, `.`, `*` and blanks in a sequence,
  and NUL bytes (with `--anysymbol` any symbol but NUL is allowed);
- option values that are not numbers (`--op 1.5x`, `--ep abc`), negative
  `--op`/`--ep`/`--opdist`, `--mixedlinkage` outside 0..1, a zero
  `--partsize`/`--groupsize`/`--namelength`, `--linelength` below -1;
- a `--merge` table line that is not sequence numbers (`3,4`, `foo`, `0`), a
  table with no groups, a sub-alignment whose rows have different lengths,
  and a sub-alignment that is not one branch of the guide tree (MAFFT
  exits 0 with no output in the last two cases);
- an `--aamatrix` file that is missing, has fewer than 20 rows, a header
  without each of the 20 amino acids exactly once, non-numeric entries or
  an asymmetric square matrix.

Duplicate sequence names only give a warning. `--quiet` hides progress
messages but, unlike MAFFT's, still shows the error when a run fails. A
failed write of the alignment (disk full, unwritable `--out`) ends with
status 1; a `.tree` or `.map` file that cannot be written gives a warning,
and the status stays 0 (as with MAFFT).

### Differences from MAFFT

Besides the input checks above, IMAFFT departs from MAFFT 7.526 only
where a benchmark shows a gain in quality, speed, memory or the inputs it
accepts ([docs/BENCHMARKS.md](docs/BENCHMARKS.md)):

- **`--parttree`** groups up to 200 sequences (`--partsize`; MAFFT: 50):
  BAliBASE 3 SP 0.828 -> 0.829 (47 cases better, 26 worse), HomFam
  0.723 -> 0.741, 1000 simulated proteins 0.687 -> 0.704, at about the
  same time.
- **`--parttree` (and `--dpparttree`) with `--maxiterate N`** refines the
  alignment, as for the other strategies; MAFFT refuses it. On BAliBASE 3
  this lifts PartTree to FFT-NS-i's accuracy (SP 0.854) at a third of
  FFT-NS-i's time. Refinement compares all pairs of sequences, so above
  60,000 sequences it is refused, as MAFFT refuses `--maxiterate` above 1
  there.
- **`--auto`** keeps the full guide tree up to 50,000 sequences (MAFFT
  switches to the memory-saving tree of `--large` at 20,000): SP 0.697 ->
  0.710 on 25,000 simulated proteins (all cases better), 0.667 -> 0.703 on
  HomFam's families of 20,000+ sequences, and faster; the distance matrix
  needs about 2 n^2 bytes (2.1 GiB peak at 25,000 sequences, about 5 GB
  at 50,000).
- **Long sequences** (over 30,000 positions): the slow linear-memory
  aligner is used only for merges whose DP matrix would be larger than
  30,000 x 30,000, not for every merge after the first long one: 3.6x
  faster on a long DNA sequence with fragments, same quality (30 cases,
  15 better / 13 worse), 3.2 GiB of memory instead of 0.8 GiB.
- **Distance matrices** are stored as 4-byte floats (computed in double):
  half the memory for large inputs (88,000 sequences: 15.6 GB instead of
  31 GB); alignments rarely change (BAliBASE 3: 7 cases better, 9 worse
  over five modes).
- **Selenocysteine (`U`) and pyrrolysine (`O`)** in proteins are scored as
  `C` and `K` and kept in the output; MAFFT refuses such input (4 of the 94
  HomFam families).

Everything else aligns exactly as MAFFT does: on BAliBASE 3, FFT-NS-2,
FFT-NS-i and L/G/E-INS-i give MAFFT's alignments in all but a handful of
cases, which come from the float distance matrices. `make
build/imafft-quirks` builds the same sources with
`-DCMAFFT_UPSTREAM_QUIRKS`, which keeps MAFFT's behaviour in all of these
(not the input checks); it exists for testing (below) and is not
released.

Tried and dropped, because no benchmark showed a gain: exact distances
and local-alignment scores between stages instead of MAFFT's 3- and
5-decimal text (slightly worse on BAliBASE refinement modes, not
significant), no cap of 16 on `--maxiterate` (no input we tried
refined past 16 iterations), a four-base DNA FFT signal (same alignments,
1.6x slower), and two fixes in FFT anchor chaining and in the
linear-memory aligner's cached gap profiles (no alignment changed).
`docs/PLAN.md` ("Quality") has the history.

### Supported

FFT-NS-1/2, NW-NS-1/2, FFT-NS-i, NW-NS-i, L-INS-1/i, G-INS-1/i, E-INS-1/i,
`--auto`, `--parttree`/`--dpparttree`, `--large`/`--memsavetree`; adding
sequences (`--add`, `--addfragments`, `--addlong`, `--addfull`,
`--addprofile`, `--keeplength`, `--mapout`); `--merge`; scoring options
(`--op`, `--ep`, `--bl`, `--jtt`, `--tm`, `--kimura`, `--aamatrix`,
`--fmodel`, ...); `--adjustdirection(accurately)`, `--anysymbol`,
`--preservecase`, `--unalignlevel`/`--allowshift`; output options
(`--clustalout`, `--phylipout`, `--reorder`, `--treeout`, ...); `--thread`.

### Not supported

IMAFFT refuses these with an error rather than guessing:
`--seed`, `--fastaparttree`, `--memsave`, `--text`, `--weighti`,
`--addtotop`/`--addtoroot`, `--compactmapout`, `--10merpair` with fragments,
`--large` with the pair options or `--parttree`, `--treeout` with
`--parttree` or `--addfragments`. Out of scope: the RNA structure aligners
(Q-INS-i, X-INS-i), MPI, `mafft-homologs`/`mafft-sparsecore` and the
ASH/BLAST/FASTA/LAST-based options.

## Testing

Upstream MAFFT 7.526 is the oracle for `build/imafft-quirks`: the tests
compare its output with MAFFT's, byte for byte, except the `strict_*` corpus
cases, which check that bad input is refused (status 2, no output). The
random comparisons count such refusals as `REJECT`, not as differences.
Since the quirks build differs from `imafft` only in the departures above,
this checks all the code the two share. `imafft` itself is checked against
its own recorded outputs, and with threads against itself.

```sh
make test            # imafft-quirks: 164 corpus cases against tests/expected/
make selftest        # imafft: the same cases against tests/expected-imafft/
```

That needs nothing else. `make test-web` runs the `selftest` cases through
the WebAssembly builds in Node.js (needs Emscripten). The deeper tests need
the upstream sources and build (not in this repository):

```sh
git clone https://gitlab.com/sysimm/mafft.git mafft-upstream
make -C mafft-upstream/core PREFIX=$PWD/ref install       # ref/bin/mafft
make quick           # corpus + cached fixed-seed random cases (~20 s)
make check           # + differential unit tests + random comparisons of every option set
make threadcheck     # imafft --thread 4 against imafft --thread 0 on random cases
python3 -I tools/realbench.py fetch && make realcheck     # BAliBASE 3 x 7 modes
make gate            # check + realcheck
```

`tools/fuzz_compare.py` generates random inputs and option combinations
and compares both programs (upstream's results are cached in
`build/fuzz_cache/`); `tests/run_tests.sh -k NAME -v` runs single corpus
cases with diffs. Alignment quality: `tools/qualbench.py` (SP/TC against
BAliBASE 3 and HomFam) and `tools/simbench.py` (simulated families with a
known true alignment).

### Other platforms

The output should be the same everywhere (`imafft-quirks`: MAFFT's on
Linux): IMAFFT carries its own copies of glibc's `qsort` order and `rand()`. (MAFFT itself built on macOS
or Windows can give different results, because those C libraries sort ties
differently.) CI builds and runs the corpus on Linux
x86-64/arm64, macOS (Apple Silicon) and Windows, both builds.

To check another machine without upstream there:

```sh
make bundles   # build/imafft-windows-x86_64.zip: imafft.exe + run_tests.bat
               # build/imafft-macos.tar.gz: source + build.sh + run_tests.sh
```

Each holds about 2500 cases (the corpus plus random cases, some with
`--thread 4`) with MAFFT's expected outputs, and builds the quirks binary;
unpack, run `run_tests.bat`
or `./build.sh && ./run_tests.sh`, and look for `ALL IDENTICAL`.
`tools/portcheck.sh` does the same from a checkout.

Design notes and the porting log are in [docs/PLAN.md](docs/PLAN.md) (written
while the code was CMAFFT; it keeps that name, and internal identifiers
such as `CMAFFT_UPSTREAM_QUIRKS` keep it too, so fixes can move between the
two repositories).

## License

BSD 3-Clause; see [LICENSE](LICENSE). IMAFFT is derived from MAFFT,
Copyright (c) 2009 Kazutaka Katoh, distributed under the BSD license
included in the same file.
