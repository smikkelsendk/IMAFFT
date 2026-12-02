# CMAFFT

A drop-in replacement for the [MAFFT](https://mafft.cbrc.jp/alignment/software/)
multiple sequence aligner (version 7.526): the same command-line options and
**byte-for-byte the same output**, as a single C program. The command is
`cmafft`.

CMAFFT is an independent port. It is not an official MAFFT release and is not
endorsed by MAFFT's author; please cite MAFFT (Katoh & Standley 2013, *Mol.
Biol. Evol.* 30:772-780) for the algorithms.

## Why

- **One executable.** MAFFT is a shell script driving about a dozen helper
  programs that talk through temporary files. CMAFFT is one binary with no
  script, no helpers, no temp files and no installation step: copy it and run.
- **Native Windows build.** A static `cmafft.exe` that runs from `cmd` or
  PowerShell: no Cygwin, MSYS2 or WSL needed.
- **Same results as MAFFT.** For every supported option the output is
  identical, byte for byte, to MAFFT 7.526 on Linux (checked on the BAliBASE 3
  benchmark in 7 modes and on tens of thousands of random cases; see
  [Testing](#testing)), on every platform CMAFFT builds on.
- **Stricter about bad input.** MAFFT quietly drops what it cannot read
  (digits in sequences, text before the first title, junk in a `--merge`
  table or an option value) and aligns the rest, sometimes exiting 0 with
  no output at all. CMAFFT stops with a message instead; see
  [Input checks](#input-checks).
- **Faster, and deterministic with threads.** With `--thread N` the expensive
  stages run in parallel and the output is still identical to the
  single-threaded result, for every N. (MAFFT's own threaded iterative
  refinement gives results that can vary between runs.)

## Performance

Wall time on an Intel i9-13900K, compared with MAFFT 7.526 run the default
way (single-threaded). All outputs identical.

BAliBASE 3, the 24 inputs with at least 80 sequences, total time:

| mode | MAFFT | CMAFFT, 1 thread | CMAFFT, 16 threads |
|---|---|---|---|
| `--auto` (L-INS-i here) | 146.5 s | 92.2 s (1.6x) | 21.7 s (6.8x) |
| FFT-NS-2 (default) | 8.7 s | 2.5 s (3.5x) | 1.5 s (5.7x) |
| FFT-NS-i | 77.8 s | 45.7 s (1.7x) | 12.9 s (6.0x) |
| L-INS-i | 190.8 s | 117.1 s (1.6x) | 29.5 s (6.5x) |
| G-INS-i | 176.7 s | 76.2 s (2.3x) | 24.3 s (7.3x) |
| E-INS-i | 191.5 s | 137.6 s (1.4x) | 31.1 s (6.2x) |
| `--parttree` | 8.9 s | 2.6 s (3.4x) | 2.3 s (3.9x) |

Larger inputs (HomFam families and others):

| input | MAFFT | CMAFFT, 1 thread | CMAFFT, 16 threads |
|---|---|---|---|
| FFT-NS-2, 9 HomFam families (93-13,277 sequences) | 77.6 s | 40.5 s (1.9x) | 6.4 s (12x) |
| `--auto`, HomFam rrm (27,610 sequences) | 225 s | 92 s (2.4x) | 12 s (19x) |
| `--addfragments`, 300 aligned + 1000 fragments | 46.7 s | 32.6 s (1.4x) | 3.6 s (13x) |

Expect roughly 1.5-3x on one thread and 4-12x with 16 threads, more on
large inputs; very small inputs mostly gain MAFFT's script start-up time
(~0.2 s per run). Threads cost memory: with 16 threads a few hundred MiB on
typical inputs (MAFFT single-threaded: tens of MiB), and 1-2 GiB for
iterative refinement of long alignments (thousands of columns). Refinement
uses at most 8 threads (4 for L/G/E-INS-i and long alignments) unless
`--threadit N` says otherwise.

## Getting it

Prebuilt binaries for Linux (x86-64, arm64), macOS (Apple Silicon, Intel) and
Windows (x86-64) are attached to the
[releases](https://github.com/smikkelsendk/CMAFFT/releases).

Building needs only a C99 compiler and pthreads:

```sh
make                 # -> build/cmafft (build/cmafft.exe on Windows)
```

- **Linux** (x86-64 or ARM): `make`.
- **macOS**: Xcode command line tools (`xcode-select --install`), then `make`.
  Use a recent Xcode: builds with Apple clang 13 (Xcode 13) give wrong DNA
  alignments when optimised (correct at `-O0`; Apple clang 16 is fine; the
  cause is not pinned down yet).
- **Windows**: MSYS2, UCRT64 shell: `pacman -S make mingw-w64-ucrt-x86_64-gcc`,
  then `make` (a static `cmafft.exe`). Or cross-compile on Linux with
  `make windows` (MinGW-w64 UCRT toolchain, e.g. Fedora's `ucrt64-gcc`).

Keep `-ffp-contract=off` (set in the Makefile) when changing flags: fused
multiply-add, the default on ARM, changes the floating-point results and so
the alignments.

## Usage

Use it like `mafft`:

```sh
cmafft input.fa > aligned.fa                          # FFT-NS-2
cmafft --auto --thread 16 input.fa > aligned.fa
cmafft --localpair --maxiterate 1000 input.fa > out   # L-INS-i
cmafft --add new.fa --keeplength existing.aln > out
cmafft --help
```

MAFFT's shortcut commands are not separate programs; use the options they
stand for:

| MAFFT | CMAFFT |
|---|---|
| `linsi` | `--localpair --maxiterate 1000` |
| `ginsi` | `--globalpair --maxiterate 1000` |
| `einsi` | `--genafpair --maxiterate 1000` |
| `fftnsi` | `--maxiterate 2` |
| `fftns` | (no options) |
| `nwns` / `nwnsi` | `--nofft` / `--nofft --maxiterate 2` |

`--thread -1` uses all cores; without `--thread`, CMAFFT runs on one thread,
as MAFFT does. A larger `--thread` count than the machine has cores is
lowered to the core count.

### Input checks

Where MAFFT accepts malformed input without a word, CMAFFT refuses it with
`cmafft: <file>: <reason>` and **exit status 2** (status 1 stays for the
errors MAFFT itself reports). Input that passes is aligned exactly as MAFFT
aligns it. CMAFFT refuses:

- an input with no sequences, or non-blank text before the first `>` line;
- a sequence with no characters, or (outside an existing alignment for
  `--add*`, `--addprofile` or `--merge`) with only gaps;
- characters other than letters, `-`, `.`, `*` and blanks in a sequence,
  and NUL bytes (with `--anysymbol` any symbol but NUL is allowed);
- option values that are not numbers (`--op 1.5x`, `--ep abc`), negative
  `--op`/`--ep`/`--opdist`, `--mixedlinkage` outside 0..1, a zero
  `--partsize`/`--groupsize`/`--namelength`, `--linelength` below -1;
- a `--merge` table line that is not sequence numbers (`3,4`, `foo`), a
  table with no groups, a sub-alignment whose rows have different lengths,
  and a sub-alignment that is not one branch of the guide tree (MAFFT
  exits 0 with no output in the last two cases);
- an `--aamatrix` file that is missing, has fewer than 20 rows, a header
  without each of the 20 amino acids exactly once, non-numeric entries or
  an asymmetric square matrix.

Duplicate sequence names only give a warning. `--quiet` hides progress
messages but, unlike MAFFT's, still shows the error when a run fails. A
failed write (disk full, unwritable `--out`, `.tree` or `.map` file) ends
with status 1.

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

CMAFFT refuses these with an error rather than guessing:
`--seed`, `--fastaparttree`, `--memsave`, `--text`, `--weighti`,
`--addtotop`/`--addtoroot`, `--compactmapout`, `--10merpair` with fragments,
`--large` with the pair options or `--parttree`, `--treeout` with
`--parttree` or `--addfragments`. Out of scope: the RNA structure aligners
(Q-INS-i, X-INS-i), MPI, `mafft-homologs`/`mafft-sparsecore` and the
ASH/BLAST/FASTA/LAST-based options.

## Testing

Upstream MAFFT 7.526 is the oracle. Every test compares CMAFFT's output
with MAFFT's, byte for byte, except the `strict_*` corpus cases, which
check that bad input is refused (status 2, no output). The random
comparisons count such refusals as `REJECT`, not as differences.

```sh
make test            # regression corpus: 161 cases against tests/expected/
```

That needs nothing else. The deeper tests need the upstream sources and
build (not in this repository):

```sh
git clone https://gitlab.com/sysimm/mafft.git mafft-upstream
make -C mafft-upstream/core PREFIX=$PWD/ref install       # ref/bin/mafft
make quick           # corpus + cached fixed-seed random cases (~20 s)
make check           # + differential unit tests + random comparisons of every option set
python3 -I tools/realbench.py fetch && make realcheck     # BAliBASE 3 x 7 modes
make gate            # check + realcheck
```

`tools/fuzz_compare.py` generates random inputs and option combinations
and compares both programs (upstream's results are cached in
`build/fuzz_cache/`); `tests/run_tests.sh -k NAME -v` runs single corpus
cases with diffs.

### Other platforms

The output should equal MAFFT's on Linux everywhere: CMAFFT carries its own
copies of glibc's `qsort` order and `rand()`. (MAFFT itself built on macOS
or Windows can give different results, because those C libraries sort ties
differently.) CI builds and runs the corpus on Linux
x86-64/arm64, macOS (Apple Silicon) and Windows.

To check another machine without upstream there:

```sh
make bundles   # build/cmafft-windows-x86_64.zip: cmafft.exe + run_tests.bat
               # build/cmafft-macos.tar.gz: source + build.sh + run_tests.sh
```

Each holds about 2500 cases (the corpus plus random cases, some with
`--thread 4`) with MAFFT's expected outputs; unpack, run `run_tests.bat`
or `./build.sh && ./run_tests.sh`, and look for `ALL IDENTICAL`.
`tools/portcheck.sh` does the same from a checkout.

Design notes and the porting log are in [docs/PLAN.md](docs/PLAN.md).

## License

BSD 3-Clause; see [LICENSE](LICENSE). CMAFFT is derived from MAFFT,
Copyright (c) 2009 Kazutaka Katoh, distributed under the BSD license
included in the same file.
