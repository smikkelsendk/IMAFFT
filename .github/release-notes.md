IMAFFT (Iterative Multiple Alignment with Fast Fourier Transform) is a fast
multiple sequence aligner in a single C binary: FFT-based progressive and
iterative alignment, deterministic multithreading, native Windows build.

IMAFFT is derived from MAFFT 7.526 (Katoh & Standley 2013, *Mol. Biol.
Evol.* 30:772-780) and accepts its command-line options, but its output is
**not byte-identical** to MAFFT's. It is an independent project, not an
official MAFFT release and not endorsed by MAFFT's author. For
MAFFT-identical output use [CMAFFT](https://github.com/smikkelsendk/CMAFFT).
Please cite MAFFT for the algorithms.

## Changes since v1.1.0

Faster on long sequences and safer with threads; the same alignments.

- Merging large groups of long sequences (FFT-NS, `--auto` on whole
  genomes) does less work. 4000 SARS-CoV-2 genomes, `--auto`, Intel
  i9-13900K: 369 -> 325 s on one thread, 80 -> 62 s wall with
  `--thread 8` (MAFFT 7.526: 2129 s on one thread).
- L-INS-i, G-INS-i and E-INS-i on long sequences need large DP matrices
  for every thread (25 mitochondrial genomes, G-INS-i: ~4 GB per thread).
  IMAFFT now uses fewer threads than asked where they would not fit in
  half of the memory, instead of running out of it. On a Raspberry Pi 5
  (8 GB), `--thread 4` on those genomes peaks at 5 GB (before: ~17 GB).

## Changes in v1.1.0

Faster, with the same alignments, plus two bug fixes.

- The all-pairs alignments of L-INS-i, G-INS-i and E-INS-i run on vector
  instructions: AVX2 on x86-64 processors that have it (chosen at run
  time), NEON on arm64. Iterative refinement does less work per step, on
  arm64 too, and repeated sequences are aligned once.
- Fixed: `--add` with long sequences (such as whole viral genomes) failed
  with "hairetsu ga kowareta (nglen)" where MAFFT succeeds.
- Fixed: `--addfragments`, `--addfull` and `--addlong` without a pair
  option (as with `--auto`) ignored `--thread`.

BAliBASE 3, the 24 inputs with at least 80 sequences, total wall time on
one thread, i9-13900K (MAFFT 7.526 in brackets): `--auto` 25.0 s (146.5 s),
FFT-NS-i 21.1 s (77.8 s), L-INS-i 35.1 s (190.8 s), G-INS-i 30.7 s
(176.7 s), E-INS-i 35.4 s (191.5 s); with 16 threads 10-14x MAFFT's speed.

Real-world jobs on public data (`tools/worldbench.py`), CPU time on one
thread / wall time with `--thread 8`:

| job | MAFFT 7.526 | IMAFFT v1.1.0 |
|---|---|---|
| 4000 SARS-CoV-2 genomes, `--auto` | 2129 / 824 s | 368 / 81 s |
| placing 2000 genomes on the reference (`--addfragments`) | 51 / 8.7 s | 40 / 6.3 s |
| 1000 16S rRNA, FFT-NS-i | 361 / 254 s | 77 / 36 s |
| 300 fungal ITS, L-INS-i | 371 / 68 s | 57 / 26 s |
| 25 mammal mitogenomes, G-INS-i | 576 / 227 s | 67 / 45 s |
| 120 human kinase domains, E-INS-i | 450 / 170 s | 81 / 50 s |
| HomFam ghf13 (12,607 sequences), `--auto` | 157 / 31 s | 27 / 7.6 s |

The vector fill and the refinement ideas come from Josh Walker and Alan
Rockefeller's fork of MAFFT (github.com/joshuaowalker/mafft).

## What differs from MAFFT 7.526 (and CMAFFT)

IMAFFT changes MAFFT's behaviour only where a benchmark shows a gain
(docs/BENCHMARKS.md); everywhere else it gives MAFFT's alignments, apart
from rare differences from its float distance matrices.

- **Better PartTree:** groups of 200 sequences (MAFFT: 50; BAliBASE SP
  0.828 -> 0.829, 1000 simulated proteins 0.687 -> 0.704), and
  `--parttree --maxiterate N` refines (refused by MAFFT; BAliBASE SP
  0.854, FFT-NS-i's accuracy at a third of its time).
- **Better `--auto` for 20,000-50,000 sequences:** the full guide tree
  instead of the memory-saving one (SP 0.697 -> 0.710 on 25,000 simulated
  proteins, 2.9x faster, 2.1 instead of 1.8 GiB).
- **Faster:** 1.1-1.5x on FFT-NS-i and 1000-sequence inputs, 3.6x on
  long DNA sequences (the linear-memory aligner only where the in-memory
  one would not fit), half the memory for distance matrices.
- **More input accepted:** selenocysteine `U` and pyrrolysine `O` are
  aligned instead of refused.
- **Stricter input:** malformed input that MAFFT silently accepts (digits
  or junk in sequences, text before the first title, bad option values,
  bad `--merge` tables or `--aamatrix` files) is refused with exit status 2.

## Downloads

| file | platform |
|---|---|
| `imafft-*-linux-x86_64.tar.gz` | Linux x86-64 (static, any distribution) |
| `imafft-*-linux-arm64.tar.gz` | Linux arm64, e.g. Raspberry Pi 4/5, Graviton (static) |
| `imafft-*-macos-arm64.tar.gz` | macOS 11 or newer on Apple Silicon |
| `imafft-*-macos-x86_64.tar.gz` | macOS 11 or newer on Intel |
| `imafft-*-windows-x86_64.zip` | Windows 10/11 x86-64 (static, no runtime needed) |

Each archive holds the `imafft` executable, `LICENSE` and `README.md`.
`SHA256SUMS` lists the checksums. On macOS, a downloaded binary may need
`xattr -d com.apple.quarantine imafft` before it runs (it is not signed).

## Known issues

- Building from source with Apple clang 13 (Xcode 13) gives wrong DNA
  alignments when optimised. Use a newer Xcode. The macOS binary here is
  built with a current Apple clang and is not affected.
