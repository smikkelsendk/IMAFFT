IMAFFT (Iterative Multiple Alignment with Fast Fourier Transform) is a fast
multiple sequence aligner in a single C binary: FFT-based progressive and
iterative alignment, deterministic multithreading, native Windows build.

IMAFFT is derived from MAFFT 7.526 (Katoh & Standley 2013, *Mol. Biol.
Evol.* 30:772-780) and accepts its command-line options, but its output is
**not byte-identical** to MAFFT's. It is an independent project, not an
official MAFFT release and not endorsed by MAFFT's author. For
MAFFT-identical output use [CMAFFT](https://github.com/smikkelsendk/CMAFFT).
Please cite MAFFT for the algorithms.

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
