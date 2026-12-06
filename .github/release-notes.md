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

Alignment quality on BAliBASE 3 is the same as MAFFT's within noise in
every mode; the README's "Differences from MAFFT" lists each change.

- **Bug fixes and lifted limits:** `--parttree` with `--maxiterate N`
  refines (BAliBASE SP 0.828 -> 0.853); `--maxiterate` is no longer capped
  at 16; `--auto` keeps the full guide tree up to 50,000 sequences (MAFFT:
  20,000); PartTree groups of 200 (MAFFT: 50); selenocysteine `U` and
  pyrrolysine `O` are aligned instead of refused; exact distances between
  stages instead of text round trips; fixes in FFT anchor chaining, the DNA
  FFT signal and the long-sequence aligner.
- **Stricter input:** malformed input that MAFFT silently accepts (digits
  or junk in sequences, text before the first title, bad option values,
  bad `--merge` tables or `--aamatrix` files) is refused with exit status 2.
- **Faster:** bit-mask sum-of-pairs scoring, an inverted 6-mer index,
  threaded guide tree, float distance matrices (half the memory).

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
