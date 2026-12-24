# IMAFFT Web

[IMAFFT](../README.md) (a multiple sequence aligner derived from MAFFT 7.526)
compiled to WebAssembly, with a static web page around it: paste or open
sequences, pick a strategy, align, look at the result in a viewer and
download it.

- **Same output as native IMAFFT.** The page runs the IMAFFT source
  unchanged; its alignments, guide trees and maps are byte-for-byte those of
  the native `imafft` (see [Testing](#testing)). Like it, the page is not
  byte-compatible with MAFFT (see
  [Differences from MAFFT](../README.md#differences-from-mafft)).
- **Runs locally.** Everything happens in the browser; sequences are never
  uploaded. A static host is all it needs.
- **Threads** where the page is cross-origin isolated (see
  [Threads](#threads)); otherwise a single-threaded build.

## Building

Needs [Emscripten](https://emscripten.org/docs/getting_started/downloads.html)
4.0 or later (built and tested with 7.0.5). In the top directory:

```sh
source ~/emsdk/emsdk_env.sh
make web        # web/imafft-st.{js,wasm}, web/imafft-mt.{js,wasm}, web/version.js
make serve      # http://127.0.0.1:8000
```

`web/` is then the whole site (about 1.2 MB). Pages opened as `file://`
cannot start the aligner's worker: use a web server.

`make web` also writes `web/version.js`: the IMAFFT revision the build is made
from (`git describe` of the checkout, commit and date), its GitHub address
and the Emscripten version. The page shows it in the footer and links the
header's *Source* button to that revision: a release (`v1.1.1`) links to
its release page; a build past a release, or with uncommitted changes in the
checkout, says so.

## The page

1. **Sequences**: paste FASTA, open or drop a file, or load an example.
   Files over 1 MB stay out of the text box.
2. **Options**: strategy (Auto, FFT-NS-1/2, FFT-NS-i, NW-NS-2, L-INS-i,
   G-INS-i, E-INS-i, PartTree), sequence type, output format (FASTA,
   CLUSTAL, PHYLIP), order, threads; under *More options* refinement
   iterations, gap penalties, scoring matrices, reverse-complement
   adjustment, `--treeout`, `--preservecase`, `--anysymbol` and free-form
   extra options; under *Add sequences* `--add`, `--addfragments`,
   `--addlong`, `--addfull` with `--keeplength` and `--mapout`. The
   equivalent command line is shown live. Options are remembered
   (sequences are not).
3. **Run**: a progress log streams imafft's messages; *Cancel* stops the run
   at once. Ctrl+Enter starts it.
   Input that IMAFFT refuses (digits in a sequence, text before the first
   `>`, ...; see [Input checks](../README.md#input-checks)) is reported with
   the reason.
4. **Alignment viewer**: canvas-based and virtualised, so alignments with
   thousands of rows and columns scroll smoothly. Colour by residue class
   (Clustal), nucleotide, hydrophobicity or identity to the consensus;
   zoom from letters down to a one-pixel-per-residue overview; ruler,
   consensus and conservation bar; hover for sequence, column and residue
   number; click names to highlight rows; jump to a column.
5. **Downloads**: the alignment exactly as imafft wrote it, a FASTA
   conversion of CLUSTAL/PHYLIP output, the guide tree (`--treeout`), the
   insertion map (`--mapout`) and the log; or copy to the clipboard.

*Open an existing alignment in the viewer* (page footer) views a FASTA,
CLUSTAL or PHYLIP alignment without aligning.

## Threads

Browsers only give WebAssembly threads (SharedArrayBuffer) to
*cross-origin isolated* pages, served with

```
Cross-Origin-Opener-Policy: same-origin
Cross-Origin-Embedder-Policy: require-corp
```

`tools/serve.py` sends them. On hosts where you cannot set headers (GitHub
Pages and the like), `web/coi.js` installs a small service worker that adds
them and reloads the page once. Where neither works the page uses the
single-threaded build; the badge top right says which one runs. As with
native IMAFFT, the output does not depend on the number of threads.

Timings on an i9-13900K, 3,000 simulated protein sequences (~300 residues),
FFT-NS-2:

| | 1 thread | 8 threads |
|---|---|---|
| native IMAFFT | 5.4 s | 1.3 s |
| WebAssembly (Node.js), Emscripten 7.0.5 | 9.6 s | 3.4 s |

## Memory

WebAssembly has at most 4 GB of memory. IMAFFT uses more memory than MAFFT
where that buys speed or quality, so two kinds of input can run out of it in
the browser that the native `imafft` aligns (the page then says so):

- a merge of two long sequences or groups (around 30,000 positions each)
  that has to fill the whole DP matrix, up to 3.6 GB. FFT anchors normally
  split it into small pieces; `--nofft`, or sequences with little in common,
  do not;
- very many sequences: `--auto` (up to 50,000) and FFT-NS-2 keep the whole
  distance matrix, about 2 n^2 bytes (0.9 GB for 21,000 sequences, 5 GB for
  50,000). PartTree, or `--large` as an extra option, does without it.

The web build does not switch to the slower linear-memory methods any
earlier than the native one: that would change the alignments.

## How it works

- `Makefile` (`make web`): two Emscripten builds of the IMAFFT sources, both
  `-ffp-contract=off` (as IMAFFT's own build: no fused multiply-add, so the
  floating-point results are the same everywhere) and `-msimd128`
  (auto-vectorisation, which cannot reorder floating-point operations without fast-math, so it
  does not change results). The threaded build runs `main()` on a thread of
  its own (`PROXY_TO_PTHREAD`): otherwise every progress message written by
  a worker thread waits for the busy main thread, and the threads queue up
  on the stderr lock (that halved the speed with 8 threads).
- `web/runner.js`: one run in a fresh WebAssembly instance; inputs go to
  an in-memory file system, stdout is captured byte for byte, and files the
  run writes (`.tree`, `.map`) are returned.
- `web/worker.js`: the page starts a Web Worker per run and terminates it
  afterwards (with any thread workers), which makes Cancel immediate and
  gives the memory back. Emscripten 4 and later start the threaded build's
  thread workers from the script that loaded it, i.e. `worker.js`, under
  the name `em-pthread`; `worker.js` then only loads `imafft-mt.js`, which
  starts the thread.
- `web/app.js`, `web/viewer.js`, `web/formats.js`: the page, the viewer,
  FASTA/CLUSTAL/PHYLIP reading.

## Testing

```sh
make test-web             # the regression corpus (169 cases), both builds
node tests/web_run.mjs --build mt --threads 8 -k 'linsi' -v   # a selection
```

`tests/web_run.mjs` runs the cases in node the way the page runs them
(fresh instance, in-memory files, `runner.js`) and compares stdout, exit
status and tree/map files byte for byte with `tests/expected-imafft/`, the
native `imafft`'s own outputs (as `make selftest` does), including the
`strict_*` cases, which must be refused.

Results with Emscripten 7.0.5 and IMAFFT v1.1.1: 169/169 identical,
single-threaded and with `--thread 4`.

## Licence

BSD 3-Clause, as IMAFFT and MAFFT. IMAFFT is an independent project, not an
official MAFFT release. Please cite MAFFT (Katoh & Standley 2013,
*Mol. Biol. Evol.* 30:772-780). `web/examples/rhodopsin.fa` is MAFFT's
sample input; `web/examples/dna.fa` is a synthetic test set from IMAFFT.
