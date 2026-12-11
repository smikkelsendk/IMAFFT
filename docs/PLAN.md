> **IMAFFT note.** This is the design and porting log written while the code
> was CMAFFT, the MAFFT-identical port; it keeps the names of that time
> (`cmafft`, `cmafft-compat`, `tests/expected-cmafft/`).  In IMAFFT these
> are `imafft`, `imafft-quirks` and `tests/expected-imafft/`.

# cmafft — porting plan

Goal: a single C binary, `cmafft`, that produces **byte-identical** output to
upstream MAFFT for the supported strategies, with no shell script, no helper
programs, no temp files and no global mutable state.

Upstream reference: `mafft-upstream/` (GitLab `sysimm/mafft`, commit
`0a2319b`, 2025-12-11), installed locally in `ref/`.  Both are git-ignored.

## Scope

In: FFT-NS-1/2, FFT-NS-i, NW-NS(-i), L-INS-i/1, G-INS-i/1, E-INS-i,
`--auto`, `--add`/`--addfragments`/`--addlong`/`--addfull`/`--keeplength`,
`--adjustdirection(accurately)`, `--parttree`/`--dpparttree`, scoring options
(`--bl`, `--jtt`, `--tm`, `--kimura`, `--op`/`--ep`, `--aamatrix`),
output formats (fasta, `--clustalout`, `--phylipout`, `--reorder`,
`--treeout`), threads.

Out: RNA structural aligners (`extensions/`, `--mccaskill`, `--contrafold`,
Q/X-INS-i), `mafft-homologs`, `mafft-sparsecore`, MPI, ASH / dash / BLAST /
FASTA / LAST based pair modes.

## Verification tools

| tool | what it does |
|---|---|
| `tests/run_tests.sh` | runs the 66 cases in `tests/cases.txt`; compares stdout + exit code with `tests/expected/` (made by upstream) and reports timings |
| `tools/trace_stages.sh` | reruns upstream with logging wrappers in place of its helper programs; stores argv/stdin/stdout/temp files per stage → per-stage oracle |
| `tools/coverage.sh` | gcov build of upstream run on the corpus → list of functions that are actually executed |
| `tools/gen_testdata.py` | deterministic simulated protein/DNA corpus |

Upstream was confirmed deterministic on the whole corpus (two runs identical).

## What actually runs (coverage, 2026-11-30)

309 of 786 functions run; ~10.6k executable lines, in ~18k lines of
executed functions. Upstream has ~94k raw lines. Untouched files: `Lalignmm.c`,
`MSalign*.c`, `SAalignmm.c`, `nj.c`, `rna.c`, `suboptalign11.c`.

The pipelines used by the corpus (from `trace_stages.sh`):

| pipeline | cases |
|---|---|
| `disttbfast → f2cl` | FFT-NS-1/2, NW-NS, scoring/format/edge cases (30) |
| `disttbfast → dndpre → dvtditr` | FFT-NS-i, NW-NS-i |
| `tbfast` | L-INS-1, G-INS-1 |
| `tbfast → dvtditr` | L/G/E-INS-i |
| `countlen → …` | `--auto` picks one of the above |
| `countlen → disttbfast` | `--add`, `--add --keeplength` |
| `countlen → dndpre → pairlocalalign → addsingle` | `--addfragments`, `--addlong`, `--addfull` |
| `makedirectionlist → setdirection → disttbfast` | `--adjustdirection*` |
| `splittbfast` | `--parttree`, `--dpparttree` |
| `replaceu/restoreu` | `--preservecase`, `--anysymbol` |

## Target architecture

```
src/
  cli.c          option parsing + strategy selection (replaces mafft.tmpl)
  seqio.c        FASTA reading, name handling, output formats (replaces f2cl, io.c parts)
  alphabet.c     residue encoding, U/T + case handling (replaces replaceu/restoreu)
  scoring.c      matrices (BLOSUM/JTT/TM/DNA/user), gap penalties → aln_params
  distance.c     k-mer (6mer) distances, pairwise-DP distances
  tree.c         guide tree (UPGMA variants), sequence weights, tree I/O
  pairwise.c     global / local / genaf pairwise DP (Galign11, Lalign11, genalign11)
  profile.c      profile–profile DP (Salignmm, partSalignmm, Dalignmm)
  fftanchor.c    FFT anchoring (Falign, fft.c, fftFunctions.c)
  progressive.c  tree-driven merge loop (shared by disttbfast/tbfast)
  refine.c       iterative refinement (dvtditr, tditeration)
  add.c          --add family (addsingle, addfunctions)
  direction.c    --adjustdirection (makedirectionlist, setdirection)
  parttree.c     --parttree / --dpparttree (splittbfast)
  cmafft.h       public API
```

Rules:

1. **No mutable globals.** Settings live in a read-only `aln_params` built once
   by `cli.c`; data in an `msa` struct; scratch memory in a per-thread
   `workspace` passed explicitly. This replaces upstream's ~270 globals and
   ~780 function-local static buffers (and their TLS variants).
2. **No temp files.** Stages pass data structures in memory.
3. **The library does no I/O to stdout/stderr** except through a logging
   callback; `cli.c` owns I/O.
4. **Byte-identical first, faster second.** A module must match the oracle
   before it is optimised. Keep float/double choices and loop order where they
   affect results; record any intentional deviation in this file.

## Testing levels

Agreed 2026-12-01: the full verification after every step made progress
slow.  Byte identity makes late detection cheap (a failing case is
bisected over small commits), so testing has two levels:

- **Inner loop, per feature or optimisation (minutes):** `make quick`,
  narrowed to the work at hand (`QUICKSETS=m4add QUICKK=add`): the
  matching regression cases, 30 fuzz cases per set with fixed seeds
  (upstream's outputs come from `build/fuzz_cache/`, so only cmafft runs)
  and one threaded set.  Plus the module's unit test if it has one, a new
  regression case for a new option, and for kernel work the exactness
  argument / `diff_profile` and a small real-data sample
  (`realbench.py run --filter BBS1 --modes fftnsi --no-time -j 32`).
  Commit locally after each feature.
- **Gate, once per set of features or optimisations (hours):**
  `make gate` (= `make check` + `make realcheck`), a 2000-case fuzz of
  each affected option set, mutation checks for new differential tests,
  then update PLAN.md.  A difference found here is bisected over
  the local commits.
- **Not part of either:** timing runs (`realbench.py run -j 1`) measure
  progress; they are run when optimising, on an idle machine.

## Milestones

| # | milestone | cases that must pass |
|---|---|---|
| M0 | foundation: oracle, corpus, coverage, stage traces | ✅ done |
| M1 | `seqio` + `scoring` + `kmer` + `tree` + `dpalign` + `fftalign` + `msalign` + `progressive` → FFT-NS-1/2, NW-NS | ✅ 29 cases; no upstream code left in `src/` |
| M2 | `refine` → FFT-NS-i, NW-NS-i | ✅ +6 (35 cases) |
| M3 | `pairwise` + `tbfast` path → L/G/E-INS-1/i | ✅ +16 (51 cases) |
| M4 | `--auto`, `--add*`, `--adjustdirection*`, `--preservecase`/`--anysymbol` | ✅ +13 (64 cases) |
| M5 | `parttree` | ✅ +2 (66 cases, the whole corpus) |
| M6 | threads, then performance work (memory layout, SIMD in DP inner loops, fewer copies) | ✅ threads (output independent of the thread count) + first kernel work; see M6 result |
| M7 | real-data harness: BAliBASE 3 + HomFam families in git-ignored `bench/`, `tools/realbench`, `make realcheck` (byte identity, all modes); speed baseline | ✅ harness, all BAliBASE identical, baseline (see M7 result); final speed table at the end |
| M8 | missing options, in this order: `--auto` on >= 20000 sequences; `--retree 0` (FFT-NS differs); `--treeout`, `--aamatrix`; `--add` with L/G/E-INS, `--addfragments` with `--localpair`/`--6merpair`, `--mapout` | ✅ all items; gate passed (96 regression cases, BAliBASE realcheck, 2000-case fuzz of 10 sets); see "M8 result" |
| M9 | performance against the M7 baseline (DP loop, `match_calc`, refinement thread scaling, memory with many threads, remaining single-threaded stages); HomFam timings; final speed table | ✅ 1.4-3.5x upstream on one thread, 3.9-7.3x on 16 (BAliBASE), all identical; see "M9 result" |
| M10 | more options, by likely use (2026-12-01): `--merge`; `--large` with `--add`; `--auto` on >= 200000 sequences; `--unalignlevel`/`--allowshift` | ✅ all four items (see "M10 result"); gate passed 2026-12-02 (5 pre-existing bugs found and fixed) |
| M11 | `--addprofile` (user, 2026-12-02) | ✅ see "M11 result" |

Inside each milestone, modules are checked first against the per-stage traces
(e.g. the distance matrix / guide tree `disttbfast` writes to `trace` and
`order`) and then end to end.

## How each milestone is ported

Rewriting MAFFT's kernels from scratch would be risky: results depend on
cross-call state (for example `A__align` reuses profiles based on static
"previous call" variables) and on exact floating point order. Each
milestone therefore goes through three phases, with the regression tests
green after every step:

1. **Transplant.** Copy the upstream files a pipeline needs into `src/`,
   turn the stage `main()`s into functions that read and write in-memory
   streams, and drive them from `cli.c`. Output is identical by construction.
2. **Prune.** (a) `unifdef` resolves constant conditionals and drops the
   pthread code; each file is checked to preprocess to the same tokens.
   Functions the linker reports as unreachable (`--gc-sections`) are deleted.
   (b) Branches for options cmafft will never support are removed by hand.
3. **Restructure.** Split into the modules above, replace globals with
   `aln_params` / `workspace` structs, replace in-memory FASTA hand-offs with
   data structures, then optimise.

### M1 result

All of FFT-NS-1/2 and NW-NS runs on new, global-free modules (6.8k lines,
built with `-Wall -Wextra`):

| module | replaces (upstream) |
|---|---|
| `cli.c` | `mafft.tmpl` (option handling, strategy selection) |
| `seqio.c` | `f2cl`, input parsing in `io.c` |
| `scoring.c`, `matrices.c` | `constants()`, `blosum.c`, `JTT.c` |
| `kmer.c` | 6-mer distances in `disttbfast.c` |
| `tree.c` | guide tree, leaf order, weights (`mltaln9.c`) |
| `progressive.c` | `disttbfast()` / `treebase()` |
| `dpalign.c` | `G__align11`, `A__align` (incl. profile cache and reuse) |
| `fftalign.c` | `Falign`, `Falign_udpari_long`, `fft`, `fftFunctions.c` |
| `msalign.c` | `MSalignmm` (linear memory, > 30 kb) |

All scratch memory lives in a `dp_workspace`; scoring is an immutable
`scoring` struct. The order of floating point operations, and upstream
quirks that affect results, are kept on purpose and documented at the
places they occur.

Verification: 29/29 regression cases; differential tests against
upstream's own code (`make unit`); 2000/2000 random comparisons; 33 kb
inputs for the memsave path. Larger benchmarks (1000 proteins x 300 aa,
200 x 3 kb DNA): identical output, 7-17% faster than upstream, similar
memory.

### M2 result

FFT-NS-i and NW-NS-i (`--maxiterate N`) run in-process:

| module | replaces (upstream) |
|---|---|
| `refine.c` | `dndpre` main (distances from the alignment, incl. the 3-decimal rounding of the `hat2` file), `dvtditr` main (tree, conserved-block anchors via `searchAnchors`, segments), `TreeDependentIteration`, `treeOperation.c` (unrooted tree, branch weights, per-branch sequence weights) |
| `spscore.c` | `naivepairscore11`/`naivepairscorefast`, `intergroup_score` (shared with `progressive.c`) |
| `fftalign.c` | gained `memsave` (upstream `alg 'M'` inside `Falign`, used by dvtditr when the alignment is > 50 000 columns) |

`cli.c` builds the `dndpre`/`dvtditr` argument vectors as the script does and
parses them with stage-specific parsers (dndpre gets no gap penalties;
dvtditr gets `-f`/`-Q`/`-h` but not `-g`, and `-Q` < 100 becomes 2.0).

Verification: 35/35 regression cases; 1000 random `m2` cases (M1 options
plus a forced `--maxiterate`) identical (one needed ~9 min per program and
was compared without the timeout); 1/2 sequences, conserved inputs that
split into segments, and 51 kb DNA (memsave in both stages) checked by hand.
Coverage of `refine.c` over random inputs: everything except the distance
clamps (negative / > 9) and error exits.

Mutation checks: the regression cases catch missing hat2 rounding, missing
MINLEN and the iteration direction; the fuzz additionally catches perturbed
branch weights.  Not caught by either: the `minimumweight` floor (weights
< 1e-5 need large trees) and the doubled gap-row term in `intergroup_score`,
which adds nothing because the gap row of the score matrix is zero for all
built-in models (kept anyway, as upstream).  No separate differential unit test was written for M2; the
end-to-end oracle covers the same ground.

### M3 result

L-INS-1/i, G-INS-1/i and E-INS-1/i (`--localpair`, `--globalpair`,
`--genafpair`, with or without `--maxiterate`) run in-process:

| module | replaces (upstream) |
|---|---|
| `pairwise.c` | `pairlocalalign()` as called by tbfast (all pairs, `score2dist`, X removal), `L__align11`, `L__align11_noalign`, `genL__align11`, `G__align11_noalign` (`G__align11` is `dp_align11`) |
| `localhom.c` | `LocalHom` lists: `putlocalhom2`, `calcimportance_half`, `fillimp` + `movereg(_swap)`, `fastshrinklocalhom_half` / `msshrinklocalhom_fast_half`, the hat3 text round trip (`%7.5f`, `readlocalhomtable2_half`) |
| `tbfast.c` | `tbfast` main + `treebase()` for constraint 2, alg 'A' |
| `dpalign.c` | gained the constrained `A__align` (impmtx added to the match scores, `Atracking_localhom`) and `partA__align` (`dp_align_profile_part`) |
| `fftalign.c` | gained `Falign_localhom` (segment mode, `commongappick_record` gap maps) |
| `refine.c` | gained the constrained `TreeDependentIteration` (`counteff_simple` before `treeCnv` clamps lengths, constraint bonus in `mscore`/`tscore`, one segment) |
| `halfmtx.c` | gained the hat2 text round trip (`%#6.3f` written, read back six characters at a time) |

`cli.c` builds tbfast's argument vector as the script does
(`_ <pairlocalalign options> _ -+ $iterate <tbfast options>`) and parses
each part with its own parser; dvtditr gets `-l $weighti`.  New options:
`--lop --lep --lexp --LOP --LEXP --gop --gep --gexp`.

Upstream quirks kept on purpose (see comments in the code):
- The constraint matrix (`impmtx` in Salignmm.c and partSalignmm.c) is a
  persistent buffer; only `lgth1 x lgth2` is cleared per call, and row
  `lgth1` (left over from earlier calls) is added to the last DP row when
  terminal gaps are scored.  That row's values are never compared, so this
  cannot change the output (a mutant that clears it passes everything);
  `lh_impmtx` keeps upstream's buffer behaviour anyway.
- dvtditr sees the distances and blocks only through the hat2/hat3 text
  files (3 and 5 decimals); tbfast itself uses the unrounded values.
- `partA__align` has no extension penalty and uses `>` where `A__align`
  uses `>=`.
- dvtditr passes a single sequence through (FFT-NS-i's dndpre refuses it).

Verification: 51/51 regression cases; 2300 random `m3` cases (M1 options,
pairwise gap options, a forced `--localpair/--globalpair/--genafpair` with
0/2/16/1000 iterations) identical; 1/2 sequences, all-gap sequences, X
residues, and a 2-residue sequence among 600-residue ones (G-INS distances
wider than the hat2 field) checked by hand.

Mutation checks (8 mutants; regression cases, and 300 random `m3` cases for
four of them):
- caught by the regression cases: hat2 read back unrounded (2 cases),
  `importance` used instead of the average with `rimportance` (12),
  `swap` of the constraint direction ignored (15), `>=` instead of `>` in
  `partA__align` (1).
- not caught by either: the stale `impmtx` row (see above, cannot change
  the output), the hat3 `opt` value (`( opt + 0.00 ) / 5.8 * 600`) not
  recomputed, and the `minimumweight` floor in `counteff_simple`.
- the 0.001 clamp of branch lengths in the constraint weights is caught
  only by the fuzz (1 of 300 cases).

### M4 result

`--auto`, `--anysymbol`/`--preservecase`, `--adjustdirection(accurately)`,
`--add` (with `--keeplength`, `--maxiterate`) and `--addfragments` /
`--addfull` / `--addlong` (with `--keeplength`) run in-process:

| module | replaces (upstream) |
|---|---|
| `alphabet.c` | `replaceu`, `restoreu` (titles carry `_os_<i>_oe_` while aligning, which shortens long titles exactly as upstream; `restoreu -Y` takes the keeplength deletions) |
| `direction.c` | `makedirectionlist` (alg `m`, mode `a`: shared 6-mers, or local DP scores with `-d`; contrast order with libc `qsort` and upstream's `int` comparator), `setdirection` |
| `add.c` | `addfunctions.c` for `--add`: `findcommongaps`, `restorecommongaps`, `findnewgaps`, `insertnewgaps` + `profilealignment`, `recordoriginalgaps`, `deletenewinsertions_whole`, `restoreoriginalgaps` |
| `addsingle.c` | `addsingle` (multidist `-d`): `addonetip`, the per-sequence `treebase` with `fastshrinklocalhom_one` / `dontcalcimportance_firstone`, the gap lists (`makenewgaplist`, `gaplist2alnx`, `insertgapsbyotherfragments_compact`, ...), `smoothing1/2`, `dorealignment_tree` + `profilealignment2`, `deletenewinsertions_whole_eq` |
| `pairwise.c` | gained `pairlocalalign -Y` (existing x added pairs only) |
| `progressive.c` | gained `nadd` (`mergeoralign`: merges inside the existing alignment are skipped, new columns are written as `=` and inserted into all aligned sequences) |
| `refine.c` | gained dvtditr `-K nadd` (branches that split the existing alignment are skipped) and `-B` (one segment); dndpre `-Z` |
| `halfmtx.c`, `localhom.c` | the `hat2n` (`WriteHat2_part_pointer`) and `hat3` (`readlocalhomtable_one`) text round trips |
| `cli.c` | `--auto` (countlen and thresholds, placed before the strategy-dependent settings as in the script), `--add*` file handling, the fragment rules of the script, the dndpre / pairlocalalign / addsingle argument vectors |

Upstream details kept on purpose:
- `newgapstr` is a global upstream, so the gap character `=` also applies
  to the 1x1 aligner inside Falign; `--leavegappyregion` (global
  `legacygapcost`) also applies inside `profilealignment(2)`.
- A__align's buffers are shared between the merges and `profilealignment`
  (one workspace), as upstream's statics are.
- `dorealignment_tree` sorts with libc `qsort` (not stable), as upstream.

Not supported (cli.c refuses): `--add` with L/G/E-INS (tbfast `nadd`),
`--addfragments` with `--localpair` or `--6merpair` (addsingle without
`-d`), `--addtotop/--addtoroot`, `--addprofile`, `--mapout`, `--auto` on
>= 20000 sequences.

Verification: 64/64 regression cases; random cases identical: `m4frag`
1500, `m4add` 1000, `m4dir` 500, `m4any` 500, `m4auto` 300 (new option
sets in `fuzz_compare.py`: generated base alignments with gap runs and
all-gap columns, add files with fragments and empty lines, reverse
complements, unusual symbols, long titles), plus `m1` 500, `m2` 300,
`m3` 300; >100 sequences for `--adjustdirectionaccurately` by hand.

Mutation checks (12 mutants, the 13 M4 regression cases): caught are the
`=` marking in `profilealignment`, the contrast-order comparator, the
hat2n rounding, `smoothing2`, and the `_os_` prefix length.  Equivalent:
pass 1 of `mergeoralign` (pass 2 sets the same values for single added
sequences).  Not caught by the regression cases but by 300 random
`m4frag` cases: the `qsort` comparator in `dorealignment_tree` (51
differences), the negative branch length clamp of the add tree (3), the
length condition in `addonetip` (18), the hat3 `%7.5f` rounding (2), the
importance factor 0.5 (157).  `--leavegappyregion` inside
`profilealignment` was found by the `m4frag` fuzz (a real porting bug);
300 `m4add` cases do not reach it.

### M5 result

`--parttree`, `--dpparttree` (with `--partsize`, `--groupsize`, `--retree`)
run in-process:

| module | replaces (upstream) |
|---|---|
| `parttree.c` | `splittbfast` main, `splitseq_mq` (recursive split: representatives, their UPGMA tree, assignment to the nearest one), `pairalign`, `alignparaphiles`, the 6-tuple self scores and distances (`localcommonsextet_p` with its memo), DP distances (`-U`, `G__align11_noalign` with `n_disLN`, -1200/-60), distances from the previous pass's alignment (`-Z`, `naivepairscore11`), group titles (`-s`) |
| `pairwise.c` | gained `pairwise_global_score` / `pairwise_ws_new_matrix` (G__align11_noalign with any matrix) |
| `alphabet.c` | `restoreu` now finds the original record from the `_os_<i>_oe_` number (splittbfast's output can be reordered with `--reorder`), and checks the first 10 title characters as upstream |
| `seqio.c` | `seqset_guess_type` (the type detection of `seqset_parse_input`, used per pass) |
| `cli.c` | the splittbfast argument vector and parser, one run per pass (`cycle` passes; the second and third read the previous output afresh, as `pre` → `infile`), the script's parttree rules (`--add` impossible, `--maxiterate` > 1 impossible, `--retree 0` resets `--maxiterate`, `--dpparttree`/`--groupsize` force one pass, output order from splittbfast) |

Upstream details kept on purpose:
- `rand()` is never seeded in splittbfast, so every run draws from glibc's
  initial state.  `parttree.c` carries a copy of glibc's TYPE_3 generator
  seeded with 1 (checked against libc `rand()` for 5M draws), one per pass,
  since each pass is a new process upstream.
- libc `qsort` with upstream's comparators (`dcompare` ties are possible
  for identical sequences).
- The switch to the linear-memory aligner (`len > 10000`) stays on for the
  rest of the pass; A__align is called without profile reuse
  (`calledbyfulltreebase = -1`).
- `shimon` (an identity hint) reads `pointt[orilen-6]`, which can lie past
  the tuple list when residues were skipped (reads the calloc'ed zeros).
- Group titles are cut to 255 characters (`tmpname[B-1]`); f2cl cuts them
  to 254 except when the script skips f2cl (FASTA with `--linelength -1`).
- `--maxiterate 1` fails upstream (dvtditr finds no hat2); cmafft exits 1
  as well.

Not supported: `--fastaparttree` (needs fasta34), `--treeout`,
`--memsave` (upstream passes `-M -B` to splittbfast, whose parser stops at
`-B` and then, from reading the source, ignores the rest including `-i`), `--outnum`.

Verification: 66/66 regression cases (the whole corpus); 2250 random `m5`
cases identical on the final code (1300 earlier ones found the `restoreu`
order and the title length bugs) (new option set: M1 options, `--partsize 1/3/5/10`,
`--groupsize 1/2/3/10`, `--anysymbol`, `--adjustdirection`,
`--maxiterate 1`, `--retree 0`, `--reorder`; inputs with up to 250
sequences, duplicated sequences and 255-character titles); edge inputs by
hand: all-identical sequences (`alignparaphiles`), sequences with < 6
residues or < 6 known residues, a single sequence, 12 kb DNA (memsave),
runs of `n`/`X`; 3000 proteins x 300 aa with both modes.  Line coverage of
`parttree.c` over these: 98%, everything except error exits.

Mutation checks (10 mutants; the 2 regression cases and 150 random `m5`
cases): caught are no random picks (2 / 46 differences), the 0.70
threshold for dropping representatives (1 / 29), the DP extension
penalty (1 / 10), the nucleotide length factors (16), the merge order of
the two groups (4), the identity shortcut in the assignment (1),
`alignparaphiles` (1).  Equivalent: recomputing the distances when the
representative is the parent's (`qinoya`).  Not caught: the `-Z` case
that sets `maxdist` to 0 when the most distant sequence is identical to
the representative (needs identical sequences aligned differently by pass
1), and the length tie-break in `dcompare` (needs equal distances and self
scores with different lengths).

### M6 result

`--thread N` (and `--thread -1` = one thread per online CPU) runs the
expensive stages on N threads.  **The output never depends on N**: it is
byte-identical to upstream `--thread 0` (and to upstream `--thread N
--threadit 0`, upstream's deterministic threaded mode).  Upstream's
threaded iterative refinement is not reproducible (two `--thread 4` runs
of FFT-NS-i or L-INS-i give different alignments), so it cannot be a
target; upstream's threaded progressive stages give the same output as
single-threaded ones.  Thread counts follow the script: `--thread N` for
the distances and the all-pairs stage, `--threadtb` (default min(N, 16))
for the progressive trees, `--threadit` (default min(N, 8); cmafft uses min(N, 4) since M9, see
"M9 result") for the refinement.  The caps matter on this machine: with 16 or 32 speculative
trials, refinement was slower than with 8 (L-INS-i 100 x 400: 13.4 s with
8 slots, 18.4 s with 16, 28.5 s with 32).

| stage | module | how |
|---|---|---|
| 6-mer distances | `kmer.c` | rows in parallel (`par_for`), per-thread tuple tables |
| distances from an alignment (FFT-NS-2 second tree, dndpre) | `progressive.c`, `refine.c` | rows in parallel |
| all-pairs alignment (L/G/E-INS, `--addfragments` etc.) | `pairwise.c` | rows in parallel, per-thread workspaces; localhom blocks of row i are written by one thread |
| progressive merging (FFT-NS, NW-NS, L/G/E-INS) | `progressive.c`, `tbfast.c` | steps run as soon as both children are done (`par_tree`, lowest step first), per-thread `dp_workspace`; rows are reallocated per step for the rows a step owns |
| iterative refinement (FFT-NS-i, NW-NS-i, x-INS-i) | `refine.c` | speculative: workers run the next trials on the current alignment while one thread commits them in upstream's order; an accepted trial makes later ones stale (dropped, rerun on the new alignment); stale trials stop between Falign segments (`dp_fft_args.cancel`) |

`parallel.c` holds the primitives (`par_for`, `par_run`, `par_tree`,
`par_sync`).

Why this is exact:
- Profile reuse in A__align (`previousfirstmem` etc.) is exact: with reuse
  disabled 300/300 random m1 cases were identical, so per-thread
  workspaces whose reuse chains differ from the serial one are safe.
- Each tree step reads and writes only the rows of its own subtree (and
  `nlen`/`fftlog` of its two representatives, and the `cpmxhist` of its
  children), so steps on disjoint subtrees are independent.  `alloclen`
  only sizes buffers.
- Upstream switches to the memsave aligner for the rest of the tree at the
  first step (in step order) with a group longer than 30000; this depends
  on the order of the steps.  A parallel step that would need it aborts
  the parallel run, and the whole tree is redone serially from a copy.
- `--add` merges (`mergeoralign` '2') change rows outside the merged
  groups (`add_insertnewgaps`), so `--add` trees stay serial (upstream also
  disables threads there: `nthreadtb > 0 && nadd == 0`).
- In refinement a trial is a function of the current alignment and its
  branch only (cut, history, convergence and oscillation are evaluated at
  commit).  The alignment is only changed when no trial is running.

Single-thread kernel work (all exact, see the comments in the code):
- `sp_pairscore` / `sp_intergroup_score`: every term is an integer
  (`amino_dis`; `amino_dis_consweight_multi` when `dis_integral`, i.e. no
  non-integer `-c` weight), so the sums are kept in `long long`; the
  double result is the same.  `sp_pairscore` walks the strings in place
  instead of copying them without common gaps.
- `match_calc`: upstream sums only the non-zero profile entries (sparse
  tables built on `initialize`); summing all entries in the same order
  gives the same doubles (the skipped products are +-0) and vectorises.
- Tried and dropped: splitting the DP inner loop of A__align into a
  vectorised vertical pass and a serial horizontal pass (slower);
  `-march=native` (no gain).

Benchmarks (i9-13900K, wall seconds; upstream `--thread 16` is
upstream's own threading, non-deterministic for the `-i` rows; every
cmafft output identical to upstream `--thread 0`):

| case | upstream t0 | upstream t16 | cmafft t0 | cmafft t16 |
|---|---|---|---|---|
| FFT-NS-2, 2000 x 300 aa | 11.23 | 4.58 | 8.89 | 3.14 |
| FFT-NS-2, 300 x 1.5 kb DNA | 10.48 | 2.68 | 10.74 | 2.30 |
| NW-NS-2, 500 x 300 aa | 1.79 | 1.42 | 1.49 | 0.71 |
| G-INS-1, 100 x 400 aa | 4.16 | 0.49 | 3.31 | 0.34 |
| L-INS-i, 100 x 400 aa | 37.62 | 11.83 | 29.77 | 12.15 |
| FFT-NS-i, 100 x 400 aa | 36.06 | 8.60 | 27.38 | 8.13 |
| FFT-NS-i, 500 x 300 aa | 455.86 | 109.44 | 351.65 | 108.81 |

(Inputs from `tools/gen_testdata.py`'s `evolve`, not in the repo.)  A
4 x 31 kb + 6 x 600 DNA set with `--thread 8`, with and without `--nofft`,
is identical too and goes through the memsave fallback (parallel tree
aborted, redone serially).

Verification: `make check` (now also 50 cases each of m1, m2, m3, m4add,
m5 with `--thread 4` for cmafft only: `fuzz_compare.py --thread N`).
Large runs with `--thread 8`: 1000/1000 m1, 1000/1000 m2, 300/300 m3;
earlier versions of the code: 150 cases of every set with `--thread 4`.

Mutation checks: not dropping stale trials after an accept (38/60 m2
cases differ); a tree scheduler that ignores the dependencies (45/60 m1,
18/30 m3); `match_calc` summing in reverse order (1/100 m2: the order of
additions rarely reaches the output, so the exactness of the dense
`match_calc` rests on the argument above and on `diff_profile`).

### M7 result (harness and speed baseline)

`tools/realbench.py fetch` puts BAliBASE 3.0 (386 inputs: 218 full-length
BB + 168 homologous-region BBS, 4-142 sequences) and HomFam (94 families,
93-93,681 sequences: the reference sequences without gaps + the test
sequences) in the git-ignored `bench/`.  `realbench.py run` aligns each
input in 7 modes (`--auto`, FFT-NS-2, FFT-NS-i, L/G/E-INS-i, `--parttree`)
with upstream `--thread 0` (cached in `bench/out/ref/`) and cmafft at the
given thread counts, and compares bytes, wall time and peak RSS.

Identity: all 386 x 7 BAliBASE runs are byte-identical, cmafft at
`--thread 0` and `--thread 4` (`make realcheck`), and at `--thread 16` in
the timed run below.

Speed baseline (the 24 BAliBASE inputs with >= 80 sequences, one case at
a time, idle i9-13900K; summed wall seconds over the 24 inputs):

| mode | upstream | cmafft 1 thread | x | cmafft 16 threads | x |
|---|---|---|---|---|---|
| `--auto` (L-INS-i here) | 146.5 | 115.9 | 1.26 | 33.7 | 4.35 |
| FFT-NS-2 | 8.7 | 4.2 | 2.06 | 2.3 | 3.77 |
| FFT-NS-i | 77.8 | 67.0 | 1.16 | 19.2 | 4.05 |
| L-INS-i | 190.8 | 155.7 | 1.23 | 48.0 | 3.98 |
| G-INS-i | 176.7 | 154.6 | 1.14 | 45.8 | 3.85 |
| E-INS-i | 191.5 | 180.7 | 1.06 | 52.5 | 3.65 |
| `--parttree` | 8.9 | 4.8 | 1.85 | 4.8 | 1.86 |

Peak memory: single-threaded cmafft is at or below upstream (largest case
54 vs 62 MiB).  With 16 threads it is up to ~390 MiB (mean ~110 MiB, FFT-NS-i
~200): per-thread workspaces and the speculative refinement trials.
Harmless at this size; to check on HomFam before anything is tuned.

Short runs flatter cmafft (upstream's script and temp files cost ~0.2 s
per run), so FFT-NS-2's 2x is partly start-up.  The slow modes are the
honest single-thread comparison: 1.06-1.26x, i.e. the kernels are about
upstream's speed; threads give ~4x.  HomFam timings (large N) not taken
yet.

### M8 result

All the planned missing options are ported, identical to upstream:

| option | how |
|---|---|
| `--large` / `--memsavetree`, `--auto` on 20000-199999 sequences | compact guide tree (`kmer_nearest`, `guide_tree_compact`, `msa_nearest`) |
| `--retree 0` | `noalign` in progressive/tbfast; the input is written unaligned |
| `--treeout` | `guide_tree_newick` (last tree wins), written as `<infile>.tree` |
| `--aamatrix` | `matrix_user` (loadaamtx with fgets/feof semantics) |
| `--add` with L/G/E-INS(-i) | tbfast's nadd path in `tbfast.c` (shares `add_merge_plan` with disttbfast) |
| `--addfragments/--addfull/--addlong` with `--localpair` | addsingle without `-d`: all-pairs distances, full constraint table (`lh_full_*`) |
| same with `--6merpair` (and `--auto` on large fragment inputs) | `kmer_distance_add` (existing rows only) |
| `--mapout` / `--mapoutfile` | `deletemap_text` in cli.c, written as `<addfile>.map` |

Still refused: `--compactmapout`, `--10merpair` with fragments, and the
options listed under "Not supported" in README.md.

Upstream quirks kept: with the full constraint table (`--addfragments
--localpair`) `fillimp` still swaps block coordinates when `orinum1 >
orinum2`, although the full table is already oriented; struct copies of
the list heads share the rest of each list.

Gate (2026-12-01): `make gate` passed (96 regression cases, unit tests,
random cases, all 386 x 7 BAliBASE runs at `--thread 0` and `4`), and a
2000-case fuzz (seed 8) of m8large, m8retree, m8treeout, m8aamatrix,
m8addpair, m8fragpair, m8mapout, m4add, m4frag, m4any is identical.  The
first gate run found 6 failures with `--anysymbol --keeplength`: a
use-after-free in `anysymbol_restore` (pre-existing since M4).  A valgrind
sweep (`CMAFFT=` wrapper running `valgrind --error-exitcode=99`, every
fuzz set, small inputs) then found a one-element heap overflow in
`add_restorecommongaps`, inherited from upstream's `restorecommongaps`;
both are fixed (417c299), output unchanged.

### M9 result

All changes keep the output byte-identical; each says why in the code.

Kernels (single thread):

| change | where | why it is exact |
|---|---|---|
| `match_calc` sums only the rows of each profile that have a non-zero entry (DNA: ~4 of 26), keeps 16 columns in registers across the rows, AVX2 clone (`target_clones`) | `dpalign.c` | left-out products are +-0; each column keeps upstream's order of additions; no FMA (`-ffp-contract=off`) |
| DP row loops of A__align, the constrained part aligner and G__align11: indexed, branch-free (`sel_gt` = `maxsd`, `sel_gt_i`/`sel_ge_i` = `comisd` + `cmov`, inline asm; C fallbacks) | `dpalign.c` | the same comparisons, so the same ties, +-0 and NaN behaviour; the compiler had turned some ternaries into branches (1.5 G mispredicts) |
| `lh_fill_imp`: block start/end columns from a per-row residue-to-column map instead of `movereg`'s scan per pair and block | `localhom.c` | the same columns (`movereg` kept for out-of-range coordinates) |
| `sp_pairscore`: one pass with a gap state, gap-gap columns skipped 16 at a time (SSE2) | `spscore.c` | integer sums; checked against the old loop on 7 M random gapped pairs |
| stale refinement trials stop inside the DP (every 32 rows) | `dpalign.c`, `fftalign.c` | the trial is discarded anyway; profile reuse is never used in refinement |

Threads (stages that were single-threaded):

| stage | how |
|---|---|
| `--addfragments/--addfull/--addlong` (addsingle) | the added sequences in parallel (`par_for`); serial if the memsave switch could happen (2 x (alignment length + longest addition) > 50000) or with constraints (`calcimportance` writes shared lists) |
| `--parttree` | the group alignments are recorded in upstream's order and run as a dependency graph (`par_dag`, new): each after the last earlier one touching any of its rows; a realloc or the memsave switch aborts and everything is redone in order |
| `--adjustdirectionaccurately` | the scores within each step, and the self scores, in parallel |

Memory: the progressive tree builds each step's member list when the step
runs and frees the children's (all lists at once are O(nseq x depth));
`guide_tree_weights` walks from each leaf up the parents instead (same
operations per sequence, same order).  rrm (27,610 sequences, `--auto`):
236 -> 120 MiB on one thread (upstream 143).

Tried and dropped: a two-row interleaved DP loop (2-3%: the loop is
throughput-bound, IPC 4.4, not latency-bound); `sp_intergroup_score` with
gap-gap skipping (slower: refinement groups have few gap-gap columns);
a branch-free `local_align` (no gain).

Final speed table (the M7 set: the 24 BAliBASE inputs with >= 80
sequences, one case at a time, idle i9-13900K; summed wall seconds;
all 168 x 2 runs identical; M7 ratios in brackets):

| mode | upstream | cmafft 1 thread | x | cmafft 16 threads | x |
|---|---|---|---|---|---|
| `--auto` (L-INS-i here) | 146.5 | 92.2 | 1.59 (1.26) | 21.7 | 6.76 (4.35) |
| FFT-NS-2 | 8.7 | 2.5 | 3.54 (2.06) | 1.5 | 5.74 (3.77) |
| FFT-NS-i | 77.8 | 45.7 | 1.70 (1.16) | 12.9 | 6.03 (4.05) |
| L-INS-i | 190.8 | 117.1 | 1.63 (1.23) | 29.5 | 6.48 (3.98) |
| G-INS-i | 176.7 | 76.2 | 2.32 (1.14) | 24.3 | 7.26 (3.85) |
| E-INS-i | 191.5 | 137.6 | 1.39 (1.06) | 31.1 | 6.16 (3.65) |
| `--parttree` | 8.9 | 2.6 | 3.38 (1.85) | 2.3 | 3.87 (1.86) |

HomFam (FFT-NS-2 and `--parttree` on 9 families of 93-13,277 sequences,
all identical): FFT-NS-2 77.6 s upstream, 40.5 s on one thread (1.91x),
6.4 s on 16 (12.1x); `--parttree` 12.9 / 8.0 s (1.60x) before it was
threaded (lyase_1 then 4.52 -> 2.94 s on 16 threads).  `--auto` on rrm
(27,610): upstream 225 s, cmafft 92 s on one thread, 12 s on 16.
Other: `--addfragments` (300 aligned + 1000 fragments of tim) upstream
46.7 s, cmafft 32.6 s / 3.6 s; `--adjustdirectionaccurately` (300 x
1.5 kb DNA) 169.5 s -> 18.8 s on 16 threads.

`tools/perfbench.sh` (synthetic, one thread, seconds; M8 -> M9):
FFT-NS-2 2000 x 300 aa 10.4 -> 7.4, 300 x 1.5 kb DNA 13.6 -> 4.7;
FFT-NS-i 100 x 400 aa 27.7 -> 16.9, 100 x 1 kb DNA 94.7 -> 33.5;
NW-NS-i 27.6 -> 16.4; L-INS-i 24.8 -> 17.0; G-INS-i 31.1 -> 18.4;
E-INS-i 100 x 1 kb DNA 151 -> 84.

Memory with 16 threads: on BAliBASE up to ~400 MiB (mean ~104; upstream
single-threaded at most 62).  The peak is the speculative refinement:
each trial slot (one per `--threadit` thread, default min(N, 8) as in
upstream's script) holds an alignment copy, an L x L constraint matrix
(`imp`) and a traceback matrix, as upstream's threaded refinement does per
thread; it grows with the square of the alignment length.  glibc's
per-thread arenas add 10-20%.

`--threadit` default lowered to min(N, 4) (output is independent of it).
Refinement alone on BB30013 (86 x 656), time / whole-run peak:

| threads | L-INS-i refine | FFT-NS-i refine |
|---|---|---|
| 1 | 6.1 s / 53 MiB | 9.7 s / 46 MiB |
| 2 | 4.8 s / 100 MiB | 5.6 s / 73 MiB |
| 4 | 3.5 s / 191 MiB | 3.3 s / 154 MiB |
| 8 | 3.4 s / 346 MiB | 2.3 s / 322 MiB |

Whole run with `--thread 16`, threadit 8 -> 4: L-INS-i 4.0 s / 381 MiB ->
4.1 s / 225; FFT-NS-i 2.5 / 355 -> 3.5 / 206; G-INS-i 3.2 / 330 -> 3.3 /
188; E-INS-i 4.6 / 352 -> 4.7 / 216.

2026-12-02: FFT-NS-i / NW-NS-i default back to min(N, 8) for alignments
up to 2000 columns (`refine_threads()` in cli.c; L/G/E-INS-i stay at 4).
`--thread 16`, 4 -> 8 refinement threads, whole run (aligned length):

| input | FFT-NS-i | NW-NS-i |
|---|---|---|
| BB30003 (975) | 3.1 s / 122 MiB -> 2.2 / 239 | 3.1 / 62 -> 2.2 / 104 |
| BB30013 (1656) | 3.4 / 192 -> 2.5 / 344 | 2.3 / 126 -> 1.7 / 214 |
| BB40047 (4989) | 3.9 / 477 -> 3.1 / 883 | 5.1 / 459 -> 4.2 / 842 |
| BB40049 (5789) | 23.0 / 1045 -> 17.7 / 1932 | 22.2 / 980 -> 16.7 / 1779 |
| BB40023 (8123) | 2.7 / 715 -> 2.4 / 1481 | 2.6 / 927 -> 2.4 / 1880 |

Short alignments gain ~28% for 40-150 MiB; long ones 8-25% for nearly
double the peak, so those keep 4.  Output identical in all ten pairs.  The rest of the peak is now the
pairwise stage (L-INS-1 on 16 threads: 173 MiB, ~9 MiB per thread) and
the per-thread arenas.  The BAliBASE timing tables above are with 8.

Gate (2026-12-01): `make gate` rc=0 (linsi/ginsi/einsi/parttree 386/386 identical on BAliBASE); 2000-case fuzz (seed 8) identical for m1, m2, m3 (1997, 3 skipped), m4add, m4frag, m4dir, m4any, m4auto, m5, m8large, m8retree, m8treeout, m8aamatrix, m8addpair, m8fragpair, m8mapout; 500-case `--thread 4` fuzz (seed 9) identical for m2, m3, m4frag, m4dir, m5, m8fragpair. Sanitizers: TSan over 301 threaded cases and ASan+UBSan over 641 cases, both clean.

### M10 result

`--merge` (2026-12-01).  New module `merge.c` (table reading as
`readsubalignmentstable`, the "Checking subalignment" plan, row
preparation, dvtditr's skipped branches) and
`guide_tree_cluster_constrained()` in `tree.c` (one port serves both
upstream versions: `..._halfmtx_treeout_constrained` in
disttbfast/tbfast and the full-matrix `fixed_supg_double_treeout_constrained`
in dvtditr differ only in the matrix layout).  Upstream behaviour kept:
- distances between a sub-MSA member and a non-member below the group's
  largest internal distance are raised to it; a join that would split a
  group is refused and the closest allowed pair searched (tie order as
  upstream); branch lengths clamped at 0 (also in `--treeout`);
- steps inside a sub-MSA are skipped ('n'); sub-MSA rows keep their gaps
  and lose their all-gap columns unless a number in the line is negative
  (FFT-NS / L-INS only: dvtditr ignores it, and its commongappick is dead);
- a sub-MSA with rows of different lengths: FFT-NS-1/2 writes nothing and
  exits 0 (disttbfast's `goto chudan`; `--reorder` too), with refinement
  or L/G/E-INS exit 1; bad numbers, a number in two groups, `--add*`,
  `--parttree`, `--large` exit 1; `--auto` keeps the normal tree on
  >= 20000 sequences; `--adjustdirection` requires one direction per
  sub-MSA;
- the refused-pair matrix (nseq x nseq ints upstream) is a hash set;
- not emulated: when a sub-MSA is not one branch (e.g. one group holding
  every sequence: no side of any step equals it), upstream also copies
  the guide tree to `./GuideTree` in the working directory; cmafft only
  gives the same (empty) output and exit status.
Verification: 7 regression cases (103 total), fuzz set `m10merge`
(prealigned groups, shuffled order, malformed tables, CRLF, comments):
1300 cases + 300 with `--thread 4` identical; ASan+UBSan 400 cases clean.

`--large` / `--memsavetree` with `--add` (2026-12-01): upstream's
disttbfast has nothing specific to the combination (the compact tree
feeds the usual add plan), and cmafft's code paths already composed; only
the refusal in `cli.c` was lifted.  `--addfragments` etc. with `--large`
stay refused, as upstream.  2 regression cases; fuzz set `m10largeadd`
(m4add options + `--large`/`--memsavetree`): 1300 + 300 `--thread 4`
identical.

`--auto` on >= 200000 sequences (2026-12-01): parttree, with DP
distances (`--dpparttree`) when the longest sequence is below 3000
residues, else 6-mer (`--parttree`); cycle 1; `--maxiterate` and
`--large` stay as given (so `--maxiterate` > 1 is "Impossible", `--large`
is refused as with `--parttree`).  The parttree checks in `cli.c` now
also run when `--auto` picked it (`--add` / `--merge`: "Impossible").
Too big for the corpus; checked by hand on 200000 synthetic proteins
(60 families, 30-70 aa; `build/perf/auto200k/`, generator in the commit
message): both branches (one variant has a single 3100-residue sequence)
identical to upstream with `--thread 0` and `16`.  Upstream 169 s /
3.1 GB and 118 s / 6.8 GB; cmafft 156 s / 3.2 GB and 94 s / 7.1 GB (one
thread; 16 threads barely help, splittbfast's grouping is serial).

`--unalignlevel` / `--allowshift` / `--shiftpenalty` (2026-12-01), with
`--globalpair` only (G-INS-1/i), as upstream allows.  Script logic in
`cli.c`: `--allowshift` = `--unalignlevel 0.8` + shift penalty 2.0 unless
given; any non-default value turns on `--nwildcard` and requires
`--globalpair` (string test `unalignlevel != "0.0"`, so `0` counts);
`unalignlevel > 0` zeroes the pair-stage offsets/extensions; "Specify sf!"
exits 0.  Ported pieces:
- `makedynamicmtx` / `dist2offset` (`scoring.c`);
- pairwise (pairlocalalign 'A'): pairs with distance offset < 0 are
  realigned with the lowered matrix for the constraints (distance kept);
- tbfast: every merge uses the matrix of its tree height and the merged
  profile cache is off (`cache_ok`; Salignmm.c ties it to the level, not to
  the matrix actually changing);
- dvtditr: `maxdistclass` (up to 11 classes: above 0.9 upstream's loop runs
  off the end), class matrices, `distFromABranch` (path lengths on the
  unrooted tree; built for `--unweight` too, as upstream), classifypairs,
  and `partA__align_variousdist`'s match rows (per class: profile through
  the class matrix, terms added one by one in upstream's order; then the
  pairs counted in a class that is not theirs are subtracted).  The
  per-column code lists matter for speed (a 26-code scan was 4x slower);
- the shift penalty ("warp") in the refinement's segment aligner
  (`partA__align` row and traceback, no extension term).  `dp_align11`
  and `dp_align_profile` already had upstream's warp code; first checked
  now.
Not reached by any test: the subtraction (`match_calc_del`, "Found a
complex grouping").  On a guide tree every leaf below a branch's lower
node is equally far from it, so a pair can only land in a class that is
not its own when branch lengths were clamped (non-monotone merges); ~140
generated inputs (also `--merge` trees) never hit it.  Ported line by line.
Verification: 8 regression cases; fuzz set `m10unalign` (levels, G-INS-1/i,
`--allowshift`, `--shiftpenalty`, refused combinations): ~1900 cases +
~550 with `--thread 4` identical (cases where upstream exceeds 600 s are
skipped); ASan+UBSan clean on the new regression cases.

Gate (2026-12-01/02, `make gate` + 2000-case fuzz per set + 500 with
`--thread 4` for m2, m3, m8fragpair and the M10 sets): BAliBASE 386/386 for
L-INS-i, G-INS-i, E-INS-i and parttree.  The fuzz found five mismatches, all
in code older than M10 except the first, and all fixed:
- `--merge` on a one-sequence input: the stages stop ("Only 1 sequence
  found") before upstream reads the table, so a bad table is not an error
  there (it still is with `--adjustdirection`, whose stage reads it);
- `--retree 0 --anysymbol --keeplength --add`: exit 1, as upstream's
  restore step finds no `_deletelist` (tree-only mode never writes it);
- `--addfragments`/`--addlong`/`--addfull` on an existing alignment with
  no residue at all: upstream's addsingle crashes on every route, so exit 1;
- tbfast (L/G/E-INS-*): upstream calls `makedynamicmtx` on every merge, not
  only with `--unalignlevel`.  With level 0 it is a no-op unless the tree
  height is negative, which a gap extension so large that even identities
  score below 0 (e.g. `--gep 0.3` on DNA with an extreme base composition)
  produces: then every score drops by `height * 600`;
- guide trees from such distances (all >= upstream's 999.9 sentinel): no
  candidate at the first merge reads `nearest[-1]`; later merges reuse the
  previous (stale) cluster, and with `efffree` (tbfast, addsingle,
  splittbfast, disttbfast's last tree) a merged cluster's row is freed, so
  reading it is a NULL dereference; a stale tree can also name a leaf
  twice, and `topolorderz` then writes past its array.  Upstream crashes in
  each case; `guide_tree_cluster()` tracks the freed rows and returns -1
  at the same points, and the leaf order stops at n leaves; cmafft exits 1.
  Where upstream survives a stale tree, cmafft's output was already
  identical (and ASan-clean).  Checked on 4000 tiny random DNA inputs with
  `--gep 0.6..1.0`: all identical (exit status and output).
13 regression cases added (124 total); `--gep 1.0` added to the m3 and
m10unalign fuzz sets.  Reruns after the fixes: m10merge, m10largeadd,
m8fragpair, m8mapout, m4add 2000/2000 each; m3 1000/1000, m4frag
1000/1000, m10unalign 929/929.  One threaded m10unalign case hit the
600 s timeout under load only (upstream 237 s, cmafft 136 s, 67 s with 4
threads; identical).

### M11 result

`--addprofile FILE` (2026-12-02): the script passes `-I $nadd` without
`-K`, so disttbfast/tbfast keep `addprofile = 1`.  After each guide tree
the added sequences must have equal lengths (else exit 1, "must be
aligned"); the merge plan is `'1'`/`'2'` at the branch where one side is
exactly the added set (`samemember`), `'n'` elsewhere
(`add_profile_plan()` in add.c), and exit 1 if no branch qualifies (the
profile is not a cluster of that tree; this depends on the strategy: L-INS
can group a profile that FFT-NS does not).  The profile keeps its gaps
(`commongappick` on the added rows, no `gappick0`), then the existing `'2'`
merge inserts it.  Everything downstream (refinement `-K $nadd`,
`--keeplength`, `--mapout`, `--large`, `--adjustdirection`) is the `--add`
code unchanged; upstream's two "--addprofile is not yet supported" exits
are in nodepair code cmafft has no route to.  Verification: 8 regression
cases (132 total); fuzz sets `m11profile` (FFT-NS/NW-NS, refined, `--large`,
`--auto`, 2000/2000 + 300/300 with `--thread 4`) and `m11profilepair`
(L/G/E-INS, 972/972), profiles from roots at varying distance so ~20% are
not a cluster upstream; ASan+UBSan clean (600 fuzz cases + the new
regression cases).

Gate after M11 (2026-12-02, `make gate` + 2000 cases per fuzz set, seed 8,
+ 500 with `--thread 4` for m2 m3 m5 m8fragpair m10merge m11profile,
seed 9): BAliBASE 386/386 in every mode; 4 mismatches in 41,000 fuzz
cases, all where upstream exits 1 and cmafft did not, all fixed:
- `--large --maxiterate N` with `--keeplength`/`--mapout` and `--add` or
  `--addprofile`: the script refuses refinement with `--large` before the
  keeplength branch sets `iterate=0`; cmafft zeroed it first and so never
  refused.  The `--large` checks now come before the add handling;
- `--gep 1.0 --globalpair --unalignlevel 0 --maxiterate 2` on DNA: tbfast
  merges without gaps and leaves rows of unequal length (identical
  output with `--maxiterate 0`); dvtditr then exits 1 ("Input pre-aligned
  data").  cmafft checks this before the refinement's distances;
- `--addprofile` with G-INS-i and `--gep 1.0` (twice): dvtditr's
  `fixed_musclesupg_double_treeout` builds a Newick string per cluster and
  sets `tree[jm] = NULL` when jm is merged away; a stale merge (no
  distance below 999.9, see the M10 gate) naming such a cluster crashes in
  `strlen`.  cmafft overflowed its member lists instead (heap corruption,
  abort).  `guide_tree_cluster()` takes a `treestr` flag for the
  `*_treeout` variants (dvtditr and addsingle always, tbfast/disttbfast
  with `-t`, i.e. `--treeout` or `--retree 0`) and returns -1 there.
  Checked by hand on the stale-tree inputs with `--treeout`/`--retree 0`
  in 9 modes (54 runs, exit status, output and tree identical).
3 regression cases added (135 total).  Reruns after the fixes (2000
each, seed 8): m10unalign, m11profile, m11profilepair, m8treeout,
m10largeadd, m4add, m8mapout, m3, m8addpair, m4frag, m4auto all identical;
500 with `--thread 4` for m11profile and m3 identical; ASan+UBSan clean on
the gep/addprofile corpus cases.

### v7.526-2 (2026-12-02)

Two fixes that change neither stdout nor the exit status of any run:
- `--quiet`: upstream sends all of stderr to /dev/null, fatal errors
  included.  cmafft points stderr at a `tmpfile()`; `die()` writes to the
  real stderr (`error_stream`), and any other failed run prints the last
  12 lines of the log at exit.  Falls back to upstream's /dev/null if no
  temporary file can be made.
- `--thread`/`--threadtb`/`--threadit` above the core count are lowered to
  it: per-thread work space (k-mer scratch, DP workspaces) is allocated up
  front, so `--thread 100000` on 3 sequences took 4.6 s and 18.5 GB.
Tests: corpus cases `quiet_error` (`expected/<name>.errgrep`: text that
must be in stderr, a new `run_tests.sh` feature; fails against upstream)
and `thread_many` (137 total); `make quick`; 30 m2 cases with `--thread
1000`.
### Input checks (2026-12-02)

The first deliberate departure from upstream (user decision): cmafft
refuses malformed input that upstream accepts silently, with
`cmafft: <file>: <reason>` and exit status 2 (`reject()`, `src/validate.c`).
Input that passes takes the unchanged code paths, so valid input stays
byte-identical; there is no compatibility switch.  The issue list this
came from, including what was not done (fixing upstream bugs that change
alignments, the hat2 rounding, the `--maxiterate` cap of 16), is in the
local `notes/NONCOMPAT-ISSUES.md`.
- FASTA (`validate_fasta`, main input and the `--add*` file, after the
  script's own `check_format`): no records; non-blank text before the
  first `>`; NUL bytes; empty records; records with only gaps (allowed in
  existing alignments: `--add*` base, `--addprofile` profile, `--merge`);
  characters other than letters, `-`, `.`, `*`, blanks (any symbol with
  `--anysymbol`; `.` is a residue code in MAFFT's protein alphabet, and
  DNA input with `.` still fails upstream's alphabet check).  Duplicate
  names: a warning.  All 386 BAliBASE and 94 HomFam inputs pass with no
  warning.
- Option values (`validate_number`, the option keeps its original text):
  strict numbers for `--op --ep --opdist --exp --lop --LOP --lep --lexp
  --LEXP --gop --gep --gexp --mixedlinkage --unalignlevel --shiftpenalty
  --kappa --bl --jtt --tm --kimura --partsize --groupsize --namelength
  --terminalmargin`; ranges where the meaning requires one (`--op/--ep/
  --opdist >= 0`, `--mixedlinkage` 0..1, sizes >= 1, `--linelength >= -1`).
  Upstream's own checks (`Specify op!` etc., `shiftpenalty must be >1`,
  the unalignlevel range) run first and keep status 1.
- `--merge`: `validate_merge_table` (every non-comment line is non-zero
  integers; at least one group), always, also on one-sequence input;
  `check_merge_groups` (rows of a group have equal lengths) before the
  stages; a group that is not one branch of the guide tree (`merge_plan`
  fails) is refused instead of upstream's empty output and status 0.
- `--aamatrix`: `validate_aamatrix` (header with each amino acid once in
  its first 20 letters, 20 rows of strict numbers with at least i+1
  values, a square matrix symmetric, then only extra rows, `norescale` or
  `frequency` with 20 non-negative numbers); a missing file is refused
  (upstream: status 0, no output); tabs become spaces before parsing
  (upstream's parser fails on tab-separated numbers, so no accepted file
  changes).
- `reject()` writes to the real stderr under `--quiet`, as `die()` does
  since v7.526-2 (`error_stream`, now defined in validate.c).
- Write errors on stdout, `--out`, the `.tree` and `.map` files end in
  status 1 (upstream's `cp` failures were silent).

Tests: 24 `strict_*` corpus cases (expected files by hand: status 2, empty
stdout; `run_tests.sh -g` skips them), 161 total.  `fuzz_compare.py` counts a status-2
refusal with empty stdout as REJECT with its reason, not DIFF, and
`--export` records it as the expected result for the bundles.  m4auto
loses about half its cases to REJECT (its generator puts `~#$?@` into
sequences without `--anysymbol`).

### Quality (2026-12-02)

Second departure (user decision): byte identity with upstream is no
longer the goal for valid input either; cmafft should give the best
alignments it can.  Each change is kept only if alignment quality does
not drop, and each sits under `#ifndef CMAFFT_UPSTREAM_QUIRKS`, so
`build/cmafft-compat` (the same sources built with that define) still
behaves as upstream and the whole upstream test apparatus (corpus,
differential unit tests, fuzz, realcheck, bundles, portcheck) runs on it.

Measuring: `tools/qualbench.py` (SP/TC against BAliBASE 3 with
`bali_score`, and against the HomFam references; `compare A B` gives a
per-group table with a sign test) and `tools/simbench.py` (simulated
families with a known true alignment, for > 30 kb sequences).

| change | effect |
|---|---|
| FFT anchor chaining compares with `maxi` (upstream: `maxj`, the previous iteration's) | 0 of 386 BAliBASE outputs change (FFT-NS-2, FFT-NS-i, PartTree) |
| distances and constraint tables (hat2/hat3) passed as exact values, not through `%f`/`%d` text | L/G/E-INS-i, FFT-NS-2, PartTree unchanged; FFT-NS-i/NW-NS-i SP -0.0003 (13 better, 15 worse, p 0.85: noise); `gep_addprofile_stale_d` now aligns where upstream crashes (guide tree impossible from the rounded distances) |
| `--maxiterate N` not capped at 16 | no change on BAliBASE (refinement converges earlier); larger N now does what it says |
| `--parttree --maxiterate N`: refinement after PartTree (upstream: refused or ignored) | BAliBASE SP 0.8279 -> 0.8533, TC 0.5021 -> 0.5638 (FFT-NS-i: 0.8556 / 0.5706, at 4x the time) |
| protein `U` scored as `C`, `O` as `K` (letters kept in the output) | 4 of 94 HomFam families (Rhodanese, aldosered, mofe, sdr) that upstream refuses now align |
| linear-memory aligner (> 30 kb) builds merged gap profiles from the cached children's values (upstream: zero buffers) | the path needs merges of > 20 sequences with a cached child, without FFT (`--nofft`, or FFT not tried); default FFT-NS-2 on simulated 33 kb DNA with 8, 24 and 48 sequences: identical; the differential unit test (diff_profile) reaches it |
| linear-memory path chosen per merge by DP size (len1 x len2 > 30000^2; upstream: either side > 30000, then for the rest of the tree) | 1 x 31 kb + 15 fragments of 3-9 kb: 3-5x faster, SP 18 better / 24 worse over 64 cases (p 0.44; mean change +0.016, -0.014, -0.000 by seed).  Both paths score end gaps the same (TERMGAPFAC 0); the long path everywhere (5 kb fragments, 1 kb families) is within noise of the normal one at 4-10x the time; its 500 FFT candidates instead of 20 change no output |
| FFT signal for DNA: a/t, g/c complex signal in the normal path too (upstream: only the 'a' positions); RNA 'u' counted as 't' | candidate offsets change, outputs identical on 120 simulated DNA cases and the corpus (anchors are chosen against the profiles); ~5% time |

HomFam, all changes together (protein, `--thread 1`, 12 jobs at a
time): on the families both builds align, FFT-NS-2 (88), PartTree (90)
and FFT-NS-i (38, families of up to 3000 sequences) give identical SP/TC
(0.8043/0.6024, 0.7307/0.4926, 0.8454/0.6753).  The four `U` families
now align: FFT-NS-2 SP Rhodanese 0.573, aldosered 0.855, mofe 0.820, sdr
0.557.  FFT-NS-i on mofe now finishes in under an hour (3343 s, SP 0.815).
Still failing, as in the baseline: rvp (93681 sequences) and zf-CCHH (88345)
run out of memory beside the other jobs; zf-CCHH alone completes (8.5 min,
30 GB).  FFT-NS-i on Sulfotransfer and ghf5 still exceeds the one-hour
limit.

Looked at and left as upstream: L__align11's "error desu" traceback
(consistent on reading); the `--adjustdirection` comparator (sorts
differences of integer counts, so its int conversion is exact);
partA__align without extension penalty (the default is 0 for every
matrix, and upstream's own USE_PENALTY_EX code is unfinished) and its
`>` tie rule (upstream's deliberate 2018 change).

Tried and reverted (measured, no gain):
- Keep `X` in L/G/E-INS-i pairwise alignment (upstream removes it with the
  built-in matrices and aligns such pairs twice; kept with `--aamatrix`,
  whose matrix scores X itself).  BAliBASE: L-INS-i SP +0.0004 but 18
  better / 23 worse, G-INS-i SP +0.0003, 16 / 26 (p 0.16), E-INS-i
  unchanged.  Upstream's rule stays.

Tests: `make test/quick/check/realcheck` run `build/cmafft-compat`
against upstream (161/161, unit tests 0 mismatches; linked against the
normal objects, `diff_profile` reports 6, so the unit tests do see the
departures).  `tests/expected-cmafft/` holds cmafft's own corpus outputs
(`make selftest`, `make selftest-generate`; 12 alignments and 2 trees,
in printed branch lengths only, differ from upstream's).  `make
threadcheck`: `fuzz_compare.py --oracle self`, `--thread 4` against
cmafft's own `--thread 0`.  CI runs both corpora on every platform; the
test bundles and portcheck build the compat binary.

### Speed (2026-12-05)

Profile (gprof, one thread; `perf` is not permitted on the build
machine):
- FFT-NS-2, HomFam aat (25100 sequences): ~90% in the all-pairs
  distances from the first alignment (`sp_pairscore`, 315M pairs); the
  alignment is 4652 columns for 338 residues per sequence, so most
  columns are gap-gap.  Tree building, the DP, k-mer distances and the
  FFT are a few percent each.
- FFT-NS-i, tms (2118 sequences): 59% `sp_intergroup_score` (each
  refinement trial scores every cross pair, twice), 10%
  `alignable_region`, 9% `commongappick`, 8% `dp_align_profile`, 7% gap
  counting.
- Memory for huge inputs is the distance half-matrix of doubles: 88345
  sequences need 31 GB.

Done:
- Sum-of-pairs scores from residue bit masks (spscore.c): one bit per
  column; gap openings by word operations (spreading a string's residue
  bits over the gap-gap columns after them), table lookups for the
  residue pairs only.  Integer sums, so scores and outputs are unchanged
  (compat corpus and fuzz identical, `self_spscore` 800000 random pairs).
  Kernel 1.9 -> 0.8 us per aat pair (half of that is now the residue
  lookups; a 32 x 32 table does not help).  One thread: aat FFT-NS-2
  450 -> 297 s, tms FFT-NS-i 497 -> 299 s.

- FFT drivers keep their string rows between calls (fft_state row
  pools) instead of calloc'ing 3 x (clus1+clus2) rows of alloclen bytes
  per call (15% of refinement time in calloc/memset, callgrind on TNF);
  commongappick works row by row.  Outputs identical.  tms FFT-NS-i
  299 -> 194 s (497 s before the kernel).
- Distance half-matrices of `float` (`hdist`, halfmtx.h; double in the
  compat build), computed in double.  zf-CCHH (88345 sequences) peaks at
  15.6 GB instead of 30.8 GB, so FFT-NS-2 now completes all 94 HomFam
  families at 12 jobs.  15 corpus alignments change (p_med: 99.99% of
  pairs as before).  Quality, double -> float:

  | suite / mode | SP | TC | better / worse |
  |---|---|---|---|
  | BAliBASE FFT-NS-2 | +0.0001 | 0 | 1 / 0 |
  | BAliBASE FFT-NS-i | -0.0000 | +0.0002 | 6 / 6 |
  | BAliBASE NW-NS-i | +0.0001 | +0.0019 | 7 / 7 |
  | BAliBASE PartTree | 0 | 0 | 0 / 0 |
  | BAliBASE L-INS-i | -0.0000 | 0 | 1 / 2 |
  | BAliBASE G-INS-i | -0.0000 | -0.0001 | 0 / 1 |
  | BAliBASE E-INS-i | 0 | 0 | 0 / 0 |
  | HomFam FFT-NS-2 (92) | +0.0014 | +0.0038 | 24 / 25 |
  | HomFam PartTree (94) | -0.0019 | -0.0018 | 26 / 24 (p 0.89) |

- 6-mer distances from an inverted index (kmer.c): a pair's count is
  the sum over tuples of min(count_i, count_j), so each row adds the
  postings (sequences j >= i) of its distinct tuples.  Same integers.
  aat FFT-NS-1 117.5 -> 24.0 s.
- Dropping the second pass is not an option: FFT-NS-1 against FFT-NS-2
  on HomFam (float build) is SP -0.019 (< 3000 sequences, 12/28),
  -0.038 (3000-10000, 6/27), -0.020 (> 10000, 5/14).

All together, HomFam aat FFT-NS-2 (default options): one thread 453 ->
199 s, 2.9 -> 1.7 GB; eight threads 87 -> 55 s (the guide tree
clustering and the merges take a larger share there).  The second pass
(alignment-based all-pairs distances) is now ~2/3 of one-thread time;
its kernel spends half its time on the residue lookups.

- Guide tree clustering with threads (tree.c): active clusters in an
  array, the initial scan, the per-merge update and the rescans split
  between workers at a spinning barrier; the merged cluster's nearest
  neighbour a strict minimum in list order.  Degenerate steps (no
  distance below 999.9, a merged-away neighbour) hand over to upstream's
  list loop, kept in step.  `self_tree`: 240 random matrices identical
  to the old code.  The k-mer normalisation runs by rows.  aat FFT-NS-2
  (identical output): 8 threads 55 -> 37 s, 1 thread 199 -> 159 s.
- PartTree group size (`--partsize`) 200 instead of 50:

  | | SP | TC | better / worse | time |
  |---|---|---|---|---|
  | HomFam (94), 50 -> 200 | 0.7227 -> 0.7410 | 0.4852 -> 0.5215 | 54 / 37 | 775 -> 951 s |
  | HomFam, 50 -> 1000 | 0.7227 -> 0.7436 | 0.4852 -> 0.5093 | 58 / 33 | 775 -> 1351 s |
  | BAliBASE, 50 -> 200 | 0.8279 -> 0.8290 | 0.5021 -> 0.5062 | 47 / 26 | |

  FFT-NS-2 on the same 94 families: SP 0.7995; PartTree's partition
  itself costs the rest.
- `--auto` from 20000 sequences uses the memory-saving tree (`--large`);
  on HomFam families of 20000+ sequences FFT-NS-2's full matrix gives SP
  0.703 against 0.667 (5 better, 2 worse of 7).  With float matrices the
  full matrix needs 2n^2 bytes (50000: 5 GB, 88000: 15.6 GB peak).

  Adopted (user decision, 2026-12-05): `--auto` uses the memory-saving
  tree from 50000 sequences (AUTO_LARGE in cli.c; compat build 20000).

- alignable_region: the total weight (clus1 x clus2 products) once per
  merge instead of once per FFT candidate; column profiles four columns
  at a time (independent addition chains, same order per sum).  tms
  FFT-NS-i 185 -> 168 s, identical.
- All-pairs alignment distances from compact rows (sp_compact: mask,
  residues only, residues before each word): a fifth of the memory
  traffic of the gapped rows; with 8 threads the step was limited by
  memory (0.8 against 0.37 us a pair with 8 concurrent copies).  aat
  FFT-NS-2, identical output: 8 threads 37 -> 26.6 s (the distance step
  22 -> 12.9 s), 1 thread 159 -> 130 s.  Release 7.526-2: 87 s and 453 s.

Open: PartTree's partition (FFT-NS-2 SP 0.80 against 0.74 on HomFam).

### Ideas from the opt9 fork (2026-12-07)

github.com/joshuaowalker/mafft (Walker and Rockefeller) speeds up
upstream 7.526 with identical output.  Tried here, each kept only if the
output stays identical and it is faster:

- All-pairs local DP (`pairwise.c`): with integer scores (every matrix
  entry whole, no -0.0, sums < 2^29) the fill runs in `int`, and as a
  vector fill where there is one: on x86 AVX2 (one function with
  `target("avx2")`, chosen at run time by `cmafft_simd()` in `simd.h`,
  no `-mavx2` for the rest), on arm64 NEON (always).  Every predecessor
  of a cell is in the row above (L__align11), so a row is 8 (AVX2) or 4
  (NEON) cells at a time, the horizontal gap state a prefix maximum.
  Only the move kind is stored per cell; the traceback recomputes gap
  origins on its path with upstream's rule.  Otherwise (x86 without
  AVX2, other CPUs, non-integer scores) the plain integer or double
  fill.  `CMAFFT_NOSIMD` turns the vector fill off, `CMAFFT_LFILL_CHECK`
  compares it with the plain fill cell by cell (both in CI on Linux x86
  and arm64).
- Duplicate sequences: pair (i, j) copies the localhom list of
  (rep i, rep j), the first equal sequences, when rep i < rep j.
- Refinement memo: a branch committed without a change is not run again
  while the alignment is unchanged (a trial depends only on the
  alignment and the branch; `cut` stays 0).
- Refinement importance matrix (`lh_fill_imp_tracked`): kept zero
  outside the cells written, cleared by the recorded row ranges instead
  of zeroing length x length (about 20% of L-INS-i before), and read only
  inside those ranges; the fill pairs residues through residue maps.
- Match rows (`match_reuse`): a profile column bit-identical to an
  earlier one (64-83% of the rows in refinement) copies its match row,
  at most 16 MB per workspace; `dp_align_profile` and
  `dp_align_profile_part`.
- Not taken: an AVX2 refinement DP row (as the fork's): no gain over the
  branch-free scalar row, about the same number of operations per cell.
  Gathers for the importance row: memory bound, no gain.

One thread, CPU seconds, against upstream's `--thread 0` (its
`--thread 1` takes a different refinement path with different output):

| case | upstream | fork (-mavx2) | before | after |
|---|---|---|---|---|
| ITS-like DNA 180 seqs, L-INS-1 (all-pairs) | 28.4 | 1.9 | 20.4 | 2.5 |
| BAliBASE BB30013, L-INS-1 | 8.7 | 0.9 | 6.2 | 1.0 |
| ITS-like DNA, L-INS-i | | 39.5 | 92.8 | 37.9 |
| BB30013, L-INS-i | 22.1 | 5.4 | 11.9 | 4.7 |
| BB30013, G-INS-i | | 12.0 | | 5.9 |
| BB30013, FFT-NS-i | | | 7.2 | 5.6 |

Identical: corpus (also with AVX2 off and checked), fuzz, BAliBASE
2702/2702.

Raspberry Pi 5 (Cortex-A76, 8 GB), static builds cross-compiled with
aarch64-linux-gnu-gcc, one thread, CPU seconds (median), `--thread 0`;
no throttling.  Outputs identical to upstream's x86 references (ITS and
BB30013, L-INS-1 and L-INS-i), corpus 167/167 with NEON checked and off:

| case | upstream | fork | CMAFFT NEON off | CMAFFT NEON |
|---|---|---|---|---|
| ITS-like DNA, L-INS-1 (all-pairs) | 55.2 | 11.6 | 37.7 | 13.8 |
| BB30013, L-INS-1 | 16.9 | 4.6 | 14.3 | 5.2 |
| BB30013, L-INS-i | 58.9 | 21.5 | 30.5 | 21.2 |
| ITS-like DNA, L-INS-i | 541.1 | 180.7 | 207.8 | 189.9 |

The fork's all-pairs fill was 13-16% faster on arm64 (same 4 x 32-bit
lanes).  The difference was the loop: our horizontal carry went through a
general register every block (on the critical path).  Now the carry is a
running maximum of W[i-1][t] - t pe kept in a vector, the offsets come from
tables, two blocks per step with one store of their kinds, the last
block's mask outside the loop (same integers: max and + are exact).  Pi 5,
old -> new, CPU seconds (median):

| case | gcc | clang 23 | fork |
|---|---|---|---|
| ITS-like DNA, L-INS-1 | 13.7 -> 10.3 | 15.8 -> 10.8 | 11.6 |
| BB30013, L-INS-1 | 5.1 -> 4.0 | 6.1 -> 4.5 | 4.6 |
| BB30013, L-INS-i | 21.2 -> 20.4 | 21.0 -> 19.4 | 21.5 |
| ITS-like DNA, L-INS-i | 182.1 -> 178.5 | | 180.7 |

Identical on the Pi (ITS, BB30013, corpus checked cell by cell) and under
qemu (corpus checked, 1600 edge cases, gcc and clang).

The AVX2 fill had the same scalar carry (extract and broadcast every 8
cells); the same rewrite there, the prefix maximum by byte shifts within
each 128-bit half and one vpermd for the upper half.  i9-13900K, pinned
to a P-core, CPU seconds (median): ITS-like L-INS-1 2.58 -> 1.85, BB30013
L-INS-1 1.00 -> 0.87, BB30013 L-INS-i 4.67 -> 4.54; the fork 1.90 against
1.99 on ITS-like L-INS-1 measured side by side (E-cores busy).  Selects as
and/xor instead of vpblendvb (as the fork): no gain.  Clang (cross,
`--target=aarch64-linux-gnu`, linked with the gcc cross linker) is also
identical; its scalar code is faster than gcc's (NEON off: 34.8 against
37.7 s on ITS L-INS-1).

Code review (2026-12-08) found that a positive local gap-open penalty
(`--lop 1`, `--lop 0.5`) changed the output on the vector path: the prefix
maximum also offers the diagonal cell itself (t = j-1) as a gap origin,
which upstream's running max leaves out; harmless while pen <= 0 (d + pen
<= d, ties need >).  Positive penalties now take the plain integer fill.
New corpus cases lop_pos_lins1_p / lop_pos_linsi_d (169 total) and fuzz
set m3gap (local gap parameters of either sign).

### Lessons for M2+

- Differential tests that link upstream's objects and simulate whole runs
  found no porting errors in the kernels, but mutation checks showed which
  paths they actually exercise; keep doing both.
- Reading code through a "drop the debug prints" filter can hide that an
  `if` without braces guarded a print; check such spots in the raw source.
- `tools/prune_unreachable.sh` must only touch legacy files.

### G-INS-i all-pairs on the vector fill (2026-12-09, branch gfill)

dp_align11 as called by the all-pairs stage (head and tail gaps scored,
no --allowshift, the run's whole-number matrix) now runs on the L-INS-i
fill's blocks (lf_ablock / lf_nblock) with the threshold at INT_MIN:
global_align11 -> gfill_prep / gfill_rows / gfill_traceback.  The
differences from local_align: ">=" ties for the gap starts (gt_get
replays them), no horizontal extension on the last row (own kx/kp
tables), no vertical one at the last column (mv[lgth2] corrected per
row), the head gap penalty on row 0 and column 0, and the score is the
gap part of cell (lgth1, lgth2).  Under CMAFFT_LFILL_CHECK every pair is
also aligned by dp_align11 and score and strings compared.  Identical
output; i9-13900K P-core, CPU s: BB30013 G-INS-1 2.66 -> 0.68-0.88,
G-INS-i 5.84 -> 4.05, ITS-like G-INS-1 7.70 -> 1.6-1.95.
Tests: corpus 169/169 for both builds, default, NOSIMD and LFILL_CHECK;
fuzz with LFILL_CHECK m3, m3gap, m8addpair, m11profilepair 200/200 each,
m3 --thread 4 200/200.

### Refinement DP on the vector fill (2026-12-09, branch pfill)

The row loop of dp_align_profile (">=" ties; only with --gep 0, MAFFT's
default) and dp_align_profile_part (">" ties) on AVX2, without the
per-cell index tracking that made the first try (branch refine-simd)
port-bound: the vector code keeps only values, the rows themselves
(currentw/previousw point into a matrix W) and a byte per cell for its
kind (diagonal, horizontal, vertical; movemask + a 16-entry table).  The
traceback's path gets its ijp entries afterwards (pf_prewalk): gap starts
replayed from W with the plain loop's operations and ties, then the
unchanged traceback runs.  Needs tail gaps scored (traceback_profile and
_localhom rewrite the end cell otherwise), no shift, W + K under 1 GiB.
CMAFFT_LFILL_CHECK runs the plain loop as well and compares every row's
values and kinds and every replayed path entry.  Identical output.

i9-13900K P-core, CPU s, against the gfill build: BB30013 FFT-NS-i 3.92 ->
3.26, L-INS-i 4.50 -> 4.05, G-INS-i 3.89 -> 3.44; ITS-like L-INS-i 40.1 ->
35.3.  The loop itself: BB30013 FFT-NS-i 11.2 -> 4.0 G cycles, ITS L-INS-i
107 -> 35 G.  What is left on ITS L-INS-i (G cycles of ~190): this loop
35, the part function's own work 32 (gap counts over every sequence,
result rows), imp_row_add 24 (gathers of the localhom row), the imp
matrix fill and its clearing 17 + 15 (memset), all-pairs fill 9.
Tests: corpus 169/169 both builds, default, NOSIMD and LFILL_CHECK; fuzz
with LFILL_CHECK m2 m3 m3gap m4add m8addpair m10merge m11profile
m11profilepair (150 each), m2 and m3 --thread 4.  x86 only so far (NEON
would have 2 doubles per vector).

### L-INS-i's bonus matrix (imp): tried (2026-12-09)

ITS-like L-INS-i after the fills: the refinement steps' bonus matrix
(lh_fill_imp_tracked fills it, imp_row_add adds a row of it to each DP
row, memset clears it) costs ~17 + 23 + 14 G cycles of ~185.  Measured:
rows with any entry span 22% of the matrix, and 9% of those spans are
nonzero (2% of all cells).  (1) Lists of the written cells per row (a
mark byte per cell), clearing and adding only those: imp_row_add and most
of the memset went, but the fill rose 17 -> 38 G (the mark and list are
more random accesses into ~50 MB) and the sparse adds cost 8 G: no gain
(35.1 -> 35.7 s); dropped (diff kept as sparse-imp.diff in the session
scratchpad only).  (2) Adding runs where gapmap2 steps by one as plain
vector adds: slower (34.6 -> 35.0 s).  The cost is memory traffic over the
spans (~11 MB per step, written, read, cleared).  Kept: imp_row_add skips
the "+= 0.0" passes outside a row's span (upstream's; they change only a
-0.0 to +0.0): 35.1 -> 34.6 s, identical output.

### E-INS-i's all-pairs alignment on the vector fill (2026-12-09)

genaf_align (genL__align11) is local_align plus a long gap from tbk +
penalty_OP, tbk a running maximum along the row of Mi (row i-1) and
largeM[j] (a column maximum).  Unrolled: at (i, j), j >= 2, tbk =
max( C[c] for c <= j-2, W[i-1][t] for t <= max(0, j-3) ), C the column
maxima of rows 0 .. i-2.  So per lane a prefix maximum of
max( C[j-2], W[i-1][j-3] ), carried between blocks like the horizontal
state and started at W[i-1][0] (harmless at j = 1, where upstream has
-999999.9, with penalty_OP <= 0); C in two alternating rows.  Kinds as
in the L-INS-i fill plus GK_L; the traceback replays a long gap's origin:
tbk's value is the cell's W minus score and penalty_OP, and upstream's
tbk keeps the first candidate equal to it (Mi before largeM at the same
step), so the origin is the first column of row i-1 with that value or
the first column (earliest row) of the rows above, whichever upstream
saw first.  Integer scores, penalty and penalty_OP <= 0.  AVX2 and NEON.
Identical output, also upstream's "sic" tbk behaviour.

i9-13900K P-core, CPU s, against the pfill build: BB30013 E-INS-1 8.55 ->
1.00, E-INS-i 11.86 -> 4.30; ITS-like E-INS-1 23.28 -> 2.72, E-INS-i 48.4
-> 27.4.  Tests: corpus 169/169 both builds, default, NOSIMD, LFILL_CHECK;
fuzz with LFILL_CHECK m3 m3gap m8addpair m11profilepair (200 each; two
timeouts in check mode, L-INS-i cases, identical without the check), m3
--thread 4.  NEON: qemu with LFILL_CHECK identical (BB30013 E-INS-1, also
with --op 2.5 --lop -1 --lep -0.3); Pi 5 with LFILL_CHECK identical (BB30013
and ITS, E-INS-1, E-INS-i, other penalties).
Pi 5 (Cortex-A76), static cross build, one thread on core 2, CPU s
(two runs each, before = the pfill build): BB30013 E-INS-1 18.5 -> 5.1,
E-INS-i 35.8 -> 22.3; ITS-like E-INS-1 48.4 -> 13.4, E-INS-i 168.7 -> 133.4.

### Refinement step overhead: gap counts and result rows (2026-12-09, branch setup)

Profile of ITS-like L-INS-i after the fills: dp_align_profile_part's own
time was mostly dpu_gapcountf (a column at a time over all sequences) and
traceback_part (each step of the path writes one character into every
sequence), and the gap-start/-end counters branch on every character.
Now: gap counts sequence by sequence with eff or +0.0 added per column
(the same additions in the same order; the sums are never -0.0, so +0.0
changes nothing), branch-free so they vectorise; traceback_part records
the path as source columns and writes each sequence's row in one pass.
Identical output.  i9-13900K P-core, CPU s: BB30013 FFT-NS-i 3.29 ->
3.12, L-INS-i 3.90 -> 3.77, G-INS-i 3.50 -> 3.23; ITS-like L-INS-i 34.6 ->
32.0, FFT-NS-i 22.2 -> 20.1.  Tests: corpus 169/169 both builds, default
and NOSIMD; fuzz m1 m2 m3 m3gap m4add m8addpair m10merge m11profile
m11profilepair (120 each), m2 --thread 4.

Refinement fill on NEON (2026-12-09).  The refinement fill's vector row
also on arm64: two columns per step in float64x2_t.  The max is
vbslq_f64(vcgtq_f64(a,b),a,b), not vmaxq_f64, which differs on NaN and
on -0.0 against +0.0; no FMA in the object code.  qemu with LFILL_CHECK
identical (BB30013 --maxiterate 2, FFT-NS-i, L-INS-i, G-INS-i).
Raspberry Pi 5, CPU s, before | after: BB30013 FFT-NS-i 17.56 -> 16.74,
L-INS-i 19.74 -> 19.39, G-INS-i 17.10 -> 16.78, E-INS-i 21.97 -> 21.53;
ITS-like FFT-NS-i 113.7 -> 111.8, L-INS-i 176.2 -> 174.0.  Small (1-5 %)
but every case gains.  Pi output identical to x86 for these six cases;
corpus 169/169 on the Pi (quirks build, quirks with LFILL_CHECK, imafft).

NEON refinement fill, cheaper step (2026-12-09).  A perf profile on the
Pi 5 put pf_row first in every case (ITS-like FFT-NS-i 52 %); the loop is
bound by instruction throughput, not by its carry.  Two changes: the
maxima are vmaxq_f64 (one instruction against compare + select), and the
two kinds are packed with one table lookup and stored as one 16-bit
store.  vmaxq_f64 differs from a > b ? a : b only for NaN (none) and for
+0 against -0, equal values, so every comparison and the alignment are
the same; the check mode now counts +0 and -0 as the same cell value.
Pi 5, CPU s: BB30013 FFT-NS-i 16.77 -> 15.65 (fmax alone 15.95, packing
alone 16.59), ITS-like FFT-NS-i 111.8 -> 101.6.  Pi: the six cases
identical to before and to x86, check mode clean; corpus 169/169
(quirks, quirks checked, imafft, imafft NOSIMD); x86 corpus 169/169.
Other Pi hot spots: match_calc (BB30013 FFT-NS-i 30 %, load-bound) and,
in ITS-like L-INS-i, the imp matrix (fill 17 %, clear 9.5 %, row adds
9 %): about 4 MB, beyond the Pi's caches.

--add on very long sequences (2026-12-10).  The memsave profile aligner
(msalign.c) checked its result with a residue count that took '=' (the
new-gap character of --add) for a residue; upstream's seqlen counts it
as a gap.  So --add failed ("bug! hairetsu ga kowareta! (nglen)") once a
progressive step switched to memsave (len1 * len2 > 30000^2), where
upstream succeeds; also in CMAFFT v7.526-3.  Found by the real-world
benchmark; test input: 3 related 28 kb sequences + 10 added, two of them
unrelated 27 kb (24 s, 5 GB, too large for the corpus): now identical
to upstream.

Threaded --addfragments / --add with --6merpair (2026-12-10).  The loop
over the added sequences ran in parallel only when upstream's switch to
the memsave aligner (a group longer than 50000; then for every later
sequence, in order) was impossible by a length bound, existing length
+ longest added sequence; SARS-CoV-2 (30 kb + 30 kb) is above it, so
the Nextstrain-style placement ran on one thread (2000 genomes, 8
threads: upstream 8.4 s, CMAFFT/IMAFFT 37 s).  Now every sequence first
runs from alg 'A' in parallel and records whether it switched; results
before the first one that did are the serial loop's, and from it on the
loop reruns serially from the original sequences.  Only the --6merpair
path can switch (with a localhom constraint upstream never switches).
Identical output: corpus 169/169 both builds; fuzz m4add m4frag
m8addpair m8fragpair m8mapout m10largeadd (300 each, --thread 0 and 4);
SARS-CoV-2 placement identical to upstream at 1 and 8 threads; the
rerun path checked with a test build whose limit was 3000 (the switch
at the 18th of 40 sequences; --thread 0, 4, 8 identical).  Placement of
200 genomes on 8 threads: 4.0 -> 0.67 s.

### v1.1.0 (2026-12-11)

Release prep: README speed table remeasured (24 BAliBASE inputs >= 80
sequences, -j 1, idle i9-13900K), one thread / 16: auto 25.0 / 10.4,
FFT-NS-2 2.1 / 1.5, FFT-NS-i 21.1 / 7.4, L-INS-i 35.1 / 14.9, G-INS-i
30.7 / 13.1, E-INS-i 35.4 / 14.3, parttree 2.0 / 2.2 (MAFFT 146.5, 8.7,
77.8, 190.8, 176.7, 191.5, 8.9).  CMAFFT v7.526-4 took every speedup here
that keeps MAFFT's output; the real-world comparison is in BENCHMARKS.md.

### From CMAFFT v7.526-6 (2026-12-11)

Cherry-picked: L/G/E-INS-i thread counts capped so their DP matrices fit
in half the memory (par_cap_memory in tbfast), and FFT merges without the
quadratic segment append and with column profiles once per merge.  Output
unchanged (gate: corpus 169 compat and release, fuzz, BAliBASE 386 x 7
identical).  worldbench full, v1.1.0 -> this, i9-13900K: sars2-many one
thread 368.9 -> 325.1 s, 8 threads 80.4 -> 61.8 s wall; mito G-INS-i same
time, 8 threads 29.8 -> 27.0 GB peak.
Pi 5 check and CI before tagging; released as v1.1.1.
