cmafft for macOS (and other Unix systems): source and tests
===========================================================

Build:    ./build.sh
          needs a C compiler: on macOS the Xcode command line tools
          (xcode-select --install); Intel and Apple Silicon both work.
          CC=gcc-14 ./build.sh to use another compiler.

Use:      ./cmafft [options] input.fa > output.fa
          (the options of MAFFT 7.526; ./cmafft --help)

This is the upstream-compatible build of cmafft (CMAFFT_UPSTREAM_QUIRKS):
it keeps MAFFT's behaviour where the release build departs from it to
align better, so it can be checked against MAFFT's own outputs.  For
real work use the release build.

Testing:  ./run_tests.sh               all cases, in parallel
          ./run_tests.sh -k linsi      only cases whose name contains "linsi"
          ./run_tests.sh -j 1          one at a time

It runs every case in cases.txt and compares cmafft's output, exit status
and .tree/.map files byte for byte with expected/, the results of upstream
MAFFT 7.526 on Linux x86-64.  It ends with "N identical, M different" and
ALL IDENTICAL if nothing differs; out/results.txt lists every case, and
out/ keeps each case's output (.out) and messages (.err).

Please send out/results.txt (or the FAIL lines) back if anything differs.

cases.txt: name|exit status|tree file|map file|cmafft arguments
  (-: no such file).  Names: the regression corpus, then the random cases
  <option set>_<seed>, and t4_*: the same cases with --thread 4.
