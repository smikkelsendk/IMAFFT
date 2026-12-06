#!/bin/bash
# Kernel benchmark for M9: a fixed set of synthetic inputs and modes, timed
# single-threaded (and with -t N), every output compared with upstream
# (upstream outputs cached in build/perf/ref/).
#
# Usage: tools/perfbench.sh [-b binary] [-t threads] [-k regex] [-r repeats]
# Prints: case  seconds(best of repeats)  same|DIFF
set -e
export LC_ALL=C
cd "$(dirname "$0")/.."
BIN=build/imafft
THREADS=0
KEEP=.
REP=1
while getopts "b:t:k:r:" o; do
	case $o in
	b) BIN=$OPTARG ;;
	t) THREADS=$OPTARG ;;
	k) KEEP=$OPTARG ;;
	r) REP=$OPTARG ;;
	*) exit 2 ;;
	esac
done
D=build/perf
mkdir -p $D/ref $D/out
if [ ! -f $D/aa400.fa ]; then
	python3 -I - "$D" <<'EOF'
import random, sys
sys.path.insert(0, "tools")
import gen_testdata as g
d = sys.argv[1]
nt = [1, 1, 1, 1]
g.write_fasta(f"{d}/aa400.fa", g.evolve(random.Random(901), 100, 400, g.AA, g.AA_FREQ, 0.25, 0.02))
g.write_fasta(f"{d}/aa300x2000.fa", g.evolve(random.Random(902), 2000, 300, g.AA, g.AA_FREQ, 0.25, 0.02))
g.write_fasta(f"{d}/dna1500.fa", g.evolve(random.Random(903), 300, 1500, g.NT, nt, 0.20, 0.02))
g.write_fasta(f"{d}/dna1000x100.fa", g.evolve(random.Random(904), 100, 1000, g.NT, nt, 0.20, 0.02))
EOF
fi
# name input options
CASES="
aa_ns2|aa300x2000.fa|--retree 2
dna_ns2|dna1500.fa|--retree 2
aa_nsi|aa400.fa|--maxiterate 16
dna_nsi|dna1000x100.fa|--maxiterate 16
aa_nwnsi|aa400.fa|--nofft --maxiterate 16
aa_linsi|aa400.fa|--localpair --maxiterate 16
aa_ginsi|aa400.fa|--globalpair --maxiterate 16
dna_einsi|dna1000x100.fa|--genafpair --maxiterate 16
"
echo "$CASES" | while IFS='|' read -r name in opts; do
	[ -z "$name" ] && continue
	echo "$name" | grep -Eq "$KEEP" || continue
	ref=$D/ref/$name.fa
	[ -s $ref ] || ref/bin/mafft --thread 0 $opts $D/$in > $ref 2>/dev/null
	best=
	for r in $(seq $REP); do
		/usr/bin/time -o $D/out/$name.time -f %e $BIN --thread $THREADS $opts $D/$in > $D/out/$name.fa 2>/dev/null
		s=$(tail -1 $D/out/$name.time)
		if [ -z "$best" ] || awk "BEGIN{exit !($s < $best)}"; then best=$s; fi
	done
	if cmp -s $ref $D/out/$name.fa; then same=same; else same=DIFF; fi
	printf "%-10s %7s  %s\n" "$name" "$best" "$same"
done
