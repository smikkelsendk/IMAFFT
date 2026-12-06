#!/usr/bin/env bash
# Run the regression cases in tests/cases.txt.
#
#   tests/run_tests.sh [options] [MAFFT_COMMAND]
#
#   -g        generate: write tests/expected/ from MAFFT_COMMAND (the oracle)
#   -j N      run N cases in parallel (default: number of CPUs)
#   -k REGEX  only run cases whose name matches REGEX
#   -e DIR    expected outputs in DIR instead of tests/expected (with -g:
#             write them there; strict_* cases are included then)
#   -v        print a diff for failing cases
#
# MAFFT_COMMAND defaults to ./build/cmafft.  Every case is run with
# --thread 0 equivalent defaults (single threaded) so results are
# deterministic.  The exit code of the command and its stdout are compared;
# stderr is kept in tests/out/ for inspection only, except that a case with
# expected/<name>.errgrep must have that text in its stderr.  strict_*
# cases test cmafft's own input checks: their expected files are written by
# hand, and -g (upstream as the oracle) skips them.
set -u
export LC_ALL=C
here=$(cd "$(dirname "$0")" && pwd)
root=$(dirname "$here")

expdir= generate=0 jobs=$(getconf _NPROCESSORS_ONLN 2>/dev/null || echo 4) filter=. verbose=0
while getopts "e:gj:k:v" o; do
	case $o in
	e) expdir=$(cd "$OPTARG" 2>/dev/null && pwd || { mkdir -p "$OPTARG" && cd "$OPTARG" && pwd; }) ;;
	g) generate=1 ;;
	j) jobs=$OPTARG ;;
	k) filter=$OPTARG ;;
	v) verbose=1 ;;
	*) sed -n '2,13p' "$0"; exit 2 ;;
	esac
done
shift $((OPTIND - 1))
cmd=${1:-$root/build/cmafft}

[ -n "$expdir" ] || expdir=$here/expected
if [ $generate = 1 ]; then outdir=$expdir; else outdir=$here/out; fi
mkdir -p "$outdir"
export D=$here/data CMD=$cmd OUTDIR=$outdir

# a native Windows program cannot open the /dev/fd/N path of <(...):
# skip the pipe cases there
case $(uname -s) in MINGW*|MSYS*|CYGWIN*) nopipe=1 ;; *) nopipe=0 ;; esac

# seconds with a fraction where date has %N (not BSD/macOS date)
now() {
	local t
	t=$(date +%s.%N)
	case $t in *N) date +%s ;; *) echo "$t" ;; esac
}
export -f now

run_case() {
	name=$1 args=$2
	local D=$D priv=
	rm -f "$OUTDIR/$name.tree"
	case " $args " in
	*" --treeout "*|*" --mapout "*)
		# the .tree (.map) file is written next to the input (added
		# sequences): use a private copy; both are compared via $name.tree
		priv=$OUTDIR/$name.data
		rm -rf "$priv" && cp -r "$D" "$priv" && D=$priv ;;
	esac
	start=$(now)
	# Arguments come from our own cases.txt; eval expands $D.
	eval "\"\$CMD\" $args" >"$OUTDIR/$name.out" 2>"$OUTDIR/$name.err" </dev/null
	echo $? >"$OUTDIR/$name.rc"
	end=$(now)
	echo "$end - $start" | bc >"$OUTDIR/$name.time"
	if [ -n "$priv" ]; then
		for t in "$priv"/*.tree "$priv"/*.map; do
			[ -e "$t" ] && { echo "== $(basename "$t")"; cat "$t"; }
		done >"$OUTDIR/$name.tree"
		rm -rf "$priv"
	fi
}
export -f run_case

grep -vE '^[[:space:]]*(#|$)' "$here/cases.txt" |
	sed -E 's/^[[:space:]]*([^ |]+)[[:space:]]*\|[[:space:]]*(.*)$/\1'"$(printf '\t')"'\2/' |
	awk -F'\t' -v f="$filter" -v g=$generate -v up=$([ "$expdir" = "$here/expected" ] && echo 1 || echo 0) -v nopipe=$nopipe \
	    '$1 ~ f && !( g && up && $1 ~ /^strict_/ ) && !( nopipe && index( $2, "<(" ) )' >"$outdir/.cases"

ncase=$(wc -l <"$outdir/.cases")
echo "running $ncase cases with $cmd ($jobs parallel)"
tr '\t' '\0' <"$outdir/.cases" | tr '\n' '\0' |
	xargs -0 -n 2 -P "$jobs" bash -c 'run_case "$0" "$1"'

if [ $generate = 1 ]; then
	rm -f "$outdir"/*.err
	echo "expected outputs written to $outdir"
	exit 0
fi

pass=0 fail=0 failed=()
total_ref=0 total_new=0
while IFS=$'\t' read -r name args; do
	exp=$expdir
	treeok=1
	if [ -e "$exp/$name.tree" ] || [ -e "$outdir/$name.tree" ]; then
		cmp -s "$exp/$name.tree" "$outdir/$name.tree" || treeok=0
	fi
	errok=1
	if [ -e "$exp/$name.errgrep" ]; then
		grep -qF -- "$(cat "$exp/$name.errgrep")" "$outdir/$name.err" || errok=0
	fi
	if cmp -s "$exp/$name.out" "$outdir/$name.out" && cmp -s "$exp/$name.rc" "$outdir/$name.rc" && [ $treeok = 1 ] && [ $errok = 1 ]; then
		pass=$((pass + 1)) status=ok
	else
		fail=$((fail + 1)) status=FAIL failed+=("$name")
	fi
	tr=$(cat "$exp/$name.time" 2>/dev/null || echo 0)
	tn=$(cat "$outdir/$name.time")
	total_ref=$(echo "$total_ref + $tr" | bc) total_new=$(echo "$total_new + $tn" | bc)
	printf "%-4s %-24s ref %7.2fs  new %7.2fs\n" "$status" "$name" "$tr" "$tn"
	if [ $status = FAIL ] && [ $verbose = 1 ]; then
		diff "$exp/$name.out" "$outdir/$name.out" | head -20
		echo "rc: expected $(cat "$exp/$name.rc") got $(cat "$outdir/$name.rc")"
		[ $treeok = 1 ] || diff "$exp/$name.tree" "$outdir/$name.tree" | head -10
	fi
done <"$outdir/.cases"

printf "\n%d passed, %d failed  (total time ref %.1fs, new %.1fs)\n" $pass $fail "$total_ref" "$total_new"
[ $fail = 0 ] || { echo "failed: ${failed[*]}"; exit 1; }
