#!/bin/sh
# Run every case in cases.txt with ./imafft (or the program given) and
# compare stdout, the exit status and any .tree/.map file with expected/,
# upstream MAFFT's results on Linux x86-64.  Outputs go to out/.
#
#   ./run_tests.sh [-j JOBS] [-k PATTERN] [IMAFFT]
#
# Exit status 0: all identical.
cd "$(dirname "$0")" || exit 2
LC_ALL=C; export LC_ALL

if [ "${1:-}" = --one ]; then   # one case (run in parallel by xargs)
	IFS='|' read -r name rc tree map args <<END
$2
END
	[ "$tree" = - ] || rm -f "$tree"
	[ "$map" = - ] || rm -f "$map"
	# shellcheck disable=SC2086  # args are words from cases.txt
	"$BIN" $args >"out/$name.out" 2>"out/$name.err" </dev/null
	got=$?
	why=
	[ "$got" = "$rc" ] || why="$why exit status $got (expected $rc);"
	cmp -s "out/$name.out" "expected/$name.out" || why="$why stdout;"
	for side in "$tree:tree" "$map:map"; do
		f=${side%:*} ext=${side##*:}
		[ "$f" = - ] && continue
		if [ -f "expected/$name.$ext" ]; then
			if [ -f "$f" ]; then cmp -s "$f" "expected/$name.$ext" || why="$why .$ext;"; else why="$why no .$ext;"; fi
		else
			[ -f "$f" ] && why="$why unexpected .$ext;"
		fi
		[ -f "$f" ] && mv "$f" "out/$name.$ext"
	done
	if [ -z "$why" ]; then
		echo "ok   $name"
	else
		echo "FAIL $name:$why  imafft $args"
	fi
	exit 0
fi

jobs=$(getconf _NPROCESSORS_ONLN 2>/dev/null || echo 4) pattern=.
while getopts "j:k:" o; do
	case $o in
	j) jobs=$OPTARG ;;
	k) pattern=$OPTARG ;;
	*) sed -n '2,8p' "$0"; exit 2 ;;
	esac
done
shift $((OPTIND - 1))
BIN=${1:-./imafft}
case $BIN in /*) ;; *) BIN=$PWD/$BIN ;; esac
[ -x "$BIN" ] || { echo "no $BIN (run ./build.sh first)"; exit 2; }
export BIN

rm -rf out && mkdir out
grep -E "^[^|]*($pattern)" cases.txt >out/.cases
echo "$(uname -s) $(uname -m): $(wc -l <out/.cases | tr -d ' ') cases with $BIN ($jobs parallel)"
tr '\n' '\0' <out/.cases | xargs -0 -n 1 -P "$jobs" ./run_tests.sh --one >out/results.txt
total=$(wc -l <out/.cases | tr -d ' ')
pass=$(grep -c '^ok' out/results.txt)
fail=$((total - pass))
grep '^FAIL' out/results.txt | sort
echo "$pass identical, $fail different (details: out/results.txt)"
[ "$fail" = 0 ] && [ "$pass" -gt 0 ] && echo "ALL IDENTICAL"
[ "$fail" = 0 ] && [ "$pass" -gt 0 ]
