#!/usr/bin/env bash
# Check imafft on another platform (macOS, Windows/MSYS2, Linux on ARM)
# against upstream MAFFT on Linux x86-64, the reference.  No upstream build
# is needed there: the regression corpus's expected outputs are in git, and
# the fuzz cases' upstream outputs come in a pack made on Linux.
#
#   tools/portcheck.sh pack            (Linux, with ref/bin/mafft)
#       runs the fuzz sets below (upstream only where not cached yet) and
#       writes build/portpack.tar.gz: their cached upstream outputs.
#
#   tools/portcheck.sh check [PACK]    (the other platform)
#       builds imafft-quirks (make), runs the regression corpus, then the same
#       fuzz cases against the pack (PACK defaults to build/portpack.tar.gz),
#       single-threaded and with --thread 4.  Exit status 0 = all identical.
#
# Upstream built on macOS or Windows is no reference: its qsort (ties) and
# printf differ from glibc's; imafft reproduces the Linux results instead.
set -u
cd "$(dirname "$0")/.."

SETS="m1 m2 m3 m4add m4frag m4dir m4any m4auto m5 m8large m8retree m8treeout m8aamatrix
m8addpair m8fragpair m8mapout m10merge m10largeadd m10unalign m11profile m11profilepair"
N=${PORTN:-100}
SEED=${PORTSEED:-71}
MAXSIZE=${PORTMAX:-20000}
THREADSETS="m2 m3 m5 m8fragpair m11profile"

mode=${1:-}
case $mode in
pack)
	list=build/portpack.list
	rm -f "$list"
	for s in $SETS; do
		echo "== $s"
		python3 -I tools/fuzz_compare.py -n "$N" -s "$SEED" --options "$s" --max-size "$MAXSIZE" --pack "$list" | tail -1
	done
	sort -u "$list" | sed 's/$/.out/; p; s/\.out$/.rc/' >"$list.files"
	tar -C build/fuzz_cache -czf build/portpack.tar.gz -T "$list.files"
	rm -f "$list" "$list.files"
	echo "wrote build/portpack.tar.gz ($(du -h build/portpack.tar.gz | cut -f1))"
	;;
check)
	pack=${2:-build/portpack.tar.gz}
	fail=0
	echo "== platform: $(uname -s) $(uname -m)"
	make -j4 build/imafft-quirks || exit 1
	export IMAFFT=$PWD/build/imafft-quirks   # upstream behaviour: the expected outputs are upstream's
	echo "== regression corpus"
	out=$(tests/run_tests.sh -k "$(cat tests/supported_cases)" "$IMAFFT") || fail=1
	echo "$out" | tail -2
	if [ -f "$pack" ]; then
		cache=build/portcache
		rm -rf "$cache" && mkdir -p "$cache"
		tar -C "$cache" -xzf "$pack"
		fuzz() {   # set, extra options
			local out rc
			out=$(python3 -I tools/fuzz_compare.py -n "$N" -s "$SEED" --options "$1" --max-size "$MAXSIZE" --cache-only --cache "$cache" "${@:2}")
			rc=$?
			printf "== fuzz %-26s %s\n" "$1 ${*:2}" "$(echo "$out" | tail -1)"
			echo "$out" | grep '^DIFF' | head -5
			[ $rc = 0 ] || fail=1
		}
		for s in $SETS; do fuzz "$s"; done
		for s in $THREADSETS; do fuzz "$s" --thread 4; done
	else
		echo "== no $pack: fuzz skipped (make it on Linux with: tools/portcheck.sh pack)"
	fi
	[ $fail = 0 ] && echo "== PORTCHECK OK" || echo "== PORTCHECK FAILED"
	exit $fail
	;;
*)
	sed -n '2,19p' "$0"
	exit 2
	;;
esac
