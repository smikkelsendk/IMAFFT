#!/usr/bin/env bash
# Delete functions in the legacy (upstream-derived) files of src/ that the
# linker reports as unreachable from imafft's main (--gc-sections), then drop
# prototypes of functions that no longer exist from functions.h and
# mltaln.h.  New modules (Makefile's MODULES list) are never touched: their API
# may be used by tests before main uses it.  Run 'make check' afterwards.
set -eu
root=$(cd "$(dirname "$0")/.." && pwd)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
cd "$root"
for f in src/*.c; do
	gcc -O0 -std=gnu99 -Isrc -ffunction-sections -fdata-sections -w -c "$f" -o "$work/$(basename "$f" .c).o"
done
gcc -o "$work/cm" "$work"/*.o -lm -lpthread -Wl,--gc-sections -Wl,--print-gc-sections 2>&1 |
	grep "$work" | sed -E "s/.*section '\.([a-z]+)\.([^']+)' in file '.*\/([^/]+)\.o'/\1 \3 \2/" >"$work/removed.txt"
new=$(sed -n 's/^MODULES *= *//p' Makefile)
python3 -I - "$work/removed.txt" $new <<'PY'
import collections, glob, json, re, subprocess, sys
rm = collections.defaultdict(set)
new = set(sys.argv[2:])
for l in open(sys.argv[1]):
    p = l.split()
    if len(p) == 3 and p[0] == 'text' and p[1] not in new: rm['src/' + p[1] + '.c'].add(p[2])
total = 0
for f, names in sorted(rm.items()):
    out = subprocess.run(['ctags', '--output-format=json', '--fields=+ne', '--kinds-C=f', '-o', '-', f],
                         capture_output=True, text=True).stdout
    lines = open(f, encoding='latin-1').read().split('\n')
    keep = [True] * len(lines); found = set()
    for t in (json.loads(x) for x in out.splitlines() if x.strip()):
        if t['name'] in names and t['name'] not in found:
            found.add(t['name'])
            for i in range(t['line'] - 1, t['end']): keep[i] = False
    total += keep.count(False)
    open(f, 'w', encoding='latin-1').write('\n'.join(l for l, k in zip(lines, keep) if k))
out = subprocess.run(['ctags', '--output-format=json', '--kinds-C=f', '-o', '-'] + glob.glob('src/*.c'),
                     capture_output=True, text=True).stdout
defined = {json.loads(x)['name'] for x in out.splitlines() if x.strip()}
protos = 0
for h in ['src/functions.h', 'src/mltaln.h']:
    lines = open(h, encoding='latin-1').read().split('\n'); new = []
    for l in lines:
        m = re.match(r'\s*extern\s+[\w\s\*]+?\b(\w+)\s*\(', l)
        if m and m.group(1) not in defined and l.rstrip().endswith(';'): protos += 1; continue
        new.append(l)
    open(h, 'w', encoding='latin-1').write('\n'.join(new))
print(f"removed {total} lines of unreachable functions, {protos} stale prototypes")
PY
