// Run the regression corpus through a web build (make web), the way the page
// runs it: a fresh instance per case, inputs in the in-memory file system,
// stdout captured by runner.js.  Compares with tests/expected-imafft/
// (native imafft's own outputs) byte for byte, as make selftest does.
//
//   node tests/web_run.mjs [--build st|mt] [--threads N] [-k REGEX]
//                          [-j JOBS] [-v]
//
// There are no pipes here: a case's <(cat FILE) is given as FILE.
import { fork } from 'node:child_process';
import { createRequire } from 'node:module';
import fs from 'node:fs';
import os from 'node:os';
import path from 'node:path';
import { fileURLToPath } from 'node:url';

const require = createRequire(import.meta.url);
const here = path.dirname(fileURLToPath(import.meta.url));
const root = path.dirname(here);

const argv = process.argv.slice(2);
const opt = { build: 'st', threads: 1, k: null, j: Math.max(1, os.cpus().length / 2 | 0), v: false, names: null };
for (let i = 0; i < argv.length; i++) {
	const a = argv[i];
	if (a === '--build') opt.build = argv[++i];
	else if (a === '--threads') opt.threads = +argv[++i];
	else if (a === '-k') opt.k = argv[++i];
	else if (a === '-j') opt.j = +argv[++i];
	else if (a === '-v') opt.v = true;
	else if (a === '--names') opt.names = argv[++i];
	else { console.error('unknown option ' + a); process.exit(2); }
}

const tdir = here;
const expDir = path.join(tdir, 'expected-imafft');

// A case: { name, args: [...] }.  The data files are loaded per case, under
// the same relative paths (d/ for $D).
function loadCases() {
	const filter = new RegExp(opt.k || '.');
	return fs.readFileSync(path.join(tdir, 'cases.txt'), 'utf8').split('\n')
		.filter(l => l.trim() && !/^\s*#/.test(l))
		.map(l => {
			const m = /^\s*([^ |]+)\s*\|\s*(.*)$/.exec(l);
			return { name: m[1], args: m[2].replace(/<\(cat ([^)]+)\)/g, '$1').replace(/\$D/g, 'd').split(/\s+/).filter(Boolean) };
		})
		.filter(c => filter.test(c.name));
}

function caseFiles() {
	const files = {}, dd = path.join(tdir, 'data');
	for (const n of fs.readdirSync(dd, { recursive: true })) {
		const p = path.join(dd, n);
		if (fs.statSync(p).isFile()) files['d/' + n.split(path.sep).join('/')] = new Uint8Array(fs.readFileSync(p));
	}
	return files;
}

async function runCase(c) {
	const factory = require(path.join(root, 'web', `imafft-${opt.build}.js`));
	const runner = require(path.join(root, 'web', 'runner.js'));
	let args = c.args;
	if (opt.build === 'mt' && opt.threads > 1 && !args.includes('--thread')) args = ['--thread', String(opt.threads), ...args];
	const ti = args.indexOf('--thread');
	const pool = ti >= 0 ? Math.max(1, Math.min(+args[ti + 1] || 1, os.cpus().length)) : 1;
	let err = '';
	const t0 = performance.now();
	const r = await runner.run({ factory, args, files: caseFiles(), threads: pool, onStderr: s => { err += s; } });
	const secs = (performance.now() - t0) / 1000;
	const problems = [];
	const exp = n => { const p = path.join(expDir, c.name + n); return fs.existsSync(p) ? fs.readFileSync(p) : null; };
	if (!Buffer.from(r.stdout).equals(exp('.out') || Buffer.alloc(0))) problems.push('stdout differs');
	const rc = +String(exp('.rc')).trim();
	if (r.code !== rc) problems.push(`exit code ${r.code}, expected ${rc}`);
	// --treeout / --mapout files, as run_tests.sh collects them
	const extra = Object.keys(r.files).filter(n => /\.(tree|map)$/.test(n))
		.sort((a, b) => (a.endsWith('.tree') === b.endsWith('.tree') ? (a < b ? -1 : 1) : a.endsWith('.tree') ? -1 : 1));
	let tree = null;
	if (extra.length) tree = Buffer.concat(extra.map(n => Buffer.concat([Buffer.from('== ' + path.basename(n) + '\n'), Buffer.from(r.files[n])])));
	const etree = exp('.tree');
	if ((etree || tree) && !(etree && tree && etree.equals(tree))) problems.push('tree/map differs');
	// the expected messages are kept with the upstream outputs only
	const eg = path.join(tdir, 'expected', c.name + '.errgrep');
	if (fs.existsSync(eg)) {
		const want = fs.readFileSync(eg, 'utf8').replace(/\n$/, '');
		if (!err.includes(want)) problems.push('stderr lacks ' + JSON.stringify(want));
	}
	return { name: c.name, ok: !problems.length, problems, secs, err: problems.length ? err.slice(-600) : '' };
}

// Children run a few cases each and exit: a node process does not give back
// the memory of finished threaded instances (their workers and shared
// memories), so one process for hundreds of cases runs out of memory.  (The
// page does not have this problem: it terminates its worker after each run.)
const BATCH = 16;
if (opt.names) {
	const want = new Set(opt.names.split(','));
	for (const c of loadCases().filter(c => want.has(c.name))) {
		let res;
		try { res = await runCase(c); }
		catch (e) { res = { name: c.name, ok: false, problems: ['crashed: ' + (e && e.stack || e)], secs: 0, err: '' }; }
		process.send(res);
	}
	process.exit(0);
} else {
	const cases = loadCases();
	console.log(`running ${cases.length} corpus cases with web/imafft-${opt.build}.js` + (opt.build === 'mt' ? `, --thread ${opt.threads}` : '') + ` (${opt.j} parallel)`);
	const results = new Map();
	const queue = [];
	for (let i = 0; i < cases.length; i += BATCH) queue.push(cases.slice(i, i + BATCH).map(c => c.name));
	const childArgs = argv.filter((a, i) => a !== '-j' && argv[i - 1] !== '-j');
	await Promise.all(Array.from({ length: opt.j }, async () => {
		while (queue.length) {
			const batch = queue.shift();
			await new Promise(resolve => {
				const p = fork(fileURLToPath(import.meta.url), childArgs.concat(['--names', batch.join(',')]), { stdio: ['ignore', 'inherit', 'inherit', 'ipc'] });
				p.on('message', r => results.set(r.name, r));
				p.on('exit', (code, sig) => {
					for (const n of batch) if (!results.has(n)) results.set(n, { name: n, ok: false, problems: [`test process died (${sig || 'exit ' + code})`], secs: 0 });
					resolve();
				});
			});
		}
	}));
	let fail = [];
	let total = 0;
	for (const c of cases) {
		const r = results.get(c.name) || { name: c.name, ok: false, problems: ['no result'], secs: 0 };
		total += r.secs;
		console.log(`${r.ok ? 'ok  ' : 'FAIL'} ${r.name.padEnd(28)} ${r.secs.toFixed(2).padStart(7)}s${r.ok ? '' : '  ' + r.problems.join('; ')}`);
		if (!r.ok) { fail.push(r.name); if (opt.v && r.err) console.log(r.err); }
	}
	console.log(`\n${cases.length - fail.length} passed, ${fail.length} failed (total ${total.toFixed(1)}s)`);
	if (fail.length) { console.log('failed: ' + fail.join(' ')); process.exit(1); }
}
