/* app.js: the page: input, options, running the aligner, results. */
'use strict';

(() => {
	const $ = id => document.getElementById(id);
	const BIG = 1 << 20;   // inputs larger than this stay out of the text box

	const STRATEGIES = {
		auto: { args: ['--auto'], label: 'Auto', help: 'L-INS-i for small inputs, FFT-NS-i for medium, FFT-NS-2 for large ones.' },
		fftns2: { args: [], label: 'FFT-NS-2', help: 'Progressive alignment with two guide trees. Fast; fine for most inputs.' },
		fftns1: { args: ['--retree', '1'], label: 'FFT-NS-1', help: 'One guide tree: the fastest, a rough alignment.' },
		fftnsi: { args: ['--maxiterate', '2'], label: 'FFT-NS-i', help: 'FFT-NS-2 followed by iterative refinement.' },
		nwns2: { args: ['--nofft'], label: 'NW-NS-2', help: 'Progressive alignment with full dynamic programming instead of FFT anchoring.' },
		linsi: { args: ['--localpair', '--maxiterate', '1000'], label: 'L-INS-i', help: 'Local pairwise alignments and refinement. Most accurate for sequences with one alignable domain; up to a few hundred sequences.' },
		ginsi: { args: ['--globalpair', '--maxiterate', '1000'], label: 'G-INS-i', help: 'Global pairwise alignments and refinement, for sequences of similar length that are homologous over their whole length.' },
		einsi: { args: ['--genafpair', '--maxiterate', '1000'], label: 'E-INS-i', help: 'For sequences with several conserved domains in long unalignable regions.' },
		parttree: { args: ['--parttree'], label: 'PartTree', help: 'Fast guide tree for tens of thousands of sequences; slightly less accurate. With 2 refinement iterations (More options), about as accurate as FFT-NS-i.' },
	};
	const FORMATS = {
		fasta: { args: [], ext: 'fasta', label: 'FASTA' },
		clustal: { args: ['--clustalout'], ext: 'aln', label: 'CLUSTAL' },
		phylip: { args: ['--phylipout'], ext: 'phy', label: 'PHYLIP' },
	};

	// ---- engine ------------------------------------------------------------
	const threaded = !!(window.crossOriginIsolated && typeof SharedArrayBuffer !== 'undefined');
	const build = threaded ? 'mt' : 'st';
	const cores = Math.max(1, Math.min(navigator.hardwareConcurrency || 1, 64));

	function setEngine(state, text, title) {
		const el = $('engine');
		el.className = 'engine ' + state;
		$('engine-text').textContent = text;
		el.title = title;
	}

	if (location.protocol === 'file:') {
		setEngine('fail', 'Needs a web server', 'Browsers do not run WebAssembly workers from file:// pages. Run tools/serve.py (or any web server) and open http://localhost:8000.');
	} else {
		fetch(`imafft-${build}.wasm`, { method: 'HEAD' }).then(r => {
			if (!r.ok) throw new Error(r.status);
			if (threaded) setEngine('ready', `Ready · up to ${cores} threads`, 'Multi-threaded WebAssembly build. Output is identical for any number of threads.');
			else setEngine('ready', 'Ready · 1 thread', 'Single-threaded build: this page is not cross-origin isolated, so the browser does not allow shared-memory threads. Serve it with tools/serve.py (or the COOP/COEP headers) for threads.');
			updateRunnable();
		}).catch(() => setEngine('fail', 'Aligner not found', `imafft-${build}.wasm is missing next to this page: run make web.`));
	}

	// ---- what this build is made from (version.js, written by make) ----------
	(() => {
		const b = window.IMAFFT_BUILD;
		if (!b || !b.repo) return;   // keep the plain link of index.html
		const dirty = /-dirty$/.test(b.revision);
		const rev = b.revision.replace(/-dirty$/, '');
		const past = /^(.*)-(\d+)-g[0-9a-f]+$/.exec(rev);   // n commits after a tag
		const tagged = !past && rev !== b.commit.slice(0, rev.length) && rev !== 'unknown';
		const short = b.commit.slice(0, 7);
		const link = (href, text) => { const a = document.createElement('a'); a.href = href; a.rel = 'noopener'; a.textContent = text; return a; };

		const src = $('source-link');
		src.href = `${b.repo}/tree/${tagged && !dirty ? rev : b.commit}`;
		$('source-text').textContent = tagged ? `Source · ${rev}` : `Source · ${short}`;
		src.title = `IMAFFT source code on GitHub, at the revision this page was built from`;

		const p = $('build-info');
		p.textContent = '';
		p.append('This build: IMAFFT ');
		if (tagged) p.append(link(`${b.repo}/releases/tag/${rev}`, `release ${rev}`), ' (commit ');
		else if (past) p.append(`${past[2]} commit${past[2] === '1' ? '' : 's'} after `, link(`${b.repo}/releases/tag/${past[1]}`, past[1]), ' (commit ');
		else p.append('(commit ');
		p.append(link(`${b.repo}/commit/${b.commit}`, short), `, ${b.date})`);
		if (dirty) p.append(', with local changes that are not in any commit');
		p.append(`, compiled to WebAssembly with Emscripten ${b.emscripten}. `, link(b.repo, 'Source code and native binaries on GitHub'), '.');
	})();

	const tf = $('threads');
	if (threaded) {
		tf.max = cores;
		tf.value = Math.min(cores, 8);
	} else {
		$('threads-field').hidden = true;
	}

	// ---- inputs ------------------------------------------------------------
	const state = {
		input: { name: '', text: '', sum: null },
		add: { name: '', text: '', sum: null },
		worker: null,
		result: null,
	};

	function describe(sum) {
		if (!sum || !sum.n) return '';
		const len = sum.minL === sum.maxL ? `${sum.maxL}` : `${sum.minL}–${sum.maxL}`;
		return `${sum.n.toLocaleString()} sequence${sum.n > 1 ? 's' : ''} · length ${len} · ${sum.type || 'no residues'}`;
	}

	function updateSummary() {
		const s = state.input.sum, el = $('summary');
		el.classList.toggle('bad', !!(s && s.notFasta));
		if (!state.input.text.trim()) el.textContent = 'No sequences yet';
		else if (s.notFasta) el.textContent = 'Not FASTA: each sequence needs a line starting with ">"';
		else el.textContent = describe(s);
		const a = state.add.sum, ael = $('addsummary');
		ael.classList.toggle('bad', !!(a && a.notFasta));
		ael.textContent = !state.add.text.trim() ? '' : a.notFasta ? 'Not FASTA' : describe(a);
		updateRunnable();
	}

	function setInput(which, name, text) {
		const slot = state[which];
		slot.name = name;
		slot.text = text;
		slot.sum = Formats.summarize(text);
		if (which === 'input') {
			const big = text.length > BIG;
			$('input').hidden = big;
			$('loaded').hidden = !big;
			if (big) {
				$('loaded-name').textContent = name || 'input';
				$('loaded-size').textContent = (text.length / BIG).toFixed(1) + ' MB';
				$('input').value = '';
			} else if ($('input').value !== text) $('input').value = text;
		} else if ($('addinput').value !== text) $('addinput').value = text.length > BIG ? '' : text;
		updateSummary();
		updateCommand();
	}

	const typing = {};
	for (const [box, which] of [['input', 'input'], ['addinput', 'add']]) {
		$(box).addEventListener('input', () => {
			clearTimeout(typing[which]);
			typing[which] = setTimeout(() => setInput(which, '', $(box).value), 150);
		});
	}
	$('loaded-show').addEventListener('click', () => {
		$('input').value = state.input.text;
		$('input').hidden = false;
		$('loaded').hidden = true;
	});
	$('clear').addEventListener('click', () => { setInput('input', '', ''); $('input').focus(); });

	async function readFile(file) {
		const text = await file.text();
		return text.replace(/^﻿/, '');
	}
	$('file').addEventListener('change', async e => {
		const f = e.target.files[0];
		if (f) setInput('input', f.name, await readFile(f));
		e.target.value = '';
	});
	$('addfile').addEventListener('change', async e => {
		const f = e.target.files[0];
		if (f) setInput('add', f.name, await readFile(f));
		e.target.value = '';
	});
	document.querySelectorAll('[data-example]').forEach(b => b.addEventListener('click', async () => {
		const name = b.dataset.example;
		const r = await fetch('examples/' + name);
		setInput('input', name, await r.text());
	}));

	const drop = $('drop');
	['dragenter', 'dragover'].forEach(t => drop.addEventListener(t, e => { e.preventDefault(); drop.classList.add('over'); }));
	['dragleave', 'drop'].forEach(t => drop.addEventListener(t, () => drop.classList.remove('over')));
	drop.addEventListener('drop', async e => {
		e.preventDefault();
		const f = e.dataTransfer.files[0];
		if (f) setInput('input', f.name, await readFile(f));
		else {
			const t = e.dataTransfer.getData('text');
			if (t) setInput('input', '', t);
		}
	});

	// ---- options -----------------------------------------------------------
	const optionIds = ['strategy', 'seqtype', 'format', 'order', 'maxiterate', 'op', 'ep', 'matrix', 'kimura', 'direction', 'treeout', 'preservecase', 'anysymbol', 'extra', 'addmode', 'keeplength', 'mapout', 'threads', 'scheme'];
	try {
		const saved = JSON.parse(localStorage.getItem('imafft-options') || '{}');
		for (const id of optionIds) {
			if (!(id in saved)) continue;
			const el = $(id);
			if (id === 'threads' && !threaded) continue;
			if (el.type === 'checkbox') el.checked = saved[id];
			else el.value = saved[id];
		}
	} catch (e) { /* ignore */ }
	function saveOptions() {
		const o = {};
		for (const id of optionIds) {
			if (id === 'threads' && !threaded) continue;   // the slider is fixed at 1 then
			const el = $(id);
			o[id] = el.type === 'checkbox' ? el.checked : el.value;
		}
		try { localStorage.setItem('imafft-options', JSON.stringify(o)); } catch (e) { /* ignore */ }
	}
	if ($('addmode').value) $('add').open = true;

	// split like a shell would (quotes, no expansion)
	function splitArgs(s) {
		const out = [];
		const re = /"([^"]*)"|'([^']*)'|(\S+)/g;
		let m;
		while ((m = re.exec(s))) out.push(m[1] ?? m[2] ?? m[3]);
		return out;
	}

	function threadCount(extra) {
		const i = extra.indexOf('--thread');
		if (i >= 0 && i + 1 < extra.length) {
			const n = parseInt(extra[i + 1], 10);
			return n < 0 ? cores : Math.max(1, Math.min(n || 1, cores));
		}
		return threaded ? +tf.value : 1;
	}

	function buildArgs() {
		const st = STRATEGIES[$('strategy').value];
		let a = st.args.slice();
		const it = $('maxiterate').value;
		if (it !== '') {
			const i = a.indexOf('--maxiterate');
			if (i >= 0) a.splice(i, 2);
			a.push('--maxiterate', it);
		}
		const pick = id => { const v = $(id).value; if (v) a.push(...v.split(' ')); };
		pick('seqtype');
		pick('matrix');
		pick('kimura');
		pick('direction');
		pick('order');
		if ($('op').value !== '') a.push('--op', $('op').value);
		if ($('ep').value !== '') a.push('--ep', $('ep').value);
		a.push(...FORMATS[$('format').value].args);
		if ($('treeout').checked) a.push('--treeout');
		if ($('preservecase').checked) a.push('--preservecase');
		if ($('anysymbol').checked) a.push('--anysymbol');
		const extra = splitArgs($('extra').value);
		const threads = threadCount(extra);
		if (threads > 1 && !extra.includes('--thread')) a.push('--thread', String(threads));
		a.push(...extra);
		const addmode = $('addmode').value;
		if (addmode) {
			a.push(addmode, 'add.fa');
			if ($('keeplength').checked) a.push('--keeplength');
			if ($('mapout').checked) a.push('--mapout');
		}
		a.push('input.fa');
		return { args: a, threads, addmode };
	}

	function shellQuote(s) { return /^[\w@%+=:,./-]+$/.test(s) ? s : `'${s.replace(/'/g, `'\\''`)}'`; }

	function updateCommand() {
		const { args } = buildArgs();
		const shown = args.map(x => x === 'input.fa' ? (state.input.name || 'input.fa') : x === 'add.fa' ? (state.add.name || 'new.fa') : x);
		$('cmd').textContent = ['imafft', ...shown.map(shellQuote)].join(' ') + ' > ' + outName();
		$('strategy-help').textContent = STRATEGIES[$('strategy').value].help;
		$('threads-out').textContent = tf.value;
		const amino = $('seqtype').value !== '--nuc';
		$('matrix').disabled = !amino;
		updateRunnable();
		saveOptions();
	}

	function baseName() {
		const n = state.input.name;
		return n ? n.replace(/\.[^.]*$/, '') || n : 'alignment';
	}
	function outName() { return `${baseName()}.aligned.${FORMATS[$('format').value].ext}`; }

	function updateRunnable() {
		const s = state.input.sum, a = state.add.sum, addmode = $('addmode').value;
		const ok = s && s.n > 0 && !s.notFasta && (!addmode || (a && a.n > 0 && !a.notFasta));
		$('run').disabled = !ok || !!state.worker || $('engine').classList.contains('fail') || !$('engine').classList.contains('ready');
	}

	document.querySelectorAll('#options-panel select, #options-panel input').forEach(el => {
		el.addEventListener('input', updateCommand);
		el.addEventListener('change', updateCommand);
	});

	// ---- running -----------------------------------------------------------
	const enc = new TextEncoder();
	let log = { lines: [''], cr: false, dirty: false };

	function logWrite(text) {
		for (const part of text.split(/(\r\n|\r|\n)/)) {
			if (part === '\n' || part === '\r\n') { log.lines.push(''); log.cr = false; }
			else if (part === '\r') log.cr = true;
			else if (part) {
				if (log.cr) { log.lines[log.lines.length - 1] = ''; log.cr = false; }
				log.lines[log.lines.length - 1] += part;
			}
		}
		if (log.lines.length > 3000) log.lines.splice(0, log.lines.length - 2000);
		if (!log.dirty) {
			log.dirty = true;
			requestAnimationFrame(() => {
				log.dirty = false;
				const pre = $('log'), stick = pre.scrollTop + pre.clientHeight >= pre.scrollHeight - 4;
				pre.textContent = log.lines.join('\n');
				if (stick) pre.scrollTop = pre.scrollHeight;
			});
		}
	}
	function lastLogLine() {
		for (let i = log.lines.length - 1; i >= 0; i--) if (log.lines[i].trim()) return log.lines[i].trim();
		return '';
	}

	let timer = null;
	function setStatus(html, cls = '') {
		const el = $('status');
		el.className = 'status ' + cls;
		el.innerHTML = html;
	}
	const esc = s => s.replace(/[&<>"]/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' }[c]));

	function run() {
		if ($('run').disabled) return;
		const { args, threads, addmode } = buildArgs();
		const files = { 'input.fa': enc.encode(state.input.text) };
		if (addmode) files['add.fa'] = enc.encode(state.add.text);
		const job = {
			args, threads, addmode,
			strategy: STRATEGIES[$('strategy').value].label,
			format: $('format').value,
			name: baseName(),
			type: $('seqtype').value === '--nuc' ? 'nucleotide' : $('seqtype').value === '--amino' ? 'amino acid' : (state.input.sum && state.input.sum.type),
		};
		log = { lines: [''], cr: false, dirty: false };
		$('log').textContent = '';
		$('log-box').hidden = false;
		$('error').hidden = true;
		$('cancel').hidden = false;

		const w = new Worker('worker.js');
		state.worker = w;
		updateRunnable();
		const t0 = performance.now();
		const tick = () => {
			const s = ((performance.now() - t0) / 1000).toFixed(1);
			const last = lastLogLine();
			setStatus(`<span class="spinner"></span>Aligning… ${s} s${last ? ' · <span>' + esc(last.slice(0, 60)) + '</span>' : ''}`);
		};
		tick();
		timer = setInterval(tick, 200);

		const finish = () => {
			clearInterval(timer);
			w.terminate();
			state.worker = null;
			$('cancel').hidden = true;
			updateRunnable();
		};
		w.onmessage = ev => {
			const m = ev.data;
			if (m.type === 'stderr') { logWrite(m.text); return; }
			const secs = (performance.now() - t0) / 1000;
			finish();
			if (m.type === 'error') { showError(m.message); return; }
			if (m.code === 2) { showError('imafft refused the input or an option (status 2):'); return; }
			if (m.code !== 0) {
				const oom = log.lines.slice(-5).some(l => /out of memory/.test(l));
				showError(`imafft exited with status ${m.code}.` + (oom ? ' In a browser it gets at most 4 GB of memory; the native imafft can align larger inputs.' : ''));
				return;
			}
			setStatus(`Done in ${secs.toFixed(secs < 10 ? 2 : 1)} s`, 'good');
			showResult({ ...job, secs, stdout: m.stdout, files: m.files });
		};
		w.onerror = e => { finish(); showError(e.message || 'The worker failed to start.'); };
		$('cancel').onclick = () => { finish(); setStatus('Cancelled', 'bad'); };
		w.postMessage({ build, args, files, threads }, Object.values(files).map(b => b.buffer));
	}
	$('run').addEventListener('click', run);
	document.addEventListener('keydown', e => { if (e.key === 'Enter' && (e.ctrlKey || e.metaKey)) run(); });

	function showError(message) {
		setStatus('Failed', 'bad');
		const tail = log.lines.filter(l => l.trim()).slice(-12).join('\n');
		$('error-text').textContent = message + (tail ? '\n\n' + tail : '');
		$('error').hidden = false;
		$('error').scrollIntoView({ behavior: 'smooth', block: 'nearest' });
	}

	// ---- results -----------------------------------------------------------
	const viewer = new AlignmentViewer.Viewer($('viewer'));
	$('scheme').addEventListener('change', () => { viewer.setScheme($('scheme').value); saveOptions(); });
	viewer.setScheme($('scheme').value);
	$('zoom-in').addEventListener('click', () => viewer.setZoom(viewer.zoom + 1));
	$('zoom-out').addEventListener('click', () => viewer.setZoom(viewer.zoom - 1));
	$('goto').addEventListener('submit', e => { e.preventDefault(); viewer.goToColumn(+$('goto-col').value); });

	function download(name, data, type = 'text/plain') {
		const url = URL.createObjectURL(new Blob([data], { type }));
		const a = document.createElement('a');
		a.href = url;
		a.download = name;
		document.body.append(a);
		a.click();
		a.remove();
		setTimeout(() => URL.revokeObjectURL(url), 10000);
	}

	function button(label, cls, fn, title) {
		const b = document.createElement('button');
		b.type = 'button';
		b.className = 'btn small ' + cls;
		b.textContent = label;
		if (title) b.title = title;
		b.addEventListener('click', fn);
		return b;
	}

	function detectType(aln) {
		let nuc = 0, all = 0;
		for (let i = 0; i < Math.min(aln.seqs.length, 200); i++) {
			for (const ch of aln.seqs[i].slice(0, 2000).toUpperCase()) {
				if (ch >= 'A' && ch <= 'Z') { all++; if ('ACGTUN'.includes(ch)) nuc++; }
			}
		}
		return all && nuc / all > 0.85 ? 'nucleotide' : 'amino acid';
	}

	function showResult(r) {
		const text = new TextDecoder().decode(r.stdout);
		let aln;
		try { aln = Formats.parseAlignment(text); }
		catch (e) { showError('The output could not be read: ' + e.message); return; }
		if (!aln.names.length) { showError('imafft produced no alignment.'); return; }
		state.result = { ...r, text, aln };
		const type = detectType(aln);
		const L = aln.seqs.reduce((m, s) => Math.max(m, s.length), 0);
		let gaps = 0, cells = 0;
		for (const s of aln.seqs) { cells += s.length; for (let i = 0; i < s.length; i++) if (s.charCodeAt(i) === 45) gaps++; }
		const bits = [`${aln.names.length.toLocaleString()} sequences × ${L.toLocaleString()} columns`, `${cells ? Math.round(100 * gaps / cells) : 0}% gaps`];
		if (r.strategy) bits.push(r.strategy + (r.threads > 1 ? `, ${r.threads} threads` : ''));
		if (r.secs != null) bits.push(`${r.secs.toFixed(r.secs < 10 ? 2 : 1)} s`);
		$('result-summary').textContent = bits.join(' · ');

		const dl = $('downloads');
		dl.innerHTML = '';
		const fmt = FORMATS[r.format || 'fasta'];
		dl.append(button(`Download ${fmt.label}`, 'primary', () => download(`${r.name}.aligned.${fmt.ext}`, r.stdout || text), 'The alignment exactly as imafft wrote it'));
		if (r.format && r.format !== 'fasta') dl.append(button('FASTA', '', () => download(`${r.name}.aligned.fasta`, Formats.toFasta(aln)), r.format === 'phylip' ? 'Converted from the PHYLIP output: names are cut to 10 characters' : 'Converted from the alignment'));
		for (const [f, bytes] of Object.entries(r.files || {})) {
			if (f.endsWith('.tree')) dl.append(button('Guide tree', '', () => download(`${r.name}.tree`, bytes), 'Guide tree (--treeout), Newick'));
			else if (f.endsWith('.map')) dl.append(button('Insertion map', '', () => download(`${r.name}.map`, bytes), '--mapout'));
		}
		if (r.args) dl.append(button('Log', '', () => download(`${r.name}.log`, `$ imafft ${r.args.map(shellQuote).join(' ')}\n\n` + log.lines.join('\n')), 'Progress messages of the run'));
		const copy = button('Copy', '', async () => {
			try { await navigator.clipboard.writeText(text); copy.textContent = 'Copied'; }
			catch (e) { copy.textContent = 'Copy failed'; }
			setTimeout(() => { copy.textContent = 'Copy'; }, 1500);
		}, 'Copy the alignment to the clipboard');
		dl.append(copy);

		$('result').hidden = false;
		viewer.setAlignment(aln, type);
		$('result').scrollIntoView({ behavior: 'smooth', block: 'start' });
	}

	// view an existing alignment without aligning
	$('view-only').addEventListener('click', () => $('view-file').click());
	$('view-file').addEventListener('change', async e => {
		const f = e.target.files[0];
		e.target.value = '';
		if (!f) return;
		const text = await readFile(f);
		let aln;
		try { aln = Formats.parseAlignment(text); }
		catch (err) { showError(`${f.name}: ${err.message}`); return; }
		const name = f.name.replace(/\.[^.]*$/, '') || 'alignment';
		const fmt = /^CLUSTAL/i.test(text.trimStart()) ? 'clustal' : /^>/.test(text.trimStart()) ? 'fasta' : 'phylip';
		log = { lines: [''], cr: false, dirty: false };
		showResult({ stdout: enc.encode(text), name, format: fmt, files: {} });
	});

	updateCommand();
	updateSummary();
})();
