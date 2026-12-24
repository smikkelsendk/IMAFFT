/* worker.js: runs one alignment off the page's thread.
 *
 * The page starts one worker per run and terminates it afterwards (which
 * also stops the threaded build's own workers), so Cancel is immediate.
 *
 * in:  { build: 'st' | 'mt', args: [...], files: { name: Uint8Array }, threads }
 * out: { type: 'stderr', text }
 *      { type: 'done', code, stdout: Uint8Array, files: { name: Uint8Array } }
 *      { type: 'error', message } */
'use strict';

/* The threaded build starts its thread workers from the script that loaded
 * it, which here is this file, under the name "em-pthread".  Such a worker
 * only needs the aligner: imafft-mt.js starts the thread by itself when it
 * sees that name (Emscripten 4 and later; 3.x had a separate
 * imafft-mt.worker.js for this). */
if (self.name === 'em-pthread') importScripts('imafft-mt.js');
else self.onmessage = function (ev) {
	var job = ev.data;
	var script = 'imafft-' + job.build + '.js';
	try {
		importScripts('runner.js', script);
	} catch (e) {
		self.postMessage({ type: 'error', message: 'Could not load ' + script + ': ' + e.message });
		return;
	}
	var base = new URL('.', self.location.href).href;
	ImafftRunner.run({
		factory: self.createImafft,
		args: job.args,
		files: job.files,
		threads: job.threads,
		onStderr: function (text) { self.postMessage({ type: 'stderr', text: text }); },
		moduleArgs: {
			locateFile: function (p) { return base + p; },
		},
	}).then(function (r) {
		var transfer = [r.stdout.buffer];
		Object.keys(r.files).forEach(function (n) { transfer.push(r.files[n].buffer); });
		self.postMessage({ type: 'done', code: r.code, stdout: r.stdout, files: r.files }, transfer);
	}, function (e) {
		var msg = String(e && e.message || e);
		if (/memory|allocat/i.test(msg)) msg += ' (the browser ran out of memory for this input)';
		self.postMessage({ type: 'error', message: msg });
	});
};
