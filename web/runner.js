/* runner.js: one IMAFFT run in a fresh WebAssembly instance.
 *
 * Shared by the page's worker (worker.js) and the node tests.  Every run
 * gets its own instance, so no state is carried from one run to the next.
 * The input files are written to /work (the working directory); stdout is
 * captured byte for byte; files the run writes (the .tree of --treeout,
 * the .map of --mapout) are returned too. */
(function (root) {
	'use strict';

	function growable() {
		var buf = new Uint8Array(1 << 16), n = 0;
		return {
			push: function (c) {
				if (n === buf.length) { var b = new Uint8Array(buf.length * 2); b.set(buf); buf = b; }
				buf[n++] = c;
			},
			bytes: function () { return buf.slice(0, n); },
		};
	}

	/* opts:
	 *   factory     createImafft (from imafft-st.js or imafft-mt.js)
	 *   args        argument list, without the program name
	 *   files       { name: string | Uint8Array }, written to /work/name
	 *   threads     size of the thread pool (threaded build only)
	 *   onStderr    function (text): stderr as it comes, in chunks
	 *   moduleArgs  extra Module settings (locateFile, mainScriptUrlOrBlob, ...)
	 * resolves to { code, stdout: Uint8Array, files: { name: Uint8Array } } */
	function run(opts) {
		var out = growable();
		var errBuf = [], errFlushTimer = null;
		var onStderr = opts.onStderr || function () {};
		function flushErr() {
			errFlushTimer = null;
			if (!errBuf.length) return;
			var s = String.fromCharCode.apply(null, errBuf);
			errBuf = [];
			onStderr(s);
		}
		function errByte(c) {
			if (c === null) return;
			errBuf.push(c);
			if (c === 10 || c === 13 || errBuf.length > 4096) flushErr();
		}

		var inputs = {};
		var exited, exitPromise = new Promise(function (resolve) { exited = resolve; });
		var Module = Object.assign({
			noInitialRun: true,
			imafftThreads: opts.threads || 1,
			print: function () {},
			printErr: function () {},
			onExit: function (code) { exited(code); },
			preRun: [function (M) {
				M.FS.init(function () { return null; }, function (c) { if (c !== null) out.push(c); }, errByte);
			}],
		}, opts.moduleArgs || {});

		return opts.factory(Module).then(function (M) {
			var FS = M.FS;
			FS.mkdir('/work');
			FS.chdir('/work');
			Object.keys(opts.files || {}).forEach(function (name) {
				var parts = name.split('/');
				for (var i = 1; i < parts.length; i++) {
					var dir = '/work/' + parts.slice(0, i).join('/');
					try { FS.mkdir(dir); } catch (e) { /* exists */ }
				}
				FS.writeFile('/work/' + name, opts.files[name]);
				inputs[name] = true;
			});

			// The single-threaded build runs main() inside callMain and calls
			// onExit before it returns.  The threaded build runs main() on a
			// thread of its own (PROXY_TO_PTHREAD): callMain returns at once
			// and onExit comes later.
			var aborted = new Promise(function (_, reject) {
				M.onAbort = function (what) { reject(new Error('aborted: ' + what)); };
			});
			try {
				M.callMain(opts.args.slice());
			} catch (e) {
				if (e && typeof e.status === 'number') exited(e.status);
				else if (e !== 'unwind') { flushErr(); throw e; }
			}
			return Promise.race([exitPromise, aborted]).then(function (code) { return finish(M, code); });
		});

		function finish(M, code) {
			var FS = M.FS;
			flushErr();

			var files = {};
			(function walk(dir, rel) {
				FS.readdir(dir).forEach(function (n) {
					if (n === '.' || n === '..') return;
					var p = dir + '/' + n, r = rel ? rel + '/' + n : n;
					if (FS.isDir(FS.stat(p).mode)) walk(p, r);
					else if (!inputs[r]) files[r] = FS.readFile(p);
				});
			})('/work', '');
			return { code: code, stdout: out.bytes(), files: files };
		}
	}

	var api = { run: run };
	if (typeof module !== 'undefined' && module.exports) module.exports = api;
	else root.ImafftRunner = api;
})(typeof self !== 'undefined' ? self : globalThis);
