/* viewer.js: alignment viewer on canvases.
 *
 * Only the visible cells are drawn, so the size of the alignment does not
 * matter.  A transparent scrolling layer over the residue canvas gives the
 * scroll bars and the mouse position; the names, ruler and consensus
 * canvases follow its scroll position. */
'use strict';

const AlignmentViewer = (() => {
	// Colour schemes: residue (upper case) -> background colour.
	const group = (spec) => {
		const m = {};
		for (const [letters, col] of spec) for (const c of letters) m[c] = col;
		return m;
	};
	const SCHEMES = {
		// residue classes as in ClustalX (without its conservation rules)
		clustal: group([
			['AILMFWV', '#80a0f0'], ['KR', '#f01505'], ['ED', '#c048c0'], ['NQST', '#15c015'],
			['C', '#f08080'], ['G', '#f09048'], ['P', '#c0c000'], ['HY', '#15a4a4'],
		]),
		nucleotide: group([['A', '#64c864'], ['C', '#6496ff'], ['G', '#ffb340'], ['TU', '#ff6464']]),
		// Kyte-Doolittle, red (hydrophobic) to blue (hydrophilic)
		hydrophobicity: (() => {
			const kd = { I: 4.5, V: 4.2, L: 3.8, F: 2.8, C: 2.5, M: 1.9, A: 1.8, G: -0.4, T: -0.7, S: -0.8, W: -0.9, Y: -1.3, P: -1.6, H: -3.2, E: -3.5, Q: -3.5, D: -3.5, N: -3.5, K: -3.9, R: -4.5 };
			const m = {};
			for (const [c, v] of Object.entries(kd)) {
				const t = (v + 4.5) / 9;
				m[c] = `rgb(${Math.round(80 + 175 * t)},${Math.round(110 + 40 * (1 - Math.abs(t - 0.5) * 2))},${Math.round(255 - 175 * t)})`;
			}
			return m;
		})(),
	};
	const IDENTITY = ['#3a5a9e', '#7a94c8', '#b8c8e6'];   // >80%, >60%, >40% of the column
	const ZOOM = [[1, 2], [2, 3], [3, 5], [5, 8], [7, 12], [9, 15], [10, 17], [12, 20], [14, 23]];
	const LETTERS_FROM = 4;   // zoom index from which letters are drawn

	const isGap = c => c === 45 || c === 46 || c === 126 || c === 42;   // - . ~ *

	function hexToRgb(c) {
		if (c.startsWith('#')) return [parseInt(c.slice(1, 3), 16), parseInt(c.slice(3, 5), 16), parseInt(c.slice(5, 7), 16)];
		return c.match(/\d+/g).map(Number);
	}

	// white letters on backgrounds darker than this (relative luminance)
	const darkCache = new Map();
	function isDark(c) {
		let d = darkCache.get(c);
		if (d === undefined) {
			const [r, g, b] = hexToRgb(c).map(v => { v /= 255; return v <= 0.03928 ? v / 12.92 : ((v + 0.055) / 1.055) ** 2.4; });
			d = 0.2126 * r + 0.7152 * g + 0.0722 * b < 0.18;
			darkCache.set(c, d);
		}
		return d;
	}

	class Viewer {
		constructor(root, opts = {}) {
			this.root = root;
			this.onHover = opts.onHover || (() => {});
			root.classList.add('av');
			root.innerHTML = `
				<div class="av-corner"><span class="av-count"></span></div>
				<canvas class="av-ruler"></canvas>
				<canvas class="av-names"></canvas>
				<div class="av-main"><canvas class="av-seq"></canvas><div class="av-scroll" tabindex="0"><div class="av-sizer"></div></div></div>
				<div class="av-cons-label">Consensus</div>
				<canvas class="av-cons"></canvas>
				<div class="av-tip" hidden></div>`;
			const q = s => root.querySelector(s);
			this.cv = { ruler: q('.av-ruler'), names: q('.av-names'), seq: q('.av-seq'), cons: q('.av-cons') };
			this.scroll = q('.av-scroll');
			this.sizer = q('.av-sizer');
			this.tip = q('.av-tip');
			this.count = q('.av-count');
			this.zoom = 6;
			this.scheme = 'auto';
			this.selected = new Set();
			this.hover = null;
			this.aln = null;
			this.pending = false;

			this.scroll.addEventListener('scroll', () => this.draw());
			for (const el of [this.cv.names, this.cv.ruler, this.cv.cons]) {
				el.addEventListener('wheel', e => {
					e.preventDefault();
					this.scroll.scrollTop += e.deltaY;
					this.scroll.scrollLeft += e.deltaX || (el === this.cv.names ? 0 : e.deltaY);
				}, { passive: false });
			}
			this.scroll.addEventListener('mousemove', e => this.mouse(e));
			this.scroll.addEventListener('mouseleave', () => { this.hover = null; this.tip.hidden = true; this.draw(); });
			this.cv.names.addEventListener('click', e => {
				const r = this.rowAt(e.offsetY);
				if (r < 0) return;
				this.selected.has(r) ? this.selected.delete(r) : this.selected.add(r);
				this.draw();
			});
			this.scroll.addEventListener('keydown', e => {
				if (e.key === '+' || e.key === '=') { this.setZoom(this.zoom + 1); e.preventDefault(); }
				else if (e.key === '-') { this.setZoom(this.zoom - 1); e.preventDefault(); }
			});
			new ResizeObserver(() => this.layout()).observe(root);
		}

		get cw() { return ZOOM[this.zoom][0]; }
		get ch() { return ZOOM[this.zoom][1]; }

		setAlignment(aln, type) {
			this.aln = aln;
			this.type = type;
			this.selected.clear();
			this.width = aln.seqs.reduce((m, s) => Math.max(m, s.length), 0);
			this.rows = aln.seqs.map(s => {
				// upper case letters; keep non-letters (gaps) as they are
				const b = new Uint8Array(this.width).fill(45);
				for (let i = 0; i < s.length; i++) { const c = s.charCodeAt(i); b[i] = c >= 97 && c <= 122 ? c - 32 : c; }
				return b;
			});
			this.computeConsensus();
			this.count.textContent = `${aln.names.length} × ${this.width}`;
			this.scroll.scrollTop = 0;
			this.scroll.scrollLeft = 0;
			this.layout();
		}

		computeConsensus() {
			const L = this.width, N = this.rows.length;
			this.consChar = new Uint8Array(L);
			this.consFreq = new Float32Array(L);
			const counts = new Uint32Array(L * 32);
			for (const row of this.rows) {
				for (let i = 0; i < L; i++) {
					const c = row[i];
					if (c >= 65 && c <= 90) counts[i * 32 + c - 65]++;
				}
			}
			for (let i = 0; i < L; i++) {
				let best = 0, bc = 45;
				for (let k = 0; k < 26; k++) if (counts[i * 32 + k] > best) { best = counts[i * 32 + k]; bc = 65 + k; }
				this.consChar[i] = bc;
				this.consFreq[i] = N ? best / N : 0;
			}
		}

		setScheme(s) { this.scheme = s; this.draw(); }

		setZoom(z, anchor) {
			z = Math.max(0, Math.min(ZOOM.length - 1, z));
			if (z === this.zoom || !this.aln) { this.zoom = z; return; }
			const vw = this.scroll.clientWidth, vh = this.scroll.clientHeight;
			const col = (this.scroll.scrollLeft + vw / 2) / this.cw, row = (this.scroll.scrollTop + vh / 2) / this.ch;
			this.zoom = z;
			this.layout();
			this.scroll.scrollLeft = col * this.cw - vw / 2;
			this.scroll.scrollTop = row * this.ch - vh / 2;
		}

		goToColumn(c) {
			if (!this.aln) return;
			c = Math.max(1, Math.min(this.width, c | 0));
			this.scroll.scrollLeft = (c - 1) * this.cw - this.scroll.clientWidth / 2;
			this.flash = c - 1;
			this.draw();
			setTimeout(() => { this.flash = null; this.draw(); }, 1200);
		}

		colorMap() {
			let s = this.scheme;
			if (s === 'auto') s = this.type === 'nucleotide' ? 'nucleotide' : 'clustal';
			return s;
		}

		layout() {
			if (!this.aln) return;
			const ctx = this.cv.names.getContext('2d');
			ctx.font = '12px ' + getComputedStyle(this.root).getPropertyValue('--av-font');
			let w = 60;
			for (let i = 0; i < Math.min(this.aln.names.length, 5000); i++) w = Math.max(w, ctx.measureText(this.aln.names[i]).width);
			this.root.style.setProperty('--av-names-w', Math.min(Math.ceil(w) + 18, 280) + 'px');
			this.sizer.style.width = this.width * this.cw + 'px';
			this.sizer.style.height = this.rows.length * this.ch + 'px';
			this.draw();
		}

		fit(canvas) {
			const dpr = window.devicePixelRatio || 1;
			const r = canvas.getBoundingClientRect();
			const w = Math.max(1, Math.round(r.width * dpr)), h = Math.max(1, Math.round(r.height * dpr));
			if (canvas.width !== w || canvas.height !== h) { canvas.width = w; canvas.height = h; }
			const ctx = canvas.getContext('2d');
			ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
			return [ctx, r.width, r.height];
		}

		draw() {
			if (this.pending) return;
			this.pending = true;
			requestAnimationFrame(() => {
				this.pending = false;
				if (!this.aln) return;
				this.drawSeq();
				this.drawNames();
				this.drawRuler();
				this.drawCons();
			});
		}

		visible() {
			const cw = this.cw, ch = this.ch, sl = this.scroll.scrollLeft, st = this.scroll.scrollTop;
			const w = this.scroll.clientWidth, h = this.scroll.clientHeight;
			return {
				c0: Math.floor(sl / cw), c1: Math.min(this.width, Math.ceil((sl + w) / cw)),
				r0: Math.floor(st / ch), r1: Math.min(this.rows.length, Math.ceil((st + h) / ch)),
				x0: -(sl % cw), y0: -(st % ch), w, h,
			};
		}

		cellColor(c, col, cmap) {
			if (isGap(c) || c < 65 || c > 90) return null;
			if (cmap === 'identity') {
				if (c !== this.consChar[col]) return null;
				const f = this.consFreq[col];
				return f > 0.8 ? IDENTITY[0] : f > 0.6 ? IDENTITY[1] : f > 0.4 ? IDENTITY[2] : null;
			}
			if (cmap === 'none') return null;
			return SCHEMES[cmap][String.fromCharCode(c)] || null;
		}

		drawSeq() {
			const [ctx, W, H] = this.fit(this.cv.seq);
			const cs = getComputedStyle(this.root);
			ctx.fillStyle = cs.getPropertyValue('--av-bg');
			ctx.fillRect(0, 0, W, H);
			const v = this.visible(), cw = this.cw, ch = this.ch, cmap = this.colorMap();
			const fg = cs.getPropertyValue('--av-fg'), gapFg = cs.getPropertyValue('--av-gap');

			if (this.zoom < LETTERS_FROM) {
				// overview: one pixel block per cell straight into an image
				const dpr = window.devicePixelRatio || 1;
				const pw = this.cv.seq.width, ph = this.cv.seq.height;
				const img = ctx.createImageData(pw, ph);
				const d = img.data, bg = hexToRgb(cs.getPropertyValue('--av-bg').trim() || '#ffffff');
				const gapC = hexToRgb(cs.getPropertyValue('--av-gapcell').trim() || '#e8e8e8');
				const cache = new Map();
				const sl = this.scroll.scrollLeft, st = this.scroll.scrollTop;
				const colOf = new Int32Array(pw);
				for (let x = 0; x < pw; x++) colOf[x] = Math.floor((sl + x / dpr) / cw);
				for (let y = 0; y < ph; y++) {
					const r = Math.floor((st + y / dpr) / ch);
					const row = this.rows[r];
					for (let x = 0; x < pw; x++) {
						const col = colOf[x], o = (y * pw + x) * 4;
						let rgb = bg;
						if (row && col < this.width) {
							const c = row[col];
							if (isGap(c)) rgb = gapC;
							else {
								const key = cmap === 'identity' ? c * 100000 + col : c;
								let v2 = cache.get(key);
								if (v2 === undefined) {
									const k = this.cellColor(c, col, cmap);
									v2 = k ? hexToRgb(k) : [150, 150, 150];
									if (cmap !== 'identity') cache.set(key, v2);
								}
								rgb = v2;
							}
						}
						d[o] = rgb[0]; d[o + 1] = rgb[1]; d[o + 2] = rgb[2]; d[o + 3] = 255;
					}
				}
				ctx.setTransform(1, 0, 0, 1, 0, 0);
				ctx.putImageData(img, 0, 0);
				ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
			} else {
				ctx.font = `${Math.round(ch * 0.72)}px ` + cs.getPropertyValue('--av-font');
				ctx.textAlign = 'center';
				ctx.textBaseline = 'middle';
				const cols = new Array(v.c1 - v.c0);
				for (let r = v.r0; r < v.r1; r++) {
					const row = this.rows[r], y = v.y0 + (r - v.r0) * ch;
					for (let c = v.c0; c < v.c1; c++) {
						const x = v.x0 + (c - v.c0) * cw, code = row[c];
						const col = cols[c - v.c0] = this.cellColor(code, c, cmap);
						if (col) { ctx.fillStyle = col; ctx.fillRect(x, y, cw, ch); }
					}
					for (let c = v.c0; c < v.c1; c++) {
						const x = v.x0 + (c - v.c0) * cw, code = row[c], col = cols[c - v.c0];
						ctx.fillStyle = isGap(code) ? gapFg : col && isDark(col) ? '#ffffff' : fg;
						ctx.fillText(String.fromCharCode(code), x + cw / 2, y + ch / 2 + 0.5);
					}
				}
			}
			// selected rows, hovered cell, flashed column
			ctx.lineWidth = 1;
			for (const r of this.selected) {
				if (r < v.r0 || r >= v.r1) continue;
				const y = v.y0 + (r - v.r0) * ch;
				ctx.strokeStyle = cs.getPropertyValue('--av-accent');
				ctx.strokeRect(0.5, y + 0.5, W - 1, ch - 1);
			}
			if (this.flash != null && this.flash >= v.c0 && this.flash < v.c1) {
				ctx.fillStyle = 'rgba(255,200,0,0.35)';
				ctx.fillRect(v.x0 + (this.flash - v.c0) * cw, 0, cw, H);
			}
			if (this.hover) {
				const { r, c } = this.hover;
				ctx.fillStyle = 'rgba(0,0,0,0.06)';
				ctx.fillRect(v.x0 + (c - v.c0) * cw, 0, cw, H);
				ctx.strokeStyle = cs.getPropertyValue('--av-accent');
				ctx.strokeRect(v.x0 + (c - v.c0) * cw + 0.5, v.y0 + (r - v.r0) * ch + 0.5, cw - 1, ch - 1);
			}
		}

		drawNames() {
			const [ctx, W, H] = this.fit(this.cv.names);
			const cs = getComputedStyle(this.root), v = this.visible(), ch = this.ch;
			ctx.fillStyle = cs.getPropertyValue('--av-panel');
			ctx.fillRect(0, 0, W, H);
			if (ch < 8) {
				// too small for text: shade selected and hovered rows only
				for (const r of this.selected) if (r >= v.r0 && r < v.r1) { ctx.fillStyle = cs.getPropertyValue('--av-accent'); ctx.fillRect(0, v.y0 + (r - v.r0) * ch, W, ch); }
				return;
			}
			ctx.font = `${Math.min(12, Math.round(ch * 0.75))}px ` + cs.getPropertyValue('--av-font');
			ctx.textBaseline = 'middle';
			for (let r = v.r0; r < v.r1; r++) {
				const y = v.y0 + (r - v.r0) * ch;
				const sel = this.selected.has(r), hov = this.hover && this.hover.r === r;
				if (sel || hov) { ctx.fillStyle = sel ? cs.getPropertyValue('--av-accent-soft') : 'rgba(0,0,0,0.06)'; ctx.fillRect(0, y, W, ch); }
				ctx.fillStyle = cs.getPropertyValue('--av-fg');
				ctx.save();
				ctx.beginPath(); ctx.rect(0, y, W - 6, ch); ctx.clip();
				ctx.fillText(this.aln.names[r], 6, y + ch / 2 + 0.5);
				ctx.restore();
			}
		}

		drawRuler() {
			const [ctx, W, H] = this.fit(this.cv.ruler);
			const cs = getComputedStyle(this.root), v = this.visible(), cw = this.cw;
			ctx.fillStyle = cs.getPropertyValue('--av-panel');
			ctx.fillRect(0, 0, W, H);
			ctx.strokeStyle = ctx.fillStyle = cs.getPropertyValue('--av-muted');
			ctx.font = '10px ' + cs.getPropertyValue('--av-font');
			ctx.textAlign = 'center';
			ctx.textBaseline = 'top';
			let step = 1;
			for (const s of [1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000, 10000]) { step = s; if (s * cw >= 46) break; }
			const minor = step >= 10 ? step / (step % 50 === 0 || step === 10 ? 5 : 4) : 0;
			ctx.beginPath();
			for (let c = Math.max(0, v.c0 - 1); c < v.c1 + 1; c++) {
				const n = c + 1, x = v.x0 + (c - v.c0) * cw + cw / 2;
				if (n % step === 0 || (n === 1 && cw >= 5)) {
					ctx.moveTo(Math.round(x) + 0.5, H - 7); ctx.lineTo(Math.round(x) + 0.5, H);
					ctx.fillText(String(n), x, 3);
				} else if (minor && n % minor === 0) {
					ctx.moveTo(Math.round(x) + 0.5, H - 3); ctx.lineTo(Math.round(x) + 0.5, H);
				}
			}
			ctx.stroke();
		}

		drawCons() {
			const [ctx, W, H] = this.fit(this.cv.cons);
			const cs = getComputedStyle(this.root), v = this.visible(), cw = this.cw;
			ctx.fillStyle = cs.getPropertyValue('--av-panel');
			ctx.fillRect(0, 0, W, H);
			const letters = cw >= 7, barTop = letters ? 14 : 2, barH = H - barTop - 2;
			ctx.font = `${Math.min(12, Math.round(cw * 1.1))}px ` + cs.getPropertyValue('--av-font');
			ctx.textAlign = 'center';
			ctx.textBaseline = 'top';
			for (let c = v.c0; c < v.c1; c++) {
				const x = v.x0 + (c - v.c0) * cw, f = this.consFreq[c];
				const h = Math.max(f > 0 ? 1 : 0, f * barH);
				ctx.fillStyle = f > 0.8 ? IDENTITY[0] : f > 0.6 ? IDENTITY[1] : f > 0.4 ? IDENTITY[2] : '#cfd6e3';
				ctx.fillRect(x + (cw > 3 ? 0.5 : 0), barTop + barH - h, Math.max(1, cw - (cw > 3 ? 1 : 0)), h);
				if (letters) {
					ctx.fillStyle = cs.getPropertyValue(f > 0.5 ? '--av-fg' : '--av-muted');
					const ch = String.fromCharCode(this.consChar[c]);
					ctx.fillText(f > 0.5 ? ch : ch.toLowerCase(), x + cw / 2, 1);
				}
			}
		}

		rowAt(y) {
			const r = Math.floor((this.scroll.scrollTop + y) / this.ch);
			return r >= 0 && r < this.rows.length ? r : -1;
		}

		mouse(e) {
			if (!this.aln) return;
			const rect = this.scroll.getBoundingClientRect();
			const x = e.clientX - rect.left, y = e.clientY - rect.top;
			if (x >= this.scroll.clientWidth || y >= this.scroll.clientHeight) { this.tip.hidden = true; return; }
			const c = Math.floor((this.scroll.scrollLeft + x) / this.cw), r = this.rowAt(y);
			if (r < 0 || c >= this.width) { this.hover = null; this.tip.hidden = true; this.draw(); return; }
			if (!this.hover || this.hover.r !== r || this.hover.c !== c) { this.hover = { r, c }; this.draw(); }
			const row = this.rows[r], code = row[c];
			let pos = 0;
			for (let i = 0; i <= c; i++) if (!isGap(row[i])) pos++;
			const res = isGap(code) ? 'gap' : `${String.fromCharCode(code)} ${pos}`;
			this.tip.innerHTML = '';
			const b = document.createElement('b');
			b.textContent = this.aln.names[r];
			this.tip.append(b, document.createElement('br'), `column ${c + 1} · ${res} · ${Math.round(this.consFreq[c] * 100)}% ${String.fromCharCode(this.consChar[c])}`);
			this.tip.hidden = false;
			const box = this.root.getBoundingClientRect();
			let tx = e.clientX - box.left + 14, ty = e.clientY - box.top + 16;
			if (tx + this.tip.offsetWidth > box.width - 4) tx = e.clientX - box.left - this.tip.offsetWidth - 10;
			if (ty + this.tip.offsetHeight > box.height - 4) ty = e.clientY - box.top - this.tip.offsetHeight - 10;
			this.tip.style.transform = `translate(${tx}px, ${ty}px)`;
			this.onHover({ row: r, col: c });
		}
	}

	return { Viewer, ZOOM };
})();
