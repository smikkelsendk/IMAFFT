/* formats.js: reading sequences and alignments, writing FASTA.
 * An alignment is { names: [...], seqs: [...] } with equal-length rows. */
'use strict';

const Formats = (() => {
	function lines(text) { return text.replace(/\r\n?/g, '\n').split('\n'); }

	function parseFasta(text) {
		const names = [], seqs = [];
		let cur = null;
		for (const l of lines(text)) {
			if (l.startsWith('>')) { names.push(l.slice(1).trim()); cur = []; seqs.push(cur); }
			else if (cur) cur.push(l.replace(/\s+/g, ''));
		}
		return { names, seqs: seqs.map(s => s.join('')) };
	}

	// MAFFT's --clustalout: a header, then blocks of "name  residues" lines,
	// each followed by a conservation line that starts with spaces.
	function parseClustal(text) {
		const names = [], parts = [];
		let row = 0, inBlock = false;
		for (const l of lines(text).slice(1)) {
			if (!l.trim() || /^\s/.test(l)) { if (inBlock) { inBlock = false; row = 0; } continue; }
			inBlock = true;
			const m = /^(.*\S)\s+(\S+)$/.exec(l);
			if (!m) continue;
			if (row >= names.length) { names.push(m[1]); parts.push([]); }
			parts[row++].push(m[2]);
		}
		return { names, seqs: parts.map(p => p.join('')) };
	}

	// --phylipout: "N L", then N lines of a 10-character name and residues in
	// groups, then blocks of residues only.
	function parsePhylip(text) {
		const ls = lines(text).filter(l => l.trim());
		const [n] = ls[0].trim().split(/\s+/).map(Number);
		const names = [], parts = [];
		ls.slice(1).forEach((l, i) => {
			if (i < n) { names.push(l.slice(0, 10).trim()); parts.push([l.slice(10).replace(/\s+/g, '')]); }
			else parts[(i - n) % n].push(l.replace(/\s+/g, ''));
		});
		return { names, seqs: parts.map(p => p.join('')) };
	}

	function parseAlignment(text) {
		const t = text.replace(/^﻿/, '');
		const first = t.trimStart();
		if (first.startsWith('>')) return parseFasta(t);
		if (/^CLUSTAL/i.test(first)) return parseClustal(t);
		if (/^\d+\s+\d+\s*(\n|$)/.test(first)) return parsePhylip(first);
		throw new Error('Not FASTA, CLUSTAL or PHYLIP');
	}

	function toFasta(aln, width = 60) {
		const out = [];
		aln.names.forEach((n, i) => {
			out.push('>' + n);
			const s = aln.seqs[i];
			for (let p = 0; p < s.length; p += width) out.push(s.slice(p, p + width));
		});
		return out.join('\n') + '\n';
	}

	// Quick look at FASTA input: count, lengths, residue type.
	function summarize(text) {
		let n = 0, cur = -1, minL = Infinity, maxL = 0, total = 0, nuc = 0, letters = 0;
		const lens = [];
		let i = 0;
		const len = text.length;
		let header = false, sawText = false;
		while (i < len) {
			let j = text.indexOf('\n', i);
			if (j < 0) j = len;
			const c0 = text.charCodeAt(i);
			if (c0 === 62 /* > */) { n++; lens.push(0); cur = lens.length - 1; header = true; }
			else if (j > i) {
				for (let k = i; k < j; k++) {
					const c = text.charCodeAt(k) | 32;
					if (c >= 97 && c <= 122) {
						if (cur < 0) sawText = true;
						else {
							lens[cur]++;
							letters++;
							if (c === 97 || c === 99 || c === 103 || c === 116 || c === 117 || c === 110) nuc++;
						}
					}
				}
			}
			i = j + 1;
		}
		for (const l of lens) { minL = Math.min(minL, l); maxL = Math.max(maxL, l); total += l; }
		return {
			n, minL: n ? minL : 0, maxL, total,
			type: !letters ? null : nuc / letters > 0.85 ? 'nucleotide' : 'amino acid',
			notFasta: sawText || (!header && text.trim().length > 0),
		};
	}

	return { parseFasta, parseClustal, parsePhylip, parseAlignment, toFasta, summarize };
})();
