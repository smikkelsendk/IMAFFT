/* coi.js: cross-origin isolation for static hosts (GitHub Pages and the like).
 *
 * The threaded build needs SharedArrayBuffer, which browsers give only to
 * pages served with the headers
 *     Cross-Origin-Opener-Policy: same-origin
 *     Cross-Origin-Embedder-Policy: require-corp
 * Where the server can send them (tools/serve.py does), this file does
 * nothing.  Elsewhere it installs itself as a service worker that adds them
 * to every response, and reloads the page once.  If that does not work, the
 * page keeps the single-threaded build. */
if (typeof window === 'undefined') {
	self.addEventListener('install', () => self.skipWaiting());
	self.addEventListener('activate', e => e.waitUntil(self.clients.claim()));
	self.addEventListener('fetch', e => {
		const req = e.request;
		if (req.cache === 'only-if-cached' && req.mode !== 'same-origin') return;
		e.respondWith(fetch(req).then(res => {
			if (res.status === 0) return res;   // opaque: leave it alone
			const h = new Headers(res.headers);
			h.set('Cross-Origin-Opener-Policy', 'same-origin');
			h.set('Cross-Origin-Embedder-Policy', 'require-corp');
			h.set('Cross-Origin-Resource-Policy', 'cross-origin');
			return new Response(res.body, { status: res.status, statusText: res.statusText, headers: h });
		}));
	});
} else (() => {
	if (window.crossOriginIsolated || !window.isSecureContext || !('serviceWorker' in navigator)) return;
	const KEY = 'imafft-coi-reloaded';
	if (sessionStorage.getItem(KEY)) return;   // tried once in this tab: stay single-threaded
	navigator.serviceWorker.register(document.currentScript.src).then(() => navigator.serviceWorker.ready).then(() => {
		sessionStorage.setItem(KEY, '1');
		location.reload();
	}).catch(() => {});
})();
