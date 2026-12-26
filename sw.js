/**
 * GeneLocus Service Worker
 * Minimal cache-first offline caching for same-origin static assets.
 * Zero external dependencies or network calls.
 */

const CACHE_NAME = 'genelocus-v3';

const ASSETS = [
  './',
  './index.html',
  './styles.css',
  './js/app.js',
  './src/engine/sequence.js',
  './src/engine/restriction.js',
  './src/engine/variants.js',
  './src/engine/genetics.js',
  './src/engine/presets.js',
  './src/engine/export.js',
];

self.addEventListener('install', (event) => {
  event.waitUntil(
    caches.open(CACHE_NAME).then((cache) => cache.addAll(ASSETS))
  );
  self.skipWaiting();
});

self.addEventListener('activate', (event) => {
  event.waitUntil(
    caches.keys().then((keys) =>
      Promise.all(
        keys
          .filter((key) => key.startsWith('genelocus-') && key !== CACHE_NAME)
          .map((key) => caches.delete(key))
      )
    )
  );
  self.clients.claim();
});

self.addEventListener('fetch', (event) => {
  const { request } = event;
  if (request.method !== 'GET') return;
  const url = new URL(request.url);
  if (url.origin !== self.location.origin) return;

  event.respondWith(
    caches.match(request).then((cached) => {
      if (cached) return cached;
      return fetch(request).then((response) => {
        if (!response || response.status !== 200 || response.type !== 'basic') {
          return response;
        }
        const copy = response.clone();
        caches.open(CACHE_NAME).then((cache) => cache.put(request, copy));
        return response;
      });
    })
  );
});
