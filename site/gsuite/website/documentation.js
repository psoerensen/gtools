/* Search uses the existing public search index; no external service. */
const browse = document.querySelector('.dp-browse');
if (browse && matchMedia('(max-width: 700px)').matches) browse.open = false;
const input = document.querySelector('#dp-search');
const results = document.querySelector('.dp-search-results');
let indexPromise;
input?.addEventListener('input', async () => {
  const query = input.value.trim().toLowerCase();
  results.replaceChildren();
  if (query.length < 2) { results.hidden = true; return; }
  indexPromise ??= fetch(input.dataset.searchIndex).then(r => { if (!r.ok) throw new Error('Search index unavailable'); return r.json(); });
  try {
    const index = await indexPromise;
    if (input.value.trim().toLowerCase() !== query) return;
    const seen = new Set();
    const matches = index.filter(row => {
      if (!row.href.startsWith('gsuite/') || seen.has(row.href)) return false;
      const hit = `${row.title} ${row.section} ${row.text}`.toLowerCase().includes(query);
      if (hit) seen.add(row.href);
      return hit;
    }).map(row => ({ row, score: (row.title.toLowerCase().includes(query) ? 100 : 0) + (row.section.toLowerCase().includes(query) ? 30 : 0) }))
      .sort((a, b) => b.score - a.score).slice(0, 7).map(hit => hit.row);
    for (const row of matches) {
      const link = document.createElement('a');
      link.href = new URL(row.href, new URL(input.dataset.siteRoot, document.baseURI)).href;
      link.textContent = row.section ? `${row.title} — ${row.section}` : row.title;
      results.append(link);
    }
    if (!matches.length) results.textContent = 'No matching documentation. Try a method or package name.';
    results.hidden = false;
  } catch { results.textContent = 'Search is unavailable. Use the documentation index below.'; results.hidden = false; }
});
input?.addEventListener('keydown', event => { if (event.key === 'Escape') results.hidden = true; });
document.addEventListener('click', event => { if (!event.target.closest('.dp-search')) results.hidden = true; });
