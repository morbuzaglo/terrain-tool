// Terrain Lab - live share backend (Cloudflare Worker, KV binding SHARES).
//   POST   /api/share            {data}                -> {id, token, ts}   create a shared copy
//   PUT    /api/share/:id        header X-Token, {data} -> {ts}              owner pushes an update
//   GET    /api/share/:id[?since=ts]                    -> {ts, data} | {ts, unchanged:true}
//   GET    /api/share/:id/kml                           -> KML (points, lines, areas) for Google Maps / My Maps
//   DELETE /api/share/:id        header X-Token         -> {ok:true}        stop sharing
// A share id is an unguessable 16-char code; only someone with the id can read it, only the owner token can change it.
const MAX = 300 * 1024;
const CORS = { 'Access-Control-Allow-Origin': '*', 'Access-Control-Allow-Methods': 'GET,POST,PUT,DELETE,OPTIONS', 'Access-Control-Allow-Headers': 'Content-Type,X-Token', 'Access-Control-Max-Age': '86400' };
const json = (o, status = 200) => new Response(JSON.stringify(o), { status, headers: { ...CORS, 'Content-Type': 'application/json; charset=utf-8', 'Cache-Control': 'no-store' } });
const rnd = n => { const a = new Uint8Array(n); crypto.getRandomValues(a); return [...a].map(b => (b % 36).toString(36)).join(''); };
const same = (a, b) => { a = String(a || ''); b = String(b || ''); if (a.length !== b.length) return false; let d = 0; for (let i = 0; i < a.length; i++) d |= a.charCodeAt(i) ^ b.charCodeAt(i); return d === 0; };

function validData(d) { return d && typeof d === 'object' && Array.isArray(d.items) && d.items.length <= 2000; }

const R = 6371008.8;
function dest(c, brg, dist) {
  const p1 = c[1] * Math.PI / 180, l1 = c[0] * Math.PI / 180, b = brg * Math.PI / 180, d = dist / R;
  const p2 = Math.asin(Math.sin(p1) * Math.cos(d) + Math.cos(p1) * Math.sin(d) * Math.cos(b));
  const l2 = l1 + Math.atan2(Math.sin(b) * Math.sin(d) * Math.cos(p1), Math.cos(d) - Math.sin(p1) * Math.sin(p2));
  return [l2 * 180 / Math.PI, p2 * 180 / Math.PI];
}
const xml = s => String(s).replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;');
function toKML(d) {
  const nm = it => it.name || (it.type === 'point' ? it.label : it.type === 'line' ? 'Hill line' : 'Distance');
  const co = p => `${(+p[0]).toFixed(6)},${(+p[1]).toFixed(6)},0`;
  const pm = (name, geom) => `<Placemark><name>${xml(name)}</name>${geom}</Placemark>`;
  const out = [];
  for (const it of d.items || []) {
    if (it.type === 'point' && it.ll) out.push(pm(nm(it), `<Point><coordinates>${co(it.ll)}</coordinates></Point>`));
    else if (it.type === 'measure' && it.pts) out.push(pm(nm(it), `<LineString><tessellate>1</tessellate><coordinates>${it.pts.map(co).join(' ')}</coordinates></LineString>`));
    else if (it.type === 'line' && it.a && it.b) out.push(pm(nm(it), `<LineString><tessellate>1</tessellate><coordinates>${co(it.a)} ${co(it.b)}</coordinates></LineString>`));
  }
  if (d.viewshed && d.viewshed.ll) out.push(pm(d.viewshed.name || 'Line of sight observer', `<Point><coordinates>${co(d.viewshed.ll)}</coordinates></Point>`));
  if (d.roi) {
    const ring = d.roi.type === 'circle' ? Array.from({ length: 97 }, (_, i) => dest(d.roi.c, i * 360 / 96, d.roi.r)) : [...d.roi.pts, d.roi.pts[0]];
    out.push(pm(d.roi.name || 'Focus area', `<Polygon><outerBoundaryIs><LinearRing><coordinates>${ring.map(co).join(' ')}</coordinates></LinearRing></outerBoundaryIs></Polygon>`));
  }
  return `<?xml version="1.0" encoding="UTF-8"?><kml xmlns="http://www.opengis.net/kml/2.2"><Document><name>${xml(d.name || 'Terrain Lab')}</name>${out.join('')}</Document></kml>`;
}

export default {
  async fetch(req, env) {
    const url = new URL(req.url);
    if (req.method === 'OPTIONS') return new Response(null, { status: 204, headers: CORS });
    const m = /^\/api\/share(?:\/([a-z0-9]{16}))?(\/kml)?\/?$/.exec(url.pathname);
    if (!m) return json({ error: 'not found' }, 404);
    const id = m[1], key = id && 's:' + id;
    try {
      if (!id) {
        if (req.method !== 'POST') return json({ error: 'method' }, 405);
        const txt = await req.text(); if (txt.length > MAX) return json({ error: 'too big' }, 413);
        const body = JSON.parse(txt); if (!validData(body.data)) return json({ error: 'bad data' }, 400);
        const nid = rnd(16), token = rnd(32), ts = Date.now();
        await env.SHARES.put('s:' + nid, JSON.stringify({ token, ts, data: body.data }));
        return json({ id: nid, token, ts });
      }
      const rec = JSON.parse(await env.SHARES.get(key) || 'null');
      if (m[2]) {                                                   // KML
        if (req.method !== 'GET' || !rec) return json({ error: 'not found' }, 404);
        return new Response(toKML(rec.data), { headers: { ...CORS, 'Content-Type': 'application/vnd.google-earth.kml+xml; charset=utf-8', 'Cache-Control': 'no-store', 'Content-Disposition': 'inline; filename="terrain-lab.kml"' } });
      }
      if (req.method === 'GET') {
        if (!rec) return json({ error: 'gone' }, 404);
        if (+url.searchParams.get('since') === rec.ts) return json({ ts: rec.ts, unchanged: true });
        return json({ ts: rec.ts, data: rec.data });
      }
      if (!rec) return json({ error: 'gone' }, 404);
      if (!same(req.headers.get('X-Token'), rec.token)) return json({ error: 'forbidden' }, 403);
      if (req.method === 'PUT') {
        const txt = await req.text(); if (txt.length > MAX) return json({ error: 'too big' }, 413);
        const body = JSON.parse(txt); if (!validData(body.data)) return json({ error: 'bad data' }, 400);
        rec.data = body.data; rec.ts = Date.now(); await env.SHARES.put(key, JSON.stringify(rec));
        return json({ ts: rec.ts });
      }
      if (req.method === 'DELETE') { await env.SHARES.delete(key); return json({ ok: true }); }
      return json({ error: 'method' }, 405);
    } catch (e) { return json({ error: 'bad request' }, 400); }
  }
};
