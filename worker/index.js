// DNAtelier's daily ping counter (see README.md and PRIVACY.md).
// One POST {"v": "0.9.12"} adds 1 to the row of today and that version. Nothing else is read or kept: no IP address, no ID, no header.
const VERSION = /^\d{1,3}\.\d{1,3}\.\d{1,3}$/;
const MAX_BODY = 100;   // characters (a real ping is about 15); the Content-Length header is checked first so a big body is never read

const reply = (status, headers) => new Response(null, { status, headers });

export default {
  async fetch(request, env) {
    if (request.method !== "POST") return reply(405, { Allow: "POST" });
    if (Number(request.headers.get("content-length")) > MAX_BODY) return reply(413);
    const body = await request.text();
    if (body.length > MAX_BODY) return reply(413);
    let version;
    try { version = JSON.parse(body).v; } catch { return reply(400); }
    if (typeof version !== "string" || !VERSION.test(version)) return reply(400);
    const day = new Date().toISOString().slice(0, 10);   // UTC
    await env.DB.prepare(
      "INSERT INTO pings (day, version, n) VALUES (?, ?, 1) ON CONFLICT (day, version) DO UPDATE SET n = n + 1"
    ).bind(day, version).run();
    return reply(204);
  },
};
