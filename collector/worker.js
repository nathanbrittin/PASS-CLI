// Usage-statistics collector (Cloudflare Worker + D1). Stores nothing but daily
// counters: no IP address, user agent, request body or log line is kept.
import { FEATURES, LOAD_FIELDS, PROTOCOL_VERSION } from '../web/js/telemetry.js';

const MAX_BODY_BYTES = 1024;
const DEFAULT_RETENTION_DAYS = 400;
const DAY_PATTERN = /^\d{4}-\d{2}-\d{2}$/;

const UPSERT = 'INSERT INTO counters (day, field, value, n) VALUES (?1, ?2, ?3, 1) '
  + 'ON CONFLICT (day, field, value) DO UPDATE SET n = n + 1';
const REPORT = 'SELECT field, value, SUM(n) AS n FROM counters WHERE day BETWEEN ?1 AND ?2 '
  + 'GROUP BY field, value ORDER BY field, n DESC, value';
const CLEANUP = 'DELETE FROM counters WHERE day < ?1';

const today = () => new Date().toISOString().slice(0, 10);
const daysBefore = (days) => new Date(Date.now() - days * 86_400_000).toISOString().slice(0, 10);

const isObject = (value) => typeof value === 'object' && value !== null && !Array.isArray(value);
const hasExactKeys = (object, keys) =>
  Object.keys(object).length === keys.length && keys.every((key) => Object.hasOwn(object, key));

/** The counters a message increments as [field, value] pairs, or null if it is not exactly allowed. */
export function countersFor(message) {
  if (!isObject(message) || message.v !== PROTOCOL_VERSION) return null;
  if (hasExactKeys(message, ['v', 'feature'])) {
    return FEATURES.includes(message.feature) ? [['feature', message.feature]] : null;
  }
  if (!hasExactKeys(message, ['v', 'load']) || !isObject(message.load)) return null;
  const fields = Object.keys(LOAD_FIELDS);
  if (!hasExactKeys(message.load, fields)) return null;
  if (!fields.every((field) => LOAD_FIELDS[field].includes(message.load[field]))) return null;
  return fields.map((field) => [field, message.load[field]]);
}

/** The body as text, or null once it exceeds the cap (without buffering the rest). */
async function readCapped(request) {
  if (!request.body) return '';
  const bytes = new Uint8Array(MAX_BODY_BYTES);
  let length = 0;
  for await (const chunk of request.body) {
    if (length + chunk.byteLength > MAX_BODY_BYTES) return null;
    bytes.set(chunk, length);
    length += chunk.byteLength;
  }
  return new TextDecoder().decode(bytes.subarray(0, length));
}

/** The address is only a key in Cloudflare's in-memory limiter; it is never written anywhere. */
async function limited(request, env) {
  if (!env.LIMITER) return false;
  const { success } = await env.LIMITER.limit({ key: request.headers.get('CF-Connecting-IP') ?? 'unknown' });
  return !success;
}

async function collect(request, env) {
  const origin = request.headers.get('Origin');
  if (!env.ALLOWED_ORIGIN || origin !== env.ALLOWED_ORIGIN) return new Response(null, { status: 403 });
  const headers = { 'Access-Control-Allow-Origin': origin };
  const reply = (status) => new Response(null, { status, headers });

  const body = await readCapped(request);
  if (body === null) return reply(413);
  let message;
  try {
    message = JSON.parse(body);
  } catch {
    return reply(400);
  }
  const counters = countersFor(message);
  if (!counters) return reply(400);
  const day = today();
  const upsert = env.DB.prepare(UPSERT);
  await env.DB.batch(counters.map(([field, value]) => upsert.bind(day, field, value)));
  return reply(204);
}

/** Compares digests so that the time taken says nothing about the token. */
async function authorised(request, token) {
  if (!token) return false;
  const digest = async (text) => new Uint8Array(await crypto.subtle.digest('SHA-256', new TextEncoder().encode(text)));
  const [given, expected] = await Promise.all(
    [request.headers.get('Authorization') ?? '', `Bearer ${token}`].map(digest),
  );
  return expected.reduce((difference, byte, i) => difference | (byte ^ given[i]), 0) === 0;
}

async function report(request, url, env) {
  if (!(await authorised(request, env.REPORT_TOKEN))) return new Response(null, { status: 401 });
  const from = url.searchParams.get('from') ?? daysBefore(29);
  const to = url.searchParams.get('to') ?? today();
  if (!DAY_PATTERN.test(from) || !DAY_PATTERN.test(to)) {
    return new Response('from and to must be YYYY-MM-DD', { status: 400 });
  }
  const { results } = await env.DB.prepare(REPORT).bind(from, to).all();
  const totals = {};
  for (const { field, value, n } of results) (totals[field] ??= {})[value] = n;
  return Response.json({ from, to, totals }, { headers: { 'Cache-Control': 'no-store' } });
}

export default {
  async fetch(request, env) {
    const url = new URL(request.url);
    const isReport = url.pathname === '/report';
    if (!isReport && url.pathname !== '/') return new Response(null, { status: 404 });
    const method = isReport ? 'GET' : 'POST';
    if (request.method !== method) return new Response(null, { status: 405, headers: { Allow: method } });
    if (await limited(request, env)) return new Response(null, { status: 429 });
    return isReport ? report(request, url, env) : collect(request, env);
  },

  /** Daily cron trigger: drops counters older than the retention period. */
  async scheduled(_controller, env) {
    const days = Number(env.RETENTION_DAYS) > 0 ? Number(env.RETENTION_DAYS) : DEFAULT_RETENTION_DAYS;
    await env.DB.prepare(CLEANUP).bind(daysBefore(days)).run();
  },
};
