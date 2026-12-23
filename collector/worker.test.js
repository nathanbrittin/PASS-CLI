// Run with `node --test` in this directory.
import assert from 'node:assert/strict';
import { test } from 'node:test';
import { FEATURES, featurePayload, loadPayload } from '../web/js/telemetry.js';
import worker, { countersFor } from './worker.js';

const ORIGIN = 'https://site.example';

/** Records bound statements in place of D1. */
function fakeEnv(overrides = {}) {
  const executed = [];
  const statement = (sql) => ({
    bind: (...args) => ({
      sql,
      args,
      run: async () => executed.push({ sql, args }),
      all: async () => ({ results: [{ field: 'feature', value: 'xic', n: 3 }] }),
    }),
  });
  return {
    executed,
    ALLOWED_ORIGIN: ORIGIN,
    REPORT_TOKEN: 'secret',
    DB: { prepare: statement, batch: async (statements) => executed.push(...statements) },
    ...overrides,
  };
}

const post = (body, origin = ORIGIN) =>
  new Request('https://collector.example/', { method: 'POST', headers: { Origin: origin }, body });

test('client payloads are accepted and reduced to allow-listed words', () => {
  for (const name of FEATURES) assert.deepEqual(countersFor(featurePayload(name)), [['feature', name]]);
  const payload = loadPayload({
    outcome: 'ok', sizeBytes: 84e6, ms1: 0, ms2: 6400, gzip: true, profile: false,
    polarity: 'negative', instrument: 'Orbitrap Exploris 480',
  });
  assert.deepEqual(Object.fromEntries(countersFor(payload)), {
    outcome: 'ok', size: '50-100MB', ms1: '0', ms2: '5001-20000', gzip: 'yes', profile: 'no',
    polarity: 'negative', instrument: 'thermo-exploris',
  });
});

test('unrecognised input never reaches the payload', () => {
  const { load } = loadPayload({ outcome: 'C:/secret.mzML', polarity: 'x', instrument: 'my-lab-machine' });
  assert.equal(load.outcome, 'other');
  assert.equal(load.polarity, 'unknown');
  assert.equal(load.instrument, 'other');
  assert.equal(load.size, 'unknown');
  assert.ok(countersFor(loadPayload()));
});

test('extra keys, unknown values and wrong versions are rejected', () => {
  const load = loadPayload({ outcome: 'ok' });
  const rejected = [
    null,
    [],
    { ...featurePayload('xic'), id: '1' },
    featurePayload('other-feature'),
    { ...featurePayload('xic'), v: 2 },
    { ...load, load: { ...load.load, file: 'a.mzML' } },
    { ...load, load: { ...load.load, size: '84MB' } },
    { v: 1, load: { outcome: 'ok' } },
  ];
  for (const message of rejected) assert.equal(countersFor(message), null, JSON.stringify(message));
});

test('a valid POST increments one counter per field and stores nothing else', async () => {
  const env = fakeEnv();
  const response = await worker.fetch(post(JSON.stringify(featurePayload('mirror'))), env);
  assert.equal(response.status, 204);
  assert.equal(response.headers.get('Access-Control-Allow-Origin'), ORIGIN);
  assert.deepEqual(env.executed.map(({ args }) => args.slice(1)), [['feature', 'mirror']]);
});

test('bad requests are refused without touching the database', async () => {
  const env = fakeEnv();
  const status = async (request, environment = env) => (await worker.fetch(request, environment)).status;
  assert.equal(await status(post('x'.repeat(1025))), 413);
  assert.equal(await status(post('not json')), 400);
  assert.equal(await status(post(JSON.stringify(featurePayload('xic')), 'https://other.example')), 403);
  assert.equal(await status(new Request('https://collector.example/')), 405);
  assert.equal(await status(new Request('https://collector.example/nothing')), 404);
  const limiter = { limit: async () => ({ success: false }) };
  assert.equal(await status(post('{}'), fakeEnv({ LIMITER: limiter })), 429);
  assert.deepEqual(env.executed, []);
});

test('the report needs the bearer token', async () => {
  const get = (authorization) =>
    new Request('https://collector.example/report', { headers: { Authorization: authorization } });
  assert.equal((await worker.fetch(get('Bearer wrong'), fakeEnv())).status, 401);
  assert.equal((await worker.fetch(get('Bearer '), fakeEnv({ REPORT_TOKEN: '' }))).status, 401);
  const response = await worker.fetch(get('Bearer secret'), fakeEnv());
  assert.equal(response.status, 200);
  assert.deepEqual((await response.json()).totals, { feature: { xic: 3 } });
});

test('the daily trigger deletes only old days', async () => {
  const env = fakeEnv({ RETENTION_DAYS: '30' });
  await worker.scheduled({}, env);
  const [{ sql, args }] = env.executed;
  assert.match(sql, /^DELETE FROM counters WHERE day </);
  assert.equal(args[0], new Date(Date.now() - 30 * 86_400_000).toISOString().slice(0, 10));
});
