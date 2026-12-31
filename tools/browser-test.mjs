// Run the built website in a real browser and fail on any error.
//
//   bash web/build.sh && node tools/browser-test.mjs
//
// Needs Node 22 or later, Python and Chrome or Edge (set CHROME to choose one).
// No packages: the browser is driven through its DevTools protocol.
import { spawn } from 'node:child_process';
import { existsSync, mkdtempSync, readFileSync, rmSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join, resolve } from 'node:path';

const PORT = 8137;
const TIMEOUT_MS = 90_000;
const root = resolve(import.meta.dirname, '..');
const temporary = mkdtempSync(join(tmpdir(), 'pass-browser-'));

const chrome = [
  process.env.CHROME,
  '/usr/bin/google-chrome',
  '/usr/bin/chromium',
  '/Applications/Google Chrome.app/Contents/MacOS/Google Chrome',
  'C:/Program Files/Google/Chrome/Application/chrome.exe',
  'C:/Program Files (x86)/Microsoft/Edge/Application/msedge.exe',
].find((path) => path && existsSync(path));
if (!chrome) throw new Error('no Chrome or Edge found; set CHROME to its path');

const sleep = (ms) => new Promise((done) => setTimeout(done, ms));

/** Poll `probe` until it returns something truthy. */
async function until(what, probe) {
  for (const end = Date.now() + TIMEOUT_MS; Date.now() < end; await sleep(100)) {
    const value = await probe();
    if (value) return value;
  }
  throw new Error(`timed out waiting for ${what}`);
}

const python = process.env.PYTHON ?? (process.platform === 'win32' ? 'python' : 'python3');
const server = spawn(python, [join(root, 'tools/serve.py'), String(PORT)], { stdio: 'ignore' });
const browser = spawn(chrome, [
  '--headless=new', '--remote-debugging-port=0', `--user-data-dir=${join(temporary, 'profile')}`,
  '--no-first-run', '--no-sandbox', '--window-size=1365,900', 'about:blank',
], { stdio: 'ignore' });

const errors = [];
let socket;
let lastId = 0;
const pending = new Map();

function send(method, params = {}, sessionId) {
  const id = ++lastId;
  socket.send(JSON.stringify({ id, method, params, sessionId }));
  return new Promise((done, fail) => pending.set(id, { done, fail }));
}

function onMessage({ data }) {
  const { id, result, error, method, params } = JSON.parse(data);
  if (id !== undefined) {
    const call = pending.get(id);
    pending.delete(id);
    if (error) call?.fail(new Error(error.message));
    else call?.done(result);
  } else if (method === 'Runtime.exceptionThrown') {
    const { exception, text } = params.exceptionDetails;
    errors.push(exception?.description ?? text);
  } else if (method === 'Runtime.consoleAPICalled' && params.type === 'error') {
    errors.push(params.args.map((a) => a.value ?? a.description).join(' '));
  } else if (method === 'Log.entryAdded' && params.entry.level === 'error'
      // The preloaded libraries are only built for the published site.
      && !params.entry.url?.includes('/libraries/built/')) {
    errors.push(`${params.entry.text} ${params.entry.url ?? ''}`);
  } else if (method === 'Target.attachedToTarget') {
    // Workers report their errors in their own sessions.
    send('Runtime.enable', {}, params.sessionId).catch(() => {});
    send('Runtime.runIfWaitingForDebugger', {}, params.sessionId).catch(() => {});
  }
}

let page;
/** Run an expression in the page. */
async function evaluate(expression) {
  const { result, exceptionDetails } = await send('Runtime.evaluate', { expression, returnByValue: true }, page);
  if (exceptionDetails) throw new Error(exceptionDetails.exception?.description ?? exceptionDetails.text);
  return result.value;
}

const visible = (selector) => `(() => { const e = document.querySelector('${selector}'); return !!e && e.getClientRects().length > 0; })()`;
const waitVisible = (selector) => until(selector, () => evaluate(visible(selector)));

async function click(selector) {
  await until(`an enabled ${selector}`, () => evaluate(`(() => { const e = document.querySelector('${selector}'); return !!e && !e.disabled; })()`));
  await evaluate(`document.querySelector('${selector}').click()`);
}

async function open() {
  await send('Page.navigate', { url: `http://127.0.0.1:${PORT}/` }, page);
  try {
    await until('the page', () => evaluate(`document.readyState === 'complete' && !document.querySelector('#example')?.disabled`));
  } catch (error) {
    throw new Error([error.message, ...errors].join('\n  '));
  }
}

/** Fail if the page shows an error or reported one. */
async function check(step) {
  const shown = await evaluate(`document.querySelector('#error').hidden ? '' : document.querySelector('#error-text').textContent`);
  if (shown) errors.push(shown);
  if (errors.length) throw new Error(`${step}:\n  ${errors.join('\n  ')}`);
  console.log(`ok  ${step}`);
}

/** Wait until a run is shown and its automatic comparison is drawn. */
async function compared() {
  await until('the comparison or an error', () => evaluate(`
    !document.querySelector('#error').hidden
    || (!document.querySelector('#run-chip').hidden && ${visible('#compare-tab-heatmap')}
      && !document.body.innerText.includes('Scoring spectrum pairs'))`));
}

async function openFile(path) {
  await open();
  const { root: document } = await send('DOM.getDocument', {}, page);
  const { nodeId } = await send('DOM.querySelector', { nodeId: document.nodeId, selector: '#file' }, page);
  await send('DOM.setFileInputFiles', { nodeId, files: [path] }, page);
  await click('#load');
}

async function main() {
  await until('the server', () => fetch(`http://127.0.0.1:${PORT}/`).then((r) => r.ok, () => false));
  const portFile = join(temporary, 'profile', 'DevToolsActivePort');
  const [port, path] = await until('the browser', () => existsSync(portFile)
    && readFileSync(portFile, 'utf8').trim().split('\n').length === 2 && readFileSync(portFile, 'utf8').trim().split('\n'));
  socket = new WebSocket(`ws://127.0.0.1:${port}${path}`);
  await new Promise((done, fail) => {
    socket.onopen = done;
    socket.onerror = () => fail(new Error('cannot reach the browser'));
  });
  socket.onmessage = onMessage;

  const { targetId } = await send('Target.createTarget', { url: 'about:blank' });
  ({ sessionId: page } = await send('Target.attachToTarget', { targetId, flatten: true }));
  await send('Runtime.enable', {}, page);
  await send('Log.enable', {}, page);
  await send('Page.enable', {}, page);
  await send('Target.setAutoAttach', { autoAttach: true, waitForDebuggerOnStart: false, flatten: true }, page);

  await open();
  await check('the page loads');

  await click('#example');
  await compared();
  await check('the example is compared');

  for (const view of ['elution', 'histogram', 'network', 'heatmap']) {
    await click(`#compare-tab-${view}`);
    await waitVisible(`#compare-panel-${view}`);
    await sleep(1000);
    await check(`Data tab: ${view}`);
  }
  for (const tab of ['explore', 'annotate', 'features', 'data']) {
    await click(`#tab-${tab}`);
    await sleep(1000);
    await check(`${tab} tab`);
  }

  // One run per kind of reader: XML, text and Thermo's binary format.
  const mgf = join(temporary, 'two.mgf');
  writeFileSync(mgf, [1, 2].map((n) => `BEGIN IONS\nSCANS=${n}\nPEPMASS=${200 + n}\nCHARGE=1+\n50.0 10\n75.1 40\n120.2 100\nEND IONS\n`).join(''));
  for (const [file, counts] of [
    [join(root, 'tests/data/small.mzML'), '183 MS1 · 53 MS2'],
    [join(root, 'tests/data/small.raw'), '14 MS1 · 34 MS2'],
    [mgf, '0 MS1 · 2 MS2'],
  ]) {
    await openFile(file);
    await compared();
    await check(`opens ${file.split(/[\\/]/).at(-1)}`);
    const shown = await evaluate(`document.querySelector('#run-counts').textContent`);
    if (!shown.includes(counts)) throw new Error(`expected "${counts}", the page shows "${shown}"`);
  }

  // A damaged file must be refused with a message.
  const cut = join(temporary, 'cut.raw');
  writeFileSync(cut, readFileSync(join(root, 'tests/data/small.raw')).subarray(0, 700_000));
  await openFile(cut);
  await until('the refusal', () => evaluate(`!document.querySelector('#error').hidden`));
  console.log('ok  refuses a truncated file');
}

try {
  await main();
  console.log('browser test passed');
} catch (error) {
  console.error(`FAILED ${error.message}`);
  process.exitCode = 1;
} finally {
  socket?.close();
  server.kill();
  browser.kill();
  await sleep(1000);
  try {
    rmSync(temporary, { recursive: true, force: true });
  } catch {
    // The browser may still hold its profile; the system cleans the temporary folder.
  }
}
