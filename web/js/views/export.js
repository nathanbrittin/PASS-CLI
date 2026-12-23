// Export menu: streamed text exports, PNG figures and the printed run report.
// Network and spectrum exports carry the library candidates, added here to the
// engine's text.
import { annotations, shortLabel } from '../annotations.js';
import { usage } from '../telemetry.js';
import {
  $, canSaveToDisk, canvasBlob, confirmAction, csvText, fileStem, formatBytes, formatCount, metricLabel, openSink,
  saveBlob,
} from './util.js';

const KINDS = {
  'matrix-csv': ['matrix.csv', 'text/csv'],
  'matrix-tsv': ['matrix.tsv', 'text/tab-separated-values'],
  'matrix-json': ['matrix.json', 'application/json'],
  'edges-csv': ['edges.csv', 'text/csv'],
  graphml: ['network.graphml', 'application/xml'],
  'spectra-csv': ['spectra.csv', 'text/csv'],
  'params-json': ['analysis.json', 'application/json'],
};

const LARGE = 100e6;
const VERY_LARGE_IN_MEMORY = 500e6;

/** What the candidate columns and GraphML node attributes are called, with their GraphML types. */
const NODE_FACTS = [
  ['candidate', 'string'], ['candidate_score', 'double'], ['candidate_matched', 'int'], ['adduct', 'string'],
  ['accession', 'string'], ['repeat_scans', 'int'],
];

/**
 * `context` provides: engine, current() -> {analysis, fileName} or null,
 * levelInfo(level), provenance(), printReport(), compare, network,
 * runTask(label, fn) and onError.
 */
export function setupExports(context) {
  const menu = $('#export-menu');
  const summary = menu.querySelector('summary');
  menu.addEventListener('keydown', (event) => {
    if (event.key === 'Escape' && menu.open) {
      menu.open = false;
      summary.focus();
    }
  });
  document.addEventListener('pointerdown', (event) => {
    if (!menu.contains(event.target)) menu.open = false;
  });

  menu.addEventListener('click', async (event) => {
    const button = event.target.closest('button');
    if (!button) return;
    menu.open = false;
    summary.focus();
    try {
      if (button.dataset.report !== undefined) {
        await context.printReport();
        return;
      }
      const current = context.current();
      if (!current) return;
      const stem = `${fileStem(current.fileName)}_ms${current.analysis.level}_${current.analysis.metric}`;
      if (button.dataset.export) await exportText(context, current.analysis, button.dataset.export, stem);
      else await exportFigure(context, current, button.dataset.figure, stem);
    } catch (error) {
      if (error.name !== 'AbortError') context.onError(error);
    }
  });
}

/**
 * Per spectrum of the level (LevelInfo index), the values of `NODE_FACTS`. With
 * `ofGroup`, a spectrum without a candidate of its own shows the best one among
 * its repeat scans, as the network does for the node that stands for them.
 */
async function spectrumFacts({ engine, levelInfo }, analysis) {
  const { acquisition } = levelInfo(analysis.level);
  const groups = new Map();
  await Promise.all(Array.from(analysis.permutation, async (_, display) => {
    if (analysis.members[display] < 2) return;
    const members = await engine.members(analysis, display);
    for (const i of members) groups.set(i, members);
  }));
  return (i, ofGroup) => {
    const members = groups.get(i);
    let best = annotations.get(acquisition[i]);
    if (!best && ofGroup) {
      for (const other of members ?? []) {
        const found = annotations.get(acquisition[other]);
        if (found && (!best || found.score > best.score)) best = found;
      }
    }
    return [
      best ? shortLabel(best) : '', best ? best.score.toFixed(4) : '', best?.matched ?? '', best?.adduct ?? '',
      best?.accession ?? '', members?.length ?? 1,
    ];
  };
}

const XML_ESCAPES = { '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' };
const xmlText = (value) => String(value)
  .replace(/[^\t\n\r\u0020-\uD7FF\uE000-\uFFFD\u{10000}-\u{10FFFF}]/gu, '')
  .replace(/[&<>"]/g, (c) => XML_ESCAPES[c]);

/** Append columns to the engine's CSV. `keys` is the number of leading scan-label columns. */
function annotateCsv(source, keys, suffixes, indexOf, facts, ofGroup) {
  const lines = source.trimEnd().split('\n');
  const header = suffixes.flatMap((suffix) => NODE_FACTS.map(([name]) => `${name}${suffix}`));
  lines[0] += `,${header.join(',')}`;
  for (let k = 1; k < lines.length; k++) {
    const added = lines[k].split(',', keys).flatMap((label) => facts(indexOf.get(label), ofGroup));
    lines[k] += `,${added.map((value) => csvText(String(value))).join(',')}`;
  }
  return `${lines.join('\n')}\n`;
}

/** Add node attributes to the engine's GraphML, whose node `n<i>` is spectrum i of the level. */
function annotateGraphml(source, facts) {
  const keys = NODE_FACTS
    .map(([name, type]) => `  <key id="${name}" for="node" attr.name="${name}" attr.type="${type}"/>\n`)
    .join('');
  return source
    .replace('  <graph ', () => `${keys}  <graph `)
    .replace(/<node id="n(\d+)">(.*?)<\/node>/g, (_, i, data) => {
      const added = facts(Number(i), true)
        .map((value, k) => (value === '' ? '' : `<data key="${NODE_FACTS[k][0]}">${xmlText(value)}</data>`))
        .join('');
      return `<node id="n${i}">${data}${added}</node>`;
    });
}

/** The engine's text export with the candidates, groups or library provenance it does not know of. */
async function annotatedText(context, analysis, kind) {
  const { engine, network, levelInfo, provenance } = context;
  const parts = [];
  await engine.export(analysis, kind, async (chunk) => { parts.push(new Blob([chunk])); }, network.thresholds);
  const source = await new Blob(parts).text();
  if (kind === 'params-json') {
    return `${JSON.stringify({ ...JSON.parse(source), library: provenance() }, null, 2)}\n`;
  }
  const facts = await spectrumFacts(context, analysis);
  if (kind === 'graphml') return annotateGraphml(source, facts);
  const indexOf = new Map(levelInfo(analysis.level).labels.map((label, i) => [label, i]));
  return kind === 'edges-csv'
    ? annotateCsv(source, 2, ['_a', '_b'], indexOf, facts, true)
    : annotateCsv(source, 1, [''], indexOf, facts, false);
}

async function exportText(context, analysis, kind, stem) {
  const { engine, network, runTask } = context;
  const [suffix, mime] = KINDS[kind];
  const bytes = await engine.estimateExportBytes(analysis, kind);
  if (bytes > LARGE) {
    let message = `This export will be about ${formatBytes(bytes)} and may take several minutes.`;
    if (kind.startsWith('matrix') && analysis.n > 16_383) {
      message += ` It has ${formatCount(analysis.n)} columns, more than common spreadsheet programs can open.`;
    }
    if (bytes > VERY_LARGE_IN_MEMORY && !canSaveToDisk()) {
      message += ' This browser has to hold the whole file in memory and may run out. Chrome or Edge can write it straight to disk.';
    }
    if (!(await confirmAction(message))) return;
  }
  const sink = await openSink(`${stem}_${suffix}`, mime);
  if (!sink) return;
  const done = await runTask('Exporting', async () => {
    // Matrices are streamed; the other exports are small and completed in memory.
    if (kind.startsWith('matrix')) await engine.export(analysis, kind, (chunk) => sink.write(chunk), network.thresholds);
    else await sink.write(await annotatedText(context, analysis, kind));
    await sink.close();
  });
  if (!done) await sink.abort().catch(() => {});
  else if (kind.startsWith('matrix')) usage.feature('export-matrix');
  else if (kind === 'edges-csv' || kind === 'graphml') usage.feature('export-network');
}

async function exportFigure({ compare, network }, { analysis, fileName }, figure, stem) {
  const title = `${fileName}: MS${analysis.level} ${metricLabel(analysis.metric)}`;
  let canvas;
  if (figure === 'network') {
    // The Network tab may never have been opened for this comparison.
    await network.compute();
    canvas = network.exportCanvas(title);
    if (!canvas) throw new Error('There is no network to draw. Open the Network tab for details.');
  } else {
    canvas = compare.exportCanvas(title);
  }
  usage.feature('export-figure');
  await saveBlob(`${stem}_${figure}.png`, await canvasBlob(canvas));
}
