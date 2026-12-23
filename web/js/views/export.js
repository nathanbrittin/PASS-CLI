// Export menu: streamed text exports and PNG figures.
import { usage } from '../telemetry.js';
import {
  $, canSaveToDisk, canvasBlob, confirmAction, fileStem, formatBytes, formatCount, metricLabel, openSink, saveBlob,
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

/**
 * `context` provides: engine, current() -> {analysis, fileName}, heatmap,
 * network, runTask(label, fn) and onError.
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
    const current = context.current();
    if (!current) return;
    const stem = `${fileStem(current.fileName)}_ms${current.analysis.level}_${current.analysis.metric}`;
    try {
      if (button.dataset.export) await exportText(context, current.analysis, button.dataset.export, stem);
      else await exportFigure(context, current, button.dataset.figure, stem);
    } catch (error) {
      if (error.name !== 'AbortError') context.onError(error);
    }
  });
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
    await engine.export(analysis, kind, (chunk) => sink.write(chunk), network.thresholds);
    await sink.close();
  });
  if (!done) await sink.abort().catch(() => {});
  else if (kind.startsWith('matrix')) usage.feature('export-matrix');
  else if (kind === 'edges-csv' || kind === 'graphml') usage.feature('export-network');
}

async function exportFigure({ heatmap, network }, { analysis, fileName }, figure, stem) {
  const title = `${fileName}: MS${analysis.level} ${metricLabel(analysis.metric)}`;
  usage.feature('export-figure');
  if (figure === 'network') {
    await network.savePng(`${stem}_network.png`, title);
    return;
  }
  const canvas = heatmap.exportCanvas(title, heatmap.windowDescription());
  await saveBlob(`${stem}_heatmap.png`, await canvasBlob(canvas));
}
