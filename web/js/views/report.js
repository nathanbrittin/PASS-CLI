// The printable run report: a section of this page that the print style sheet
// shows in place of the application, so no pop-up, library or upload is needed.
// Printing to PDF is the browser's own.
import { formatCount, h, metricLabel } from './util.js';

const facts = (rows) => h('dl', {}, ...rows.flatMap(([term, value]) => [h('dt', {}, term), h('dd', {}, value)]));

const table = (header, rows) => h('table', {},
  h('thead', {}, h('tr', {}, ...header.map((title) => h('th', { scope: 'col' }, title)))),
  h('tbody', {}, ...rows.map((cells) => h('tr', {}, ...cells.map((cell) => h('td', {}, cell))))));

/** Six significant digits hide the f32 round-off of the parameters. */
const short = (value) => String(Number(value.toPrecision(6)));
const optional = (value) => (value === null || value === undefined ? 'off' : short(value));

/** The loaded run, before preprocessing. */
function runRows({ fileName, blankName, run }) {
  return [
    ['File', fileName],
    ['Blank', blankName ?? 'none'],
    ['Spectra', `${formatCount(run.ms1)} MS1, ${formatCount(run.ms2)} MS2`],
    ['Retention time', `${run.rtMin.toFixed(2)}\u2013${run.rtMax.toFixed(2)} min`],
    ['m/z range', `${run.mzMin.toFixed(2)}\u2013${run.mzMax.toFixed(2)}`],
    ['Polarity', run.polarity],
    ['Data type', run.profile ? 'profile' : 'centroid or not stated'],
    ['Instrument', run.instrument ?? 'not stated'],
    ['MS2 analyser', run.lowResolutionMs2 ? 'ion trap (low resolution)' : 'not an ion trap, or not stated'],
  ];
}

/** One row per preprocessing parameter, MS1 beside MS2. */
function settingsTable(params) {
  const rows = [
    ['m/z tolerance', ({ tolerance }) => `${short(tolerance.da)} Da or ${short(tolerance.ppm)} ppm`],
    ['Minimum relative intensity', (level) => short(level.min_relative)],
    ['Minimum intensity', (level) => short(level.min_intensity)],
    ['Noise factor', (level) => optional(level.noise_factor)],
    ['Peaks kept (top N)', (level) => optional(level.top_n)],
    ['Precursor removal', (level) => level.precursor_removal],
    ['Precursor window (Da)', (level) => short(level.precursor_window_da)],
    ['Background fraction', (level) => optional(level.background_fraction)],
    ['Intensity power', (level) => short(level.intensity_power)],
    ['m/z power', (level) => short(level.mz_power)],
  ];
  return table(['Setting', 'MS1', 'MS2'], rows.map(([name, value]) => [name, value(params.ms1), value(params.ms2)]));
}

/** `libraries` is `[name, spectra with a candidate]`; `provenance` that of LibraryView, or null. */
function librarySection(libraries, provenance) {
  const parts = [h('h2', {}, 'Spectral library')];
  if (provenance) {
    const { name, version, search } = provenance;
    parts.push(facts([
      ['Library', version && !name.includes(version) ? `${name}, ${version}` : name],
      ['Metric', metricLabel(search.metric)],
      ['Precursor tolerance', search.metric.startsWith('modified-')
        ? 'none (analog search)'
        : `${short(search.precursorDa)} Da or ${short(search.precursorPpm)} ppm`],
      ['Minimum score', short(search.minScore)],
      ['Minimum matched peaks', String(search.minMatched)],
      ['Candidates kept per spectrum', String(search.topK)],
    ]));
  }
  if (libraries.length) {
    parts.push(table(['Candidates from', 'MS2 spectra with a candidate'],
      libraries.map(([name, spectra]) => [name, formatCount(spectra)])));
  } else {
    parts.push(h('p', {}, 'No library candidates: the features below are not annotated.'));
  }
  return parts;
}

/** Build the report and open the browser's print dialog on it. */
export function printRunReport({ dataset, rtWindow, provenance, libraries, totals, compounds, features }) {
  const version = document.getElementById('version')?.textContent ?? '';
  const report = h('section', { class: 'run-report' },
    h('h1', {}, 'PASS run report'),
    h('p', {}, `${dataset.fileName} \u00b7 PASS ${version} \u00b7 ${new Date().toLocaleString()}`),
    h('p', {}, h('strong', {}, 'Library hits are candidates ranked by spectral similarity, not identifications.')),
    h('h2', {}, 'Run'),
    facts(runRows(dataset)),
    ...(dataset.warnings.length
      ? [h('h2', {}, 'Warnings'), h('ul', {}, ...dataset.warnings.map((warning) => h('li', {}, warning)))]
      : []),
    h('h2', {}, 'Settings'),
    settingsTable(dataset.params),
    facts([
      ['Centroid profile spectra', dataset.params.centroid_profile ? 'yes' : 'no'],
      ['Blank fold for MS1 subtraction', dataset.blankName ? short(dataset.params.blank_fold) : 'no blank'],
      ['Features', `MS2 scans of one polarity and charge, precursor within the MS1 tolerance, at most ${rtWindow} min apart`],
    ]),
    ...librarySection(libraries, provenance),
    h('h2', {}, 'Summary'),
    h('p', {}, totals),
    ...(compounds.rows.length ? [h('h2', {}, 'Candidate compounds'), table(compounds.header, compounds.rows)] : []),
    h('h2', {}, 'Features'),
    h('p', {}, features.listing),
    table(features.header, features.rows));

  document.querySelector('.run-report')?.remove();
  document.body.append(report);
  document.body.classList.add('printing-report');
  window.addEventListener('afterprint', () => {
    document.body.classList.remove('printing-report');
    report.remove();
  }, { once: true });
  window.print();
}
