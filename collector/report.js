// Prints the usage totals for a date range.
//   COLLECTOR_URL=https://... REPORT_TOKEN=... node report.js [--from YYYY-MM-DD] [--to YYYY-MM-DD]
import { parseArgs } from 'node:util';

const SECTIONS = [
  ['Features used (visits)', 'feature'],
  ['Load outcomes', 'outcome'],
  ['File sizes', 'size'],
  ['MS1 spectra per file', 'ms1'],
  ['MS2 spectra per file', 'ms2'],
  ['Gzip-compressed', 'gzip'],
  ['Profile data', 'profile'],
  ['Polarity', 'polarity'],
  ['Instrument families', 'instrument'],
];

const { values } = parseArgs({ options: { from: { type: 'string' }, to: { type: 'string' } } });
const { COLLECTOR_URL, REPORT_TOKEN } = process.env;
if (!COLLECTOR_URL || !REPORT_TOKEN) {
  console.error('Set the environment variables COLLECTOR_URL and REPORT_TOKEN.');
  process.exit(1);
}

const url = new URL('/report', COLLECTOR_URL);
for (const [name, value] of Object.entries(values)) url.searchParams.set(name, value);
const response = await fetch(url, { headers: { Authorization: `Bearer ${REPORT_TOKEN}` } });
if (!response.ok) {
  console.error(`Report failed: HTTP ${response.status} ${await response.text()}`);
  process.exit(1);
}

const { from, to, totals } = await response.json();
console.log(`PASS usage from ${from} to ${to} (UTC)`);
for (const [title, field] of SECTIONS) {
  console.log(`\n${title}`);
  const entries = Object.entries(totals[field] ?? {});
  if (entries.length === 0) console.log('  none');
  for (const [value, n] of entries) console.log(`  ${value.padEnd(22)}${String(n).padStart(8)}`);
}
