#!/usr/bin/env node
// Builds the spectral libraries that the website offers. Needs Node 22 or later
// and no packages.
//
//   node tools/build-libraries.mjs [--cache DIR] [--out DIR]
//
// --cache  where the downloads are kept (default target/library-cache): the
//          MassBank zip and Enveda-180 at its top, the MSnLib files in msnlib/ and
//          the GNPS libraries in gnps2/. A file that is there already is not downloaded.
// --out    the site directory written to (default web/libraries): catalog.json,
//          and built/ with the gzipped MGF files and attribution.html.
//
// There are three libraries, never merged, each one file per ion mode:
//   MassBank + MSnLib  pinned releases; a checksum mismatch fails the build.
//   Enveda-180         a pinned release, likewise.
//   GNPS community     not versioned; the download date and checksums are
//                      recorded. If a source cannot be fetched or read, the site
//                      is built without this library.
//
// More than 3 GB is downloaded. Records are filtered by licence and their peak
// lists trimmed; NOTICE.md states the terms.
import { createHash } from 'node:crypto';
import {
  closeSync, createReadStream, createWriteStream, existsSync, mkdirSync, openSync, readFileSync, readSync, renameSync,
  rmSync, statSync, writeFileSync,
} from 'node:fs';
import { join, resolve } from 'node:path';
import { Readable } from 'node:stream';
import { pipeline } from 'node:stream/promises';
import { StringDecoder } from 'node:string_decoder';
import { fileURLToPath } from 'node:url';
import { parseArgs } from 'node:util';
import { createGunzip, gzipSync, inflateRawSync } from 'node:zlib';

const MASSBANK = {
  name: 'MassBank',
  version: '2026.11',
  doi: '10.5281/zenodo.24082491',
  url: 'https://zenodo.org/records/24082491',
  file: 'MassBank-data-2026.11.zip',
  download: 'https://zenodo.org/api/records/24082491/files/MassBank/MassBank-data-2026.11.zip/content',
  sha256: '4e755a67608d86a5be13ade32da4d388da8c1380ee5f53556777bb8d6639766b',
};

const MSNLIB = {
  name: 'MSnLib',
  version: 'v7',
  doi: '10.5281/zenodo.21105617',
  url: 'https://zenodo.org/records/21105617',
  files: 'https://zenodo.org/api/records/21105617/files',
  /** MS2 files of the record, by name. */
  sha256: {
    '20241003_enamdisc_neg_ms2.mgf': '8615fe104f5fe762da8656b6b163b0fad42e4eeb70ab4a746406d27eee5a7235',
    '20241003_enamdisc_pos_ms2.mgf': '35c425e421e0e0cbc48874166907d772dd386debee3f5838081fa1d51574b4ac',
    '20241003_enammol_neg_ms2.mgf': 'baaa202f01e6071be1a3d95a8f4df937a38130c9ae17fbfb775cdf70f6903787',
    '20241003_enammol_pos_ms2.mgf': 'd655f331a4e6f2cf95bdbfe01cd0502310cfa81d95519e8bd70d81cb4e833e71',
    '20241003_mcebio_neg_ms2.mgf': 'b0ec83348cf07ed5e3d5b9545be4d7d98811214918077cea1b1dc63a8e2e774a',
    '20241003_mcebio_pos_ms2.mgf': '150b9578a078973f4170b417b9c24b9dbe39a48d1850b5830a63a8193036a972',
    '20241003_mcedrug_neg_ms2.mgf': 'e3b3247b974cd3cf4faf01560c00cd990706ba7ae751f6868444020da2baa10b',
    '20241003_mcedrug_pos_ms2.mgf': '9adf12e2328be4529b7ab96cc70a350392eed5e1b9096159332b5c994414688d',
    '20241003_mcescaf_neg_ms2.mgf': '2427ed444c07eefb4fdbd13ec3cd00210546e92e9615360cc368acb44419e834',
    '20241003_mcescaf_pos_ms2.mgf': '392724f1c9170625a8d900c0c5cd210c5f16fa109cbb43b7be59ef113a94a0e7',
    '20241003_nihnp_neg_ms2.mgf': 'a694fe80c9e4b2f7c89265f3b3befee14c3659adb35b13e7cdf08683760e8cdf',
    '20241003_nihnp_pos_ms2.mgf': 'fa76ae0705861fb53bc3711c717d5d3eb10d6ffe83bf9775c9dae562d6032831',
    '20241003_otavapep_neg_ms2.mgf': 'b144e1993783a6f265e810516c04eefd78dea3925f743198cacdaaee3450ea51',
    '20241003_otavapep_pos_ms2.mgf': '4d776cd6d25f38b37a9a024ee4973a9519d42ea30e8a221bab87fb06856b0627',
    '20250828_mcediv_50k_sub_neg_ms2.mgf': 'e4b180d5a62f8aefc803af735318650a9f1de4d2d66d9f1b8fb104f6a63d7150',
    '20250828_mcediv_50k_sub_pos_ms2.mgf': '8d280b7bf61e5c0f5efad664e4380d0a176476fe0b12965cc5c480b7b7fcd112',
    '20250828_targetmol_hts_np_neg_ms2.mgf': 'bef14f42c51db9f85ffeb520af1deb35d71a79ffc476b4529ba8c5e0e47e9e2b',
    '20250828_targetmol_hts_np_pos_ms2.mgf': '8218980e9b215887cf3a8396e39ef83468455bde70be929e58b004c4c9669d1f',
  },
};

/** Licences that allow redistribution here, by their spelling in MassBank records. */
const LICENCES = {
  CC0: { id: 'CC0 1.0', url: 'https://creativecommons.org/publicdomain/zero/1.0/' },
  'CC BY': { id: 'CC BY 4.0', url: 'https://creativecommons.org/licenses/by/4.0/' },
  'dl-de/by-2-0': { id: 'dl-de/by-2-0', url: 'https://www.govdata.de/dl-de/by-2-0' },
};
const MSNLIB_LICENCE = LICENCES['CC BY'].id;

const ENVEDA = {
  name: 'Enveda-180',
  title: 'Enveda-180: generation of a large open multimodal MS/MS and ion mobility spectral library for drug-like small molecules',
  authors: 'Christoph A. Krettler, Tobias Kind, Erik DeBloois, Marie Killian, John Prince, James Taylor, Yojana Gadiya, '
    + 'Daniel Domingo-Fern\u00e1ndez, August Allen, Viswa Colluru and David Healey',
  version: 'release of 2026-07-13',
  doi: '10.5281/zenodo.21346580',
  url: 'https://zenodo.org/records/21346580',
  file: 'enveda-180-filtered.mgf.gz',
  download: 'https://zenodo.org/api/records/21346580/files/enveda-180-filtered.mgf.gz/content',
  sha256: '04036a4c735c9cb2605623e14c77afc108059559f24299e279a64c5b0dedba34',
  /** Dimers and forms that are only inferred from a mass difference are left out. */
  adducts: ['[M+H]+', '[M+Na]+', '[M+NH4]+', '[M-H2O+H]+', '[M-H]-', '[M+FA-H]-', '[M+Cl]-'],
  /**
   * Collision energies from most to least wanted. Against the MassBank and MSnLib
   * spectra of 1,855 shared compounds, [M+H]+, cosine reached 0.7 with 6 peaks for
   * 83% with the merged spectra, 72% at 40 eV, 40% at 20 eV and 26% at 60 eV.
   */
  energies: ['20,40,60', '20,40', '40,60', '20,60', '40', '20', '60'],
};
const ENVEDA_LICENCE = LICENCES['CC BY'].id;

/**
 * GNPS libraries of spectra that the community deposited at GNPS itself (type
 * "GNPS" of the former library list). Imports from other collections, propagated,
 * synthesis and aggregated libraries, the NIST match set and the MSnLib copies
 * are left out. A library added upstream is not picked up until it is listed here.
 */
const GNPS = {
  name: 'GNPS community libraries',
  url: 'https://library.gnps2.org/',
  licencePage: 'https://ccms-ucsd.github.io/GNPSDocumentation/browselibraries/',
  download: (name) => `https://library.gnps2.org/api/libraries/${name}/mgf`,
  libraries: [
    '3-HYDROXY-ACYL-AMIDES-LIBRARY', 'AASDB', 'BERKELEY-LAB', 'BILELIB19', 'CMMC-FOOD-BIOMARKERS',
    'DMIM-DRUG-METABOLITE-LIBRARY', 'ECRFS_DB', 'ELIXDB-LICHEN-DATABASE',
    'GNPS-COLLECTIONS-MISC', 'GNPS-COLLECTIONS-PESTICIDES-NEGATIVE',
    'GNPS-COLLECTIONS-PESTICIDES-POSITIVE', 'GNPS-D2-AMINO-LIPID-LIBRARY', 'GNPS-EMBL-MCF', 'GNPS-FAULKNERLEGACY',
    'GNPS-IOBA-NHC', 'GNPS-ION-MOBILITY-LIBRARY', 'GNPS-ION-MOBILITY-LIBRARY-FILTERED', 'GNPS-LIBRARY',
    'GNPS-LIPID-MAPS-STANDARDS-SPECTRA-DB', 'GNPS-MSMLS',
    'GNPS-NIH-CLINICALCOLLECTION1', 'GNPS-NIH-CLINICALCOLLECTION2', 'GNPS-NIH-NATURALPRODUCTSLIBRARY',
    'GNPS-NIH-NATURALPRODUCTSLIBRARY_ROUND2_NEGATIVE', 'GNPS-NIH-NATURALPRODUCTSLIBRARY_ROUND2_POSITIVE',
    'GNPS-NIH-SMALLMOLECULEPHARMACOLOGICALLYACTIVE', 'GNPS-NUTRI-METAB-FEM-NEG', 'GNPS-NUTRI-METAB-FEM-POS',
    'GNPS-REFRAME-DRUG-CCS-LIBRARY', 'GNPS-SAM-SIK-KANG-LEGACY-LIBRARY', 'GNPS-SCIEX-LIBRARY',
    'GNPS-SELLECKCHEM-FDA-PART2', 'GNPS-XENORHABDUS-PHOTORHABDUS-COMPOUNDS-LIBRARY', 'HCE-CELL-LYSATE-LIPIDS',
    'IQAMDB', 'LDB_NEGATIVE', 'LDB_POSITIVE', 'LEAFBOT', 'MCE-DRUG', 'MIADB', 'MMV_NEGATIVE', 'MMV_POSITIVE',
    'NEO-MSMS', 'PHENOLICSDB', 'PNNL-LIPIDS-NEGATIVE', 'PNNL-LIPIDS-POSITIVE', 'PSU-MSMLS',
    'PYRROLIZIDINE-ALKALOID-SPECTRAL-LIBRARY', 'TUEBINGEN-NATURAL-PRODUCT-COLLECTION', 'UM-NPDC', 'WFSR-LIBRARY',
    'WINE-DB-ORBITRAP', 'WINE-DB-QTOF', 'XANTHONES-DB',
  ],
};

/** Instrument types of electrospray and related MS2; GC, EI, FAB and MALDI are left out. */
const INSTRUMENTS = /^(LC-|ESI-|APCI-|Q|FIA)/;
/** MSnLib keeps one spectrum per compound, adduct and ion mode: the earliest of these types. */
const SPECTYPES = ['ALL_ENERGIES', 'SAME_ENERGY', 'SINGLE_BEST_SCAN', 'SINGLE_SCAN', 'ALL_MSN_TO_PSEUDO_MS2'];
const MIN_RELATIVE = 0.01;
const MAX_PEAKS = 100;
const SCOPE = 'small molecules: metabolites, drugs, natural products; not peptides or lipids in general';
const ION_MODES = ['positive', 'negative'];
const DOWNLOAD_TIMEOUT_MS = 60 * 60 * 1000;
const DOWNLOAD_ATTEMPTS = 5;
/** Zenodo answers 403 to requests that do not say who they are. */
const HEADERS = { 'user-agent': 'PASS-library-build (Pairwise Analyzer for Spectral Similarity)' };
const CHANGES = 'Only MS2 records are kept, and only under the licences named here. Each peak list is reduced to the '
  + `peaks of at least ${100 * MIN_RELATIVE}% of the base peak, at most the ${MAX_PEAKS} most intense, with m/z rounded `
  + 'to 4 decimals and intensity scaled to 1\u2013999. Metadata is reduced to name, precursor m/z, ion mode, adduct, '
  + 'formula, SMILES, InChIKey, collision energy, accession and licence. MSnLib is reduced to one spectrum per '
  + 'compound, adduct and ion mode.';

const root = fileURLToPath(new URL('..', import.meta.url));

// ---- Downloads -----------------------------------------------------------

async function hashFile(path) {
  const hash = createHash('sha256');
  for await (const chunk of createReadStream(path)) hash.update(chunk);
  return hash.digest('hex');
}

/** Download `url` to `path`. The file takes its name only once `check` has accepted it. */
async function download(url, path, check) {
  console.log(`Downloading ${url}`);
  const part = `${path}.part`;
  try {
    const response = await fetch(url, { headers: HEADERS, signal: AbortSignal.timeout(DOWNLOAD_TIMEOUT_MS) });
    if (!response.ok) throw new Error(`HTTP ${response.status}`);
    await pipeline(Readable.fromWeb(response.body), createWriteStream(part));
    await check(part);
  } catch (error) {
    rmSync(part, { force: true });
    // `fetch` names the reason of a network failure only in the cause.
    const reason = error.cause ? `${error.message} (${error.cause.message})` : error.message;
    throw new Error(`${url}: ${reason}`, { cause: error });
  }
  renameSync(part, path);
}

/** Make `path` hold the pinned file of the given checksum. */
async function fetchPinned(url, path, sha256) {
  const verify = async (file) => {
    const actual = await hashFile(file);
    if (actual !== sha256) throw new Error(`Checksum mismatch: expected ${sha256}, got ${actual}.`);
  };
  if (!existsSync(path)) {
    await downloadRetrying(url, path, verify);
    return;
  }
  await verify(path).catch((error) => {
    throw new Error(`${path}: ${error.message} Delete the file to download it again.`);
  });
}

/** Unpinned files are checked for form only: a whole MGF, not an error page or a cut download. */
function assertMgf(path) {
  const { size } = statSync(path);
  const file = openSync(path, 'r');
  try {
    const head = Buffer.alloc(Math.min(64, size));
    const tail = Buffer.alloc(Math.min(64, size));
    readSync(file, head, 0, head.length, 0);
    readSync(file, tail, 0, tail.length, size - tail.length);
    if (!head.toString().trimStart().startsWith('BEGIN IONS') || !tail.toString().trimEnd().endsWith('END IONS')) {
      throw new Error(`${path} is not a complete MGF file.`);
    }
  } finally {
    closeSync(file);
  }
}

// ---- Zip -----------------------------------------------------------------

/** Entries of a zip (ZIP64 included) held in `zip`, as `[name, content()]`. */
function* zipEntries(zip) {
  let end = zip.length - 22;
  while (end >= 0 && zip.readUInt32LE(end) !== 0x06054b50) end--;
  if (end < 0) throw new Error('Not a zip file.');
  let count = zip.readUInt16LE(end + 10);
  let at = zip.readUInt32LE(end + 16);
  if (count === 0xffff || at === 0xffffffff) {
    const record = Number(zip.readBigUInt64LE(end - 20 + 8));
    if (zip.readUInt32LE(record) !== 0x06064b50) throw new Error('Damaged ZIP64 directory.');
    count = Number(zip.readBigUInt64LE(record + 32));
    at = Number(zip.readBigUInt64LE(record + 48));
  }
  for (let i = 0; i < count; i++) {
    if (zip.readUInt32LE(at) !== 0x02014b50) throw new Error('Damaged zip directory.');
    const method = zip.readUInt16LE(at + 10);
    let size = zip.readUInt32LE(at + 20);
    const fullSize = zip.readUInt32LE(at + 24);
    const nameLength = zip.readUInt16LE(at + 28);
    const extraLength = zip.readUInt16LE(at + 30);
    const commentLength = zip.readUInt16LE(at + 32);
    let local = zip.readUInt32LE(at + 42);
    const name = zip.toString('utf8', at + 46, at + 46 + nameLength);
    // ZIP64 extra field: 64-bit values of the fields that overflowed, in order.
    let extra = at + 46 + nameLength;
    const extraEnd = extra + extraLength;
    while (extra + 4 <= extraEnd) {
      const length = zip.readUInt16LE(extra + 2);
      if (zip.readUInt16LE(extra) === 1) {
        let value = extra + 4;
        const next = () => {
          const read = Number(zip.readBigUInt64LE(value));
          value += 8;
          return read;
        };
        if (fullSize === 0xffffffff) next();
        if (size === 0xffffffff) size = next();
        if (local === 0xffffffff) local = next();
      }
      extra += 4 + length;
    }
    yield [name, () => {
      const data = local + 30 + zip.readUInt16LE(local + 26) + zip.readUInt16LE(local + 28);
      const bytes = zip.subarray(data, data + size);
      if (method === 0) return bytes;
      if (method === 8) return inflateRawSync(bytes);
      throw new Error(`${name}: unsupported zip compression ${method}`);
    }];
    at += 46 + nameLength + extraLength + commentLength;
  }
}

// ---- MGF -----------------------------------------------------------------

/** The trimmed peak lines of `[mz, intensity]` pairs, or '' if nothing is left. */
function compactPeaks(peaks) {
  let base = 0;
  for (const [, intensity] of peaks) if (intensity > base) base = intensity;
  if (!(base > 0)) return '';
  let kept = peaks.filter(([, intensity]) => intensity >= base * MIN_RELATIVE);
  if (kept.length > MAX_PEAKS) kept = kept.sort((a, b) => b[1] - a[1]).slice(0, MAX_PEAKS);
  return kept
    .sort((a, b) => a[0] - b[0])
    .map(([mz, intensity]) => `${mz.toFixed(4)} ${Math.max(1, Math.round((999 * intensity) / base))}\n`)
    .join('');
}

/** One MGF entry as bytes, which also releases the input text it was sliced from. */
function mgfEntry(fields, peaks) {
  let text = 'BEGIN IONS\n';
  for (const [key, value] of fields) if (value && value !== 'N/A') text += `${key}=${value}\n`;
  return Buffer.from(`${text}${peaks}END IONS\n`);
}

/** A string of its own, which does not keep the text it was sliced from alive. */
const copy = (value) => Buffer.from(value ?? '').toString();

/** The entries of an MGF file, read in pieces because a file can exceed the longest string. */
function* mgfBlocks(path) {
  const file = openSync(path, 'r');
  const decoder = new StringDecoder('utf8');
  const buffer = Buffer.alloc(1 << 24);
  let text = '';
  try {
    for (let read = readSync(file, buffer); read > 0; read = readSync(file, buffer)) {
      text += decoder.write(buffer.subarray(0, read));
      let done = 0;
      for (;;) {
        const begin = text.indexOf('BEGIN IONS', done);
        const end = begin < 0 ? -1 : text.indexOf('END IONS', begin);
        if (end < 0) break;
        const fields = {};
        const peakLines = [];
        for (const line of text.slice(begin, end).split('\n')) {
          const first = line.charCodeAt(0);
          if (first >= 48 && first <= 57) {
            peakLines.push(line);
            continue;
          }
          const equals = line.indexOf('=');
          if (equals > 0) fields[line.slice(0, equals)] = line.slice(equals + 1).trim();
        }
        yield { fields, peakLines };
        done = end + 'END IONS'.length;
      }
      text = text.slice(done);
    }
  } finally {
    closeSync(file);
  }
}

const peaksOf = (peakLines) => compactPeaks(peakLines.map((line) => line.trim().split(/\s+/, 2).map(Number)));

/** The entry of an MSnLib or GNPS record. */
const communityEntry = (fields, { name, precursor, mode, accession, licence }, peaks) => mgfEntry([
  ['NAME', name], ['PEPMASS', precursor],
  ['IONMODE', mode === 'positive' ? 'Positive' : 'Negative'], ['ADDUCT', fields.ADDUCT],
  ['FORMULA', fields.FORMULA], ['SMILES', fields.SMILES], ['INCHIKEY', fields.INCHIAUX],
  ['COLLISION_ENERGY', fields.COLLISION_ENERGY], ['SPECTRUMID', accession], ['LICENSE', licence],
], peaks);

// ---- MassBank ------------------------------------------------------------

function parseMassBank(text) {
  const record = { name: '', licence: '', peaks: [] };
  let inPeaks = false;
  for (const line of text.split('\n')) {
    if (inPeaks) {
      if (line.startsWith('//')) break;
      const [mz, intensity] = line.trim().split(/\s+/).map(Number);
      if (mz > 0 && intensity >= 0) record.peaks.push([mz, intensity]);
      continue;
    }
    if (line.startsWith('PK$PEAK:')) {
      inPeaks = true;
      continue;
    }
    const colon = line.indexOf(': ');
    if (colon < 0) continue;
    const tag = line.slice(0, colon);
    const value = line.slice(colon + 2).trim();
    const space = value.indexOf(' ');
    const sub = value.slice(0, space);
    const rest = value.slice(space + 1);
    switch (tag) {
      case 'ACCESSION': record.accession = value; break;
      case 'LICENSE': record.licence = value; break;
      case 'AUTHORS': record.authors = value; break;
      case 'COPYRIGHT': record.copyright = value; break;
      case 'PUBLICATION': record.publication = value; break;
      case 'DEPRECATED': record.deprecated = true; break;
      case 'CH$NAME': record.name ||= value; break;
      case 'CH$FORMULA': record.formula = value; break;
      case 'CH$SMILES': record.smiles = value; break;
      case 'CH$LINK': if (sub === 'INCHIKEY') record.inchikey = rest; break;
      case 'AC$INSTRUMENT_TYPE': record.instrument = value; break;
      case 'AC$MASS_SPECTROMETRY':
        if (sub === 'MS_TYPE') record.msType = rest;
        else if (sub === 'ION_MODE') record.ionMode = rest.toLowerCase();
        else if (sub === 'COLLISION_ENERGY') record.collisionEnergy = rest;
        break;
      case 'MS$FOCUSED_ION':
        if (sub === 'PRECURSOR_M/Z') record.precursor = Number(rest);
        else if (sub === 'PRECURSOR_TYPE') record.adduct = rest;
        break;
      default:
    }
  }
  return record;
}

/** Add the usable records of the zip to `libraries`; returns the credits of each contributor. */
function readMassBank(path, libraries) {
  const contributors = new Map();
  for (const [name, content] of zipEntries(readFileSync(path))) {
    const parts = name.split('/');
    if (parts.length !== 3 || !parts[2].endsWith('.txt')) continue;
    const record = parseMassBank(content().toString('utf8'));
    const licence = Object.hasOwn(LICENCES, record.licence) ? LICENCES[record.licence].id : null;
    if (!licence || record.deprecated || record.msType !== 'MS2' || !INSTRUMENTS.test(record.instrument ?? '')
      || !(record.precursor > 0) || !ION_MODES.includes(record.ionMode) || !record.name || !record.accession) continue;
    const peaks = compactPeaks(record.peaks);
    if (!peaks) continue;
    const mode = record.ionMode;
    libraries[mode].add('MassBank', licence, copy(record.inchikey), mgfEntry([
      ['NAME', record.name], ['PEPMASS', record.precursor],
      ['IONMODE', mode === 'positive' ? 'Positive' : 'Negative'], ['ADDUCT', record.adduct],
      ['FORMULA', record.formula], ['SMILES', record.smiles], ['INCHIKEY', record.inchikey],
      ['COLLISION_ENERGY', record.collisionEnergy], ['SPECTRUMID', record.accession], ['LICENSE', licence],
    ], peaks));

    const source = copy(parts[1]);
    let credit = contributors.get(source);
    if (!credit) {
      credit = {
        records: 0, licences: new Set(), copyrights: new Set(), authors: new Set(), publications: new Set(), datasets: [],
      };
      contributors.set(source, credit);
    }
    credit.records++;
    credit.licences.add(licence);
    for (const [set, value] of [[credit.copyrights, record.copyright], [credit.authors, record.authors],
      [credit.publications, record.publication]]) {
      if (value) set.add(copy(value));
    }
    // dl-de/by-2-0 asks for the URI of each dataset.
    if (licence === 'dl-de/by-2-0') credit.datasets.push(copy(record.accession));
  }
  return contributors;
}

// ---- MSnLib --------------------------------------------------------------

/** Add one spectrum per compound, adduct and ion mode of the given files to `libraries`. */
function readMsnlib(paths, libraries) {
  const best = new Map();
  for (const path of paths) {
    for (const { fields, peakLines } of mgfBlocks(path)) {
      const mode = fields.IONMODE?.toLowerCase();
      const precursor = parseFloat(fields.PEPMASS);
      if (fields.MSLEVEL !== '2' || !ION_MODES.includes(mode) || !(precursor > 0) || !fields.INCHIAUX) continue;
      const key = `${fields.INCHIAUX}|${fields.ADDUCT}|${mode}`;
      const type = SPECTYPES.indexOf(fields.SPECTYPE);
      const rank = type < 0 ? SPECTYPES.length : type;
      const height = Number(fields.FEATURE_MS1_HEIGHT) || 0;
      const held = best.get(key);
      if (held && (held.rank < rank || (held.rank === rank && held.height >= height))) continue;
      const peaks = peaksOf(peakLines);
      if (!peaks) continue;
      // `USI` is one identifier or a list of them; `SPECTRUMID` is only a running number in some files.
      const accession = /mzspec:[^,\]\s]+/.exec(fields.USI ?? '')?.[0] ?? fields.SPECTRUMID;
      // Some records have no name; the InChIKey still says which compound it is.
      const name = fields.NAME || fields.INCHIAUX;
      best.set(key, {
        rank,
        height,
        mode,
        inchikey: copy(fields.INCHIAUX),
        entry: communityEntry(fields, { name, precursor, mode, accession, licence: MSNLIB_LICENCE }, peaks),
      });
    }
    console.log(`Read ${path}`);
  }
  for (const { mode, inchikey, entry } of best.values()) libraries[mode].add('MSnLib', MSNLIB_LICENCE, inchikey, entry);
}

/** The pinned library: MassBank and MSnLib. */
async function buildReference(cache) {
  const massbankPath = join(cache, MASSBANK.file);
  await fetchPinned(MASSBANK.download, massbankPath, MASSBANK.sha256);
  const msnlibPaths = [];
  mkdirSync(join(cache, 'msnlib'), { recursive: true });
  for (const [name, sha256] of Object.entries(MSNLIB.sha256)) {
    const path = join(cache, 'msnlib', name);
    await fetchPinned(`${MSNLIB.files}/${name}/content`, path, sha256);
    msnlibPaths.push(path);
  }

  const libraries = collectors();
  console.log(`Reading ${massbankPath}`);
  const contributors = readMassBank(massbankPath, libraries);
  readMsnlib(msnlibPaths, libraries);
  for (const mode of ION_MODES) {
    const { sources } = libraries[mode];
    if (!sources.MassBank || !sources.MSnLib) throw new Error(`No records of one source in the ${mode} library.`);
  }
  return { libraries, contributors };
}

/** Zenodo and GNPS both drop requests now and then (504, reset connections): wait longer each time. */
async function downloadRetrying(url, path, check, attempt = 1) {
  try {
    await download(url, path, check);
  } catch (error) {
    if (attempt === DOWNLOAD_ATTEMPTS) throw error;
    const wait = 5000 * 2 ** (attempt - 1);
    console.warn(`${error.message}; trying again in ${wait / 1000} s.`);
    await new Promise((done) => setTimeout(done, wait));
    await downloadRetrying(url, path, check, attempt + 1);
  }
}

// ---- Enveda-180 ----------------------------------------------------------

/** The pinned library Enveda-180: one spectrum per compound, adduct and ion mode. */
async function buildEnveda(cache) {
  const packed = join(cache, ENVEDA.file);
  await fetchPinned(ENVEDA.download, packed, ENVEDA.sha256);
  // Unpacked only while it is read: it is several times larger.
  const path = join(cache, `${ENVEDA.file}.unpacked`);
  const best = new Map();
  try {
    await pipeline(createReadStream(packed), createGunzip(), createWriteStream(path));
    for (const { fields, peakLines } of mgfBlocks(path)) {
      const mode = fields.IONMODE?.split(' ').at(-1).toLowerCase();
      const precursor = parseFloat(fields.PEPMASS);
      if (!ENVEDA.adducts.includes(fields.ADDUCT) || !ION_MODES.includes(mode) || !(precursor > 0) || !fields.INCHIKEY) continue;
      // Negative spectra give the energies with a sign.
      const energies = fields.COLLISION_ENERGIES.split(',').map((value) => Math.abs(Number(value))).sort((a, b) => a - b).join(',');
      const at = ENVEDA.energies.indexOf(energies);
      const rank = at < 0 ? ENVEDA.energies.length : at;
      // Ion mobility can separate several species of one ion.
      const height = Number(fields.PRECURSOR_INTENSITY) || 0;
      const key = `${fields.INCHIKEY}|${fields.ADDUCT}|${mode}`;
      const held = best.get(key);
      if (held && (held.rank < rank || (held.rank === rank && held.height >= height))) continue;
      const peaks = peaksOf(peakLines);
      if (!peaks) continue;
      best.set(copy(key), {
        rank,
        height,
        mode,
        inchikey: copy(fields.INCHIKEY),
        entry: mgfEntry([
          ['NAME', fields.IUPAC_NAME || fields.INCHIKEY], ['PEPMASS', precursor],
          ['IONMODE', mode === 'positive' ? 'Positive' : 'Negative'], ['ADDUCT', fields.ADDUCT],
          ['FORMULA', fields.FORMULA], ['SMILES', fields.SMILES], ['INCHIKEY', fields.INCHIKEY],
          ['COLLISION_ENERGY', `${energies} eV`], ['SPECTRUMID', fields.TITLE], ['LICENSE', ENVEDA_LICENCE],
        ], peaks),
      });
    }
  } finally {
    rmSync(path, { force: true });
  }
  console.log(`Read ${packed}`);
  const libraries = collectors();
  for (const { mode, inchikey, entry } of best.values()) libraries[mode].add(ENVEDA.name, ENVEDA_LICENCE, inchikey, entry);
  for (const mode of ION_MODES) if (!libraries[mode].entries.length) throw new Error(`No usable ${mode} records in ${ENVEDA.name}.`);
  return libraries;
}

// ---- GNPS ----------------------------------------------------------------

/** The unpinned library of GNPS community deposits. Throws if any of its sources cannot be used. */
async function buildGnps(cache) {
  mkdirSync(join(cache, 'gnps2'), { recursive: true });
  const licence = LICENCES.CC0.id;
  const libraries = collectors();
  const files = {};
  const credits = [];
  for (const source of GNPS.libraries) {
    const path = join(cache, 'gnps2', `${source}.mgf`);
    if (!existsSync(path)) await downloadRetrying(GNPS.download(source), path, assertMgf);
    assertMgf(path);
    // The date of the download; a cache keeps it.
    files[source] = { sha256: await hashFile(path), downloaded: statSync(path).mtime.toISOString().slice(0, 10) };

    const investigators = new Set();
    let records = 0;
    for (const { fields, peakLines } of mgfBlocks(path)) {
      const mode = fields.IONMODE?.toLowerCase();
      const precursor = parseFloat(fields.PEPMASS);
      if ((fields.MSLEVEL && fields.MSLEVEL !== '2') || !ION_MODES.includes(mode) || !(precursor > 0)) continue;
      const accession = fields.SPECTRUMID;
      const name = fields.NAME && fields.NAME !== 'N/A' ? fields.NAME : fields.INCHIAUX;
      const peaks = accession && name && name !== 'N/A' ? peaksOf(peakLines) : '';
      if (!peaks) continue;
      const inchikey = fields.INCHIAUX === 'N/A' ? '' : copy(fields.INCHIAUX);
      libraries[mode].add('GNPS', licence, inchikey, communityEntry(fields, { name, precursor, mode, accession, licence }, peaks));
      if (fields.ADDUCT && fields.ADDUCT !== 'N/A') libraries[mode].adducts++;
      if (fields.PI && fields.PI !== 'N/A') investigators.add(copy(fields.PI));
      records++;
    }
    credits.push({ source, records, investigators });
    console.log(`Read ${path}: ${records} records`);
  }
  for (const mode of ION_MODES) {
    if (!libraries[mode].entries.length) throw new Error(`No usable ${mode} records.`);
  }
  // The snapshot is as old as its oldest file.
  const downloaded = Object.values(files).map((file) => file.downloaded).sort()[0];
  return { libraries, files, credits, downloaded };
}

// ---- Output --------------------------------------------------------------

/** The entries of one ion mode and their tallies. */
function collector() {
  const entries = [];
  const compounds = new Set();
  const sources = {};
  const licences = {};
  return {
    entries,
    compounds,
    sources,
    licences,
    /** Entries that state an adduct, counted for GNPS only. */
    adducts: 0,
    add(source, licence, inchikey, entry) {
      entries.push(entry);
      if (inchikey) compounds.add(inchikey);
      sources[source] = (sources[source] ?? 0) + 1;
      licences[licence] = (licences[licence] ?? 0) + 1;
    },
  };
}

const collectors = () => Object.fromEntries(ION_MODES.map((mode) => [mode, collector()]));

/** Write `built/<prefix><mode>.mgf.gz` and return what the catalog says of each. */
function writeModes(out, prefix, libraries) {
  return Object.fromEntries(ION_MODES.map((mode) => {
    const { entries, compounds, sources, licences } = libraries[mode];
    const gzip = gzipSync(Buffer.concat(entries), { level: 9 });
    const file = `built/${prefix}${mode}.mgf.gz`;
    writeFileSync(join(out, file), gzip);
    console.log(`${file}: ${entries.length} spectra, ${compounds.size} compounds, ${gzip.length} bytes`);
    return [mode, {
      file,
      spectra: entries.length,
      compounds: compounds.size,
      bytes: gzip.length,
      sha256: createHash('sha256').update(gzip).digest('hex'),
      sources,
      licences,
    }];
  }));
}

const ESCAPES = { '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' };
const escape = (value) => String(value).replace(/[&<>"]/g, (c) => ESCAPES[c]);
const link = (url, text = url) => `<a href="${escape(url)}" rel="noopener noreferrer">${escape(text)}</a>`;
const thousands = (n) => n.toLocaleString('en-US');

function massbankSection([source, credit]) {
  const list = (title, values) => (values.size
    ? `<h4>${title}</h4><ul>${[...values].sort().map((value) => `<li>${escape(value)}</li>`).join('')}</ul>`
    : '');
  const datasets = credit.datasets.length
    ? `<h4>Datasets under dl-de/by-2-0 (provider as named above; changed as described)</h4><ul>${credit.datasets.sort()
      .map((accession) => `<li>${link(`https://massbank.eu/MassBank/RecordDisplay?id=${accession}`, accession)}</li>`).join('')}</ul>`
    : '';
  return `
<section>
<h3>${escape(source)}</h3>
<p>${thousands(credit.records)} records; ${escape([...credit.licences].sort().join(', '))}.</p>
${list('Copyright', credit.copyrights)}${list('Authors', credit.authors)}${list('Publication', credit.publications)}${datasets}
</section>`;
}

function gnpsSection({ credits, downloaded }) {
  const items = credits.map(({ source, records, investigators }) => {
    const who = investigators.size ? `; principal investigators: ${[...investigators].sort().join(', ')}` : '';
    return `<li>${escape(source)}: ${thousands(records)} records${escape(who)}</li>`;
  }).join('');
  return `
<h2>GNPS community libraries, snapshot of ${downloaded}</h2>
<p>Spectra deposited by the community at GNPS, from ${link(GNPS.url)}. ${link(GNPS.licencePage, 'GNPS states')} that reference spectra contributed directly to GNPS are under ${link(LICENCES.CC0.url, LICENCES.CC0.id)} by default. Publication: ${link('https://doi.org/10.1038/nbt.3597', 'Nature Biotechnology 34, 828\u2013837 (2016)')}. These records are trimmed as described above and not deduplicated.</p>
<ul>${items}</ul>`;
}

function attributionPage(contributors, gnps) {
  const licenceLinks = Object.values(LICENCES).map(({ id, url }) => link(url, id)).join(', ');
  const sections = [...contributors].sort(([a], [b]) => a.localeCompare(b)).map(massbankSection).join('');
  return `<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta http-equiv="Content-Security-Policy" content="default-src 'self'">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>PASS: attribution of the preloaded spectral libraries</title>
<link rel="stylesheet" href="../../css/app.css">
<link rel="stylesheet" href="../../css/library.css">
</head>
<body class="attribution">
<main>
<h1>Attribution of the preloaded spectral libraries</h1>
<p>The libraries offered by this site are derived from the works below. They are not covered by the licence of the PASS software, and their authors do not endorse PASS or these changes.</p>
<h2>Changes made</h2>
<p>${escape(CHANGES)}</p>
<p>Licences: ${licenceLinks}. Each record states its own.</p>
<h2>${MSNLIB.name} ${MSNLIB.version}</h2>
<p>MSnLib mass spectral libraries, Corinna Brungs, Robin Schmid and Tom\u00e1\u0161 Pluskal, ${link(MSNLIB.url, `doi:${MSNLIB.doi}`)}, ${link(LICENCES['CC BY'].url, MSNLIB_LICENCE)}. Publication: ${link('https://doi.org/10.1038/s41592-025-02813-0', 'Nature Methods 22, 2028\u20132031 (2025)')}.</p>
<h2>${ENVEDA.name}</h2>
<p>${ENVEDA.title}, ${ENVEDA.authors}, ${link(ENVEDA.url, `doi:${ENVEDA.doi}`)}, ${link(LICENCES['CC BY'].url, ENVEDA_LICENCE)}. The filtered release is used. Dimers and less common ion forms are left out, and one spectrum is kept per compound, ion form and ion mode: the one merged from the most collision energies, else that of 40, 20 or 60 eV.</p>
<h2>${MASSBANK.name} ${MASSBANK.version}</h2>
<p>MassBank data release ${MASSBANK.version}, the MassBank consortium and its contributors, ${link(MASSBANK.url, `doi:${MASSBANK.doi}`)}. Each record is shown at massbank.eu under its accession. The contributors of the records used here:</p>
${sections}${gnps ? gnpsSection(gnps) : ''}
</main>
</body>
</html>
`;
}

async function main() {
  const { values } = parseArgs({ options: { cache: { type: 'string' }, out: { type: 'string' } } });
  const cache = resolve(values.cache ?? join(root, 'target', 'library-cache'));
  const out = resolve(values.out ?? join(root, 'web', 'libraries'));
  mkdirSync(cache, { recursive: true });
  mkdirSync(join(out, 'built'), { recursive: true });

  const reference = await buildReference(cache);
  const catalog = {
    scope: SCOPE,
    attribution: 'built/attribution.html',
    libraries: [{
      id: 'reference',
      name: `${MASSBANK.name} + ${MSNLIB.name}`,
      version: `${MASSBANK.name} ${MASSBANK.version}, ${MSNLIB.name} ${MSNLIB.version}`,
      scope: SCOPE,
      sources: [
        { name: MASSBANK.name, version: MASSBANK.version, doi: MASSBANK.doi, url: MASSBANK.url, licences: Object.values(LICENCES).map(({ id }) => id) },
        { name: MSNLIB.name, version: MSNLIB.version, doi: MSNLIB.doi, url: MSNLIB.url, licences: [MSNLIB_LICENCE] },
      ],
      modes: writeModes(out, '', reference.libraries),
    }],
  };

  catalog.libraries.push({
    id: 'enveda',
    name: ENVEDA.name,
    scope: 'synthetic drug-like compounds of a screening collection, measured on one timsTOF; not metabolites or natural products',
    version: ENVEDA.version,
    caveat: 'made of synthetic screening compounds, so expect few matches in biological or environmental samples',
    sources: [{ name: ENVEDA.name, version: ENVEDA.version, doi: ENVEDA.doi, url: ENVEDA.url, licences: [ENVEDA_LICENCE] }],
    modes: writeModes(out, 'enveda-', await buildEnveda(cache)),
  });

  let gnps = null;
  try {
    gnps = await buildGnps(cache);
  } catch (error) {
    // `::warning::` marks the run in GitHub Actions.
    console.warn(`::warning::The site is built without the GNPS libraries: ${error.message}`);
    for (const mode of ION_MODES) rmSync(join(out, 'built', `gnps-${mode}.mgf.gz`), { force: true });
  }
  if (gnps) {
    const { libraries, files, downloaded } = gnps;
    const spectra = ION_MODES.reduce((sum, mode) => sum + libraries[mode].entries.length, 0);
    const without = spectra - ION_MODES.reduce((sum, mode) => sum + libraries[mode].adducts, 0);
    // Snapshots differ, so the warning about adducts follows what this one holds.
    const adductNote = without > spectra / 2 ? ['usually no adduct'] : without ? ['some records without an adduct'] : [];
    catalog.libraries.push({
      id: 'gnps',
      name: GNPS.name,
      scope: 'community-deposited small molecules, natural products, drugs, pesticides and many lipids',
      version: `unversioned snapshot of ${downloaded}`,
      caveat: ['community-contributed', 'variable quality', ...adductNote, `unversioned snapshot of ${downloaded}`].join(', '),
      sources: [{ name: 'GNPS', url: GNPS.url, licences: [LICENCES.CC0.id], downloaded, files }],
      modes: writeModes(out, 'gnps-', libraries),
    });
  }

  writeFileSync(join(out, catalog.attribution), attributionPage(reference.contributors, gnps));
  writeFileSync(join(out, 'catalog.json'), `${JSON.stringify(catalog, null, 2)}\n`);
}

await main();
