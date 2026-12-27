// Deterministic synthetic LC-MS run for "Try an example": a few compound
// families whose analogues share fragments directly or after the precursor mass
// difference, plus unrelated compounds. Centroided, positive mode, charge 1.
// The lysophosphatidylcholines and the flavonoid with its hexoside share enough
// fragments for plain cosine to link them; the other analogues need a modified
// metric, which is what the example is there to show.

const PROTON = 1.007276;
const ISOTOPE = 1.003355;

// Each family lists [m/z, relative intensity] fragments. Fragments at or above
// `moves` carry the modification, so they shift with an analogue's mass. The
// member at the `hexoside` mass difference loses its sugar whole instead.
const FAMILIES = [
  {
    precursor: 303.0499, moves: 190, times: [1.2, 1.9, 2.6, 3.3], deltas: [0, 15.9949, 14.0157, 162.0528], hexoside: 162.0528,
    fragments: [[68.9971, 14], [121.0284, 32], [137.0233, 55], [153.0182, 100], [165.0182, 41], [201.0546, 28], [229.0495, 73], [247.0601, 36], [257.0444, 62], [285.0394, 47]],
  },
  {
    // LPC 16:0 with 16:1, 18:1 and 18:0: the headgroup ions dominate and are common to all.
    precursor: 496.3398, moves: 300, times: [5.9, 6.4, 6.9, 7.4], deltas: [-2.0157, 0, 26.0157, 28.0313],
    fragments: [[60.0808, 24], [71.0730, 16], [86.0964, 38], [104.1070, 58], [124.9998, 34], [166.0628, 14], [184.0733, 100], [258.1101, 8], [313.2737, 14], [419.2557, 7], [478.3292, 16]],
  },
  {
    precursor: 520.3130, moves: 260, times: [3.9, 4.4, 4.9], deltas: [0, 14.0157, 57.0215],
    fragments: [[120.0808, 76], [136.0757, 51], [175.1190, 100], [248.1605, 33], [276.1554, 69], [345.1921, 57], [361.2283, 24], [405.2132, 81], [474.3075, 42], [502.3024, 26]],
  },
  {
    precursor: 195.0877, moves: 105, times: [0.9, 1.6], deltas: [0, -14.0157],
    fragments: [[42.0338, 21], [56.0495, 17], [69.0447, 46], [83.0604, 29], [110.0713, 100], [123.0662, 38], [138.0662, 83], [151.0614, 25], [163.0978, 16], [180.0642, 34]],
  },
];

const SINGLETONS = [
  { precursor: 268.1040, time: 2.3, fragments: [[57.0335, 40], [94.0400, 25], [119.0352, 62], [136.0618, 100], [178.0723, 31], [202.0844, 19], [232.0830, 27], [250.0935, 44]] },
  { precursor: 377.1456, time: 5.4, fragments: [[72.0444, 55], [98.9842, 30], [143.0855, 48], [172.0869, 100], [198.0913, 22], [243.0877, 66], [291.1129, 35], [359.1350, 20]] },
  { precursor: 609.2807, time: 7.8, fragments: [[149.0233, 18], [174.0913, 46], [195.0652, 100], [236.1281, 29], [397.2122, 57], [448.1966, 74], [495.2490, 21], [577.2545, 33]] },
];

/** Fragments of the family member that differs from the first by `delta`. */
function memberFragments({ precursor, fragments, moves, hexoside }, delta) {
  if (delta !== hexoside) return fragments.map(([mz, intensity]) => [mz >= moves ? mz + delta : mz, intensity]);
  // The intact aglycone and a small sugar ion, over the aglycone's own fragments.
  return [...fragments.map(([mz, intensity]) => [mz, intensity * 0.4]), [85.0284, 10], [precursor, 100]];
}

function compounds() {
  const list = [];
  FAMILIES.forEach((family, f) => {
    family.deltas.forEach((delta, k) => {
      list.push({
        precursor: family.precursor + delta,
        time: family.times[k],
        height: 1.5e6 * (1 + ((f + 2 * k) % 4)),
        fragments: memberFragments(family, delta),
      });
    });
  });
  SINGLETONS.forEach((single, i) => list.push({ ...single, height: 2e6 + i * 8e5 }));
  return list;
}

/** mulberry32: small seeded generator, so the example is identical every time. */
function random(seed) {
  return () => {
    seed = (seed + 0x6d2b79f5) | 0;
    let t = Math.imul(seed ^ (seed >>> 15), 1 | seed);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

function base64(typed) {
  const bytes = new Uint8Array(typed.buffer);
  let binary = '';
  for (let i = 0; i < bytes.length; i += 0x8000) binary += String.fromCharCode(...bytes.subarray(i, i + 0x8000));
  return btoa(binary);
}

// mzML stores little-endian; typed arrays are little-endian on every browser platform.
function binaryArray(typed, precision, kind) {
  const encoded = base64(typed);
  return `<binaryDataArray encodedLength="${encoded.length}">${precision}${cv('MS:1000576', 'no compression')}${kind}<binary>${encoded}</binary></binaryDataArray>`;
}

function cv(accession, name, value = '', unit = '') {
  return `<cvParam cvRef="MS" accession="${accession}" name="${name}" value="${value}"${unit}/>`;
}

const MZ_UNIT = ' unitCvRef="MS" unitAccession="MS:1000040" unitName="m/z"';
const COUNT_UNIT = ' unitCvRef="MS" unitAccession="MS:1000131" unitName="number of detector counts"';
const MINUTE_UNIT = ' unitCvRef="UO" unitAccession="UO:0000031" unitName="minute"';

function spectrumXml(index, level, minutes, peaks, precursor) {
  peaks.sort((a, b) => a[0] - b[0]);
  const mz = Float64Array.from(peaks, (p) => p[0]);
  const intensity = Float32Array.from(peaks, (p) => p[1]);
  let tic = 0;
  let base = 0;
  let baseMz = 0;
  for (let i = 0; i < mz.length; i++) {
    tic += intensity[i];
    if (intensity[i] > base) {
      base = intensity[i];
      baseMz = mz[i];
    }
  }
  const precursorXml = precursor
    ? `<precursorList count="1"><precursor spectrumRef="scan=${precursor.scan}">`
      + `<isolationWindow>${cv('MS:1000827', 'isolation window target m/z', precursor.mz.toFixed(4), MZ_UNIT)}`
      + `${cv('MS:1000828', 'isolation window lower offset', '0.8', MZ_UNIT)}${cv('MS:1000829', 'isolation window upper offset', '0.8', MZ_UNIT)}</isolationWindow>`
      + `<selectedIonList count="1"><selectedIon>${cv('MS:1000744', 'selected ion m/z', precursor.mz.toFixed(4), MZ_UNIT)}${cv('MS:1000041', 'charge state', '1')}</selectedIon></selectedIonList>`
      + `<activation>${cv('MS:1000422', 'beam-type collision-induced dissociation')}${cv('MS:1000045', 'collision energy', '30', ' unitCvRef="UO" unitAccession="UO:0000266" unitName="electronvolt"')}</activation>`
      + '</precursor></precursorList>'
    : '';
  return `<spectrum index="${index}" id="scan=${index + 1}" defaultArrayLength="${mz.length}">`
    + cv('MS:1000511', 'ms level', level)
    + (level === 1 ? cv('MS:1000579', 'MS1 spectrum') : cv('MS:1000580', 'MSn spectrum'))
    + cv('MS:1000127', 'centroid spectrum')
    + cv('MS:1000130', 'positive scan')
    + cv('MS:1000285', 'total ion current', tic.toFixed(1))
    + cv('MS:1000504', 'base peak m/z', baseMz.toFixed(4), MZ_UNIT)
    + cv('MS:1000505', 'base peak intensity', base.toFixed(1), COUNT_UNIT)
    + `<scanList count="1">${cv('MS:1000795', 'no combination')}<scan>${cv('MS:1000016', 'scan start time', minutes.toFixed(4), MINUTE_UNIT)}</scan></scanList>`
    + precursorXml
    + '<binaryDataArrayList count="2">'
    + binaryArray(mz, cv('MS:1000523', '64-bit float'), cv('MS:1000514', 'm/z array', '', MZ_UNIT))
    + binaryArray(intensity, cv('MS:1000521', '32-bit float'), cv('MS:1000515', 'intensity array', '', COUNT_UNIT))
    + '</binaryDataArrayList></spectrum>\n';
}

/** @returns {File} a small mzML file with MS1 and MS2 spectra */
export function createExample() {
  const rand = random(20240501);
  const jitter = (mz) => mz + (rand() - 0.5) * 0.002;
  const vary = (value, amount) => value * (1 + (rand() - 0.5) * 2 * amount);
  const all = compounds();
  const spectra = [];

  for (let cycle = 0; cycle < 64; cycle++) {
    const minutes = 0.6 + cycle * 0.12;
    const eluting = all
      .map((compound) => ({ compound, abundance: compound.height * Math.exp(-0.5 * ((minutes - compound.time) / 0.14) ** 2) }))
      .filter((e) => e.abundance > 2e3)
      .sort((a, b) => b.abundance - a.abundance);

    // Constant background ions, then the eluting compounds and their 13C peaks.
    const survey = [[jitter(149.0233), vary(2.5e4, 0.2)], [jitter(391.2843), vary(1.8e4, 0.2)]];
    for (const { compound, abundance } of eluting) {
      const ion = vary(abundance, 0.08);
      survey.push([jitter(compound.precursor), ion], [jitter(compound.precursor + ISOTOPE), ion * 0.18]);
      survey.push([jitter(compound.precursor - PROTON + 22.989218), ion * 0.07]);
    }
    const surveyScan = spectra.length + 1;
    spectra.push(spectrumXml(spectra.length, 1, minutes, survey));

    eluting.filter((e) => e.abundance > 6e4).slice(0, 3).forEach(({ compound, abundance }, k) => {
      const scale = abundance / 400;
      const peaks = compound.fragments.map(([mz, intensity]) => [jitter(mz), vary(intensity * scale, 0.18)]);
      for (let noise = 0; noise < 5; noise++) {
        peaks.push([40 + rand() * (compound.precursor - 45), scale * (0.3 + rand() * 2.5)]);
      }
      peaks.push([jitter(compound.precursor), scale * 6]);
      spectra.push(spectrumXml(spectra.length, 2, minutes + (k + 1) * 0.025, peaks, { mz: compound.precursor, scan: surveyScan }));
    });
  }

  const header = '<?xml version="1.0" encoding="utf-8"?>\n'
    + '<mzML xmlns="http://psi.hupo.org/ms/mzml" xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance" xsi:schemaLocation="http://psi.hupo.org/ms/mzml http://psidev.info/files/ms/mzML/xsd/mzML1.1.0.xsd" id="pass_example" version="1.1.0">\n'
    + '<cvList count="2"><cv id="MS" fullName="Proteomics Standards Initiative Mass Spectrometry Ontology" version="4.1.0" URI="https://raw.githubusercontent.com/HUPO-PSI/psi-ms-CV/master/psi-ms.obo"/>'
    + '<cv id="UO" fullName="Unit Ontology" version="releases/2020-03-10" URI="http://obo.cvs.sourceforge.net/obo/obo/ontology/phenotype/unit.obo"/></cvList>\n'
    + `<fileDescription><fileContent>${cv('MS:1000579', 'MS1 spectrum')}${cv('MS:1000580', 'MSn spectrum')}${cv('MS:1000127', 'centroid spectrum')}</fileContent></fileDescription>\n`
    + '<softwareList count="1"><software id="pass_demo" version="2.0.0">' + cv('MS:1000799', 'custom unreleased software tool', 'PASS example generator') + '</software></softwareList>\n'
    + `<instrumentConfigurationList count="1"><instrumentConfiguration id="IC1">${cv('MS:1000031', 'instrument model')}</instrumentConfiguration></instrumentConfigurationList>\n`
    + `<dataProcessingList count="1"><dataProcessing id="DP1"><processingMethod order="0" softwareRef="pass_demo">${cv('MS:1000544', 'Conversion to mzML')}</processingMethod></dataProcessing></dataProcessingList>\n`
    + '<run id="example" defaultInstrumentConfigurationRef="IC1">\n'
    + `<spectrumList count="${spectra.length}" defaultDataProcessingRef="DP1">\n`;
  return new File([header, ...spectra, '</spectrumList>\n</run>\n</mzML>\n'], 'pass-example.mzML', { type: 'application/xml' });
}
