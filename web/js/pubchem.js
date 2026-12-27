// Compounds of a given mass that resemble a given one, from PubChem's PUG REST
// service. The only code of the site that sends anything about a result
// elsewhere: a SMILES string and a mass range, and only when the user asks.
// The host is also named in the page's Content-Security-Policy.

const SERVICE = 'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound';
const PROPERTIES = 'Title,MolecularFormula,MonoisotopicMass,SMILES,InChIKey,Charge';
const TIMEOUT_MS = 60_000;
/** Records whose properties are read, and how many at a time. */
export const RECORD_LIMIT = 400;
const CHUNK = 200;

/** Reply of the service as JSON; null when it found nothing. */
async function request(path, signal, body) {
  let response;
  try {
    response = await fetch(`${SERVICE}/${path}`, {
      // A form needs no preflight request, which the service does not answer.
      ...(body ? { method: 'POST', body: new URLSearchParams(body) } : {}),
      signal: AbortSignal.any([signal, AbortSignal.timeout(TIMEOUT_MS)]),
      credentials: 'omit',
      referrerPolicy: 'no-referrer',
    });
    if (response.ok) return await response.json();
  } catch (error) {
    if (signal.aborted) throw error;
    if (error.name === 'TimeoutError') throw new Error('PubChem did not answer within a minute. Try again later.');
    throw new Error('PubChem could not be reached. Check the internet connection, or try again later.');
  }
  if (response.status === 404) return null;
  if (response.status === 503 || response.status === 429) throw new Error('PubChem is busy. Try again in a minute.');
  throw new Error(`PubChem could not run this search (status ${response.status}).`);
}

/**
 * Records with a monoisotopic mass in `[low, high]` whose PubChem 2D similarity to
 * `smiles` is at least `similarity` percent.
 * @returns {Promise<{total: number, records: Object[]}>} `records` holds the first RECORD_LIMIT of `total`
 */
export async function similarOfMass({ smiles, low, high, similarity, signal }) {
  const none = { total: 0, records: [] };
  // The mass first: a similarity search alone is cut off at its record limit.
  const ofMass = await request(`monoisotopic_mass/range/${low.toFixed(5)}/${high.toFixed(5)}/cids/JSON?list_return=cachekey`, signal);
  const key = ofMass?.IdentifierList?.CacheKey;
  if (!key) return none;
  const similar = await request(
    `fastsimilarity_2d/smiles/cids/JSON?Threshold=${similarity}&MaxRecords=5000&cachekey=${encodeURIComponent(key)}`, signal, { smiles });
  const cids = similar?.IdentifierList?.CID ?? [];
  const records = [];
  for (let i = 0; i < Math.min(cids.length, RECORD_LIMIT); i += CHUNK) {
    const table = await request(`cid/property/${PROPERTIES}/JSON`, signal, { cid: cids.slice(i, Math.min(i + CHUNK, RECORD_LIMIT)).join(',') });
    records.push(...(table?.PropertyTable?.Properties ?? []));
  }
  return { total: cids.length, records };
}

export const compoundPage = (cid) => `https://pubchem.ncbi.nlm.nih.gov/compound/${cid}`;
