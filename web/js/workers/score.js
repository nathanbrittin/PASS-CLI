// Stateless scoring worker. Jobs arrive from the core worker over a MessagePort.

import { ready, wasm, describeError } from './wasm.js';

function scoreBlock(job) {
  const result = wasm.scoreBlock(
    job.a, job.b, job.aStart, job.bStart, job.metric, job.level, job.n, job.overviewPx, job.degreeMinScore,
    job.floor, job.topK, job.minMatched, job.minPairs,
  );
  return { value: result, transfer: [result.buffer] };
}

function scoreTile(job) {
  const tile = wasm.scoreTile(job.a, job.b, job.metric, job.level);
  const values = tile.takeValues();
  const matched = tile.takeMatched();
  tile.free();
  return { value: { values, matched }, transfer: [values.buffer, matched.buffer] };
}

function searchBlock(job) {
  const hits = wasm.searchBlock(
    job.queries, job.entries, job.metric, job.level, job.precursorDa, job.precursorPpm, job.minScore,
    job.minMatched, job.topK,
  );
  return { value: hits, transfer: [hits.buffer] };
}

const KINDS = { block: scoreBlock, tile: scoreTile, search: searchBlock };

self.onmessage = ({ data: { port } }) => {
  port.onmessage = async ({ data: job }) => {
    try {
      await ready;
      const { value, transfer } = KINDS[job.kind](job);
      port.postMessage({ job: job.job, value }, transfer);
    } catch (error) {
      port.postMessage({ job: job.job, error: describeError(error) });
    }
  };
};
