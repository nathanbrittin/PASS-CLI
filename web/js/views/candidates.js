// Library candidates of one spectrum or feature as a list to click through: each
// row opens the mirror plot and structure of its candidate.
import { shortLabel } from '../annotations.js';
import { formatCount, h } from './util.js';

/** `accession`, linked to its record page for MassBank and GNPS identifiers. */
function accessionLink(accession) {
  const id = encodeURIComponent(accession);
  let href = null;
  if (accession.startsWith('MSBNK-')) href = `https://massbank.eu/MassBank/RecordDisplay?id=${id}`;
  else if (accession.startsWith('CCMSLIB')) href = `https://library.gnps2.org/gnpsspectrum?SpectrumID=${id}`;
  return href ? h('a', { href, rel: 'noopener noreferrer', target: '_blank' }, accession) : accession;
}

const factsOf = (annotation) => [
  `score ${annotation.score.toFixed(3)}`, `reverse ${annotation.reverseScore.toFixed(3)}`, `${annotation.matched} peaks`,
  `${Math.round(100 * annotation.explained)}% explained`,
  annotation.ppm === null ? '' : `${annotation.ppm.toFixed(1)} ppm`,
  annotation.adduct, annotation.formula,
].filter(Boolean).join(' \u00b7 ');

export class CandidateList {
  constructor({ mirror }) {
    this.mirror = mirror;
    this.entries = [];
    this.element = h('ol', { class: 'candidate-list' });
    this.element.addEventListener('keydown', (event) => {
      const move = { ArrowDown: 1, ArrowUp: -1 }[event.key];
      const at = this.buttons.indexOf(event.target);
      if (!move || at < 0) return;
      event.preventDefault();
      const next = this.buttons[at + move];
      if (!next) return;
      next.focus();
      this.open(at + move);
    });
    this.show([]);
  }

  /**
   * `entries` are `{annotation, scan, note}`: a candidate as in annotations.js
   * with what reopens its match, the MS2 scan (place in the run) it was found
   * for, and a remark for its row.
   */
  show(entries) {
    this.entries = entries;
    this.buttons = entries.map(({ annotation, note }, k) => {
      const button = h('button', { type: 'button', class: 'candidate-row' },
        h('strong', {}, shortLabel(annotation)),
        h('span', { class: 'help' }, note ? `${factsOf(annotation)} \u00b7 ${note}` : factsOf(annotation)));
      button.addEventListener('click', () => this.open(k));
      return button;
    });
    this.element.replaceChildren(...this.buttons.map((button, k) => {
      const { accession, inchikey, license } = entries[k].annotation;
      const source = [inchikey, license].filter(Boolean).join(' \u00b7 ');
      return h('li', {}, button,
        h('p', { class: 'help' }, ...(accession ? [accessionLink(accession), source ? ' \u00b7 ' : ''] : []), source));
    }));
  }

  /** Open the mirror plot of a candidate; its Previous and Next go through the list. */
  open(k) {
    const { entries } = this;
    const { annotation, scan } = entries[k];
    this.buttons.forEach((button, i) => {
      if (i === k) button.setAttribute('aria-current', 'true');
      else button.removeAttribute('aria-current');
    });
    this.buttons[k].scrollIntoView({ block: 'nearest' });
    this.mirror.openMatch(scan, annotation.libraryIndex, annotation.metric, entries.length < 2 ? null : {
      position: () => `Candidate ${formatCount(k + 1)} of ${formatCount(entries.length)}`,
      step: (delta) => {
        // Not once the list shows another spectrum.
        if (this.entries === entries && entries[k + delta]) this.open(k + delta);
      },
    });
  }
}
