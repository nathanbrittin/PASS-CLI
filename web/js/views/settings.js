// Parameter form. Field paths and limits mirror `pass_core::Params`.
import { h } from './util.js';

const MS1 = 'ms1';
const MS2 = 'ms2';
const BOTH = [MS1, MS2];

const nonNegative = (v) => (v >= 0 ? '' : 'Must be 0 or more.');
const positiveInteger = (v) => (Number.isInteger(v) && v >= 1 && v <= 0xffffffff ? '' : 'Enter a whole number of at least 1.');
const count = (v) => (Number.isInteger(v) && v >= 0 && v <= 0xffffffff ? '' : 'Enter a whole number of 0 or more.');

// `scale` converts a stored fraction to the displayed percentage.
const BASIC = [
  { key: 'tolerance.da', label: 'm/z tolerance (Da)', levels: BOTH, check: nonNegative,
    help: 'Peaks match within this distance or the ppm value below, whichever is larger.' },
  { key: 'tolerance.ppm', label: 'm/z tolerance (ppm)', levels: BOTH, check: nonNegative,
    help: 'Relative tolerance; matters most at high m/z.' },
  { key: 'min_relative', label: 'Minimum intensity (% of base peak)', levels: BOTH, scale: 100,
    check: (v) => (v >= 0 && v < 100 ? '' : 'Must be at least 0 and below 100.'),
    help: 'Weaker peaks are treated as noise and removed.' },
  { key: 'min_intensity', label: 'Minimum intensity (absolute)', levels: BOTH, check: nonNegative,
    help: 'In the counts of the file; a peak must pass both limits. The run overview gives the typical base peak. 0 turns it off.' },
];

const ADVANCED = [
  { key: 'top_n', label: 'Keep the N most intense peaks', levels: BOTH, optional: true, check: positiveInteger,
    help: 'Leave empty to keep all peaks.' },
  { key: 'noise_factor', label: 'Noise factor', levels: BOTH, optional: true, check: nonNegative,
    help: 'Keep peaks at least this many times the lowest intensity in the scan. Empty is off.' },
  { key: 'precursor_removal', label: 'Precursor peak removal', levels: [MS2],
    options: [['auto', 'Automatic (charge aware)'], ['window', 'Window only'], ['off', 'Off']],
    help: 'Stops the unfragmented precursor from dominating the score.' },
  { key: 'precursor_window_da', label: 'Precursor window (Da)', levels: [MS2], check: nonNegative,
    help: 'Half-width of the region removed around the precursor.' },
  { key: 'background_fraction', label: 'Background removal (% of spectra)', levels: [MS1], scale: 100, optional: true,
    check: (v) => (v > 0 && v <= 100 ? '' : 'Must be above 0 and at most 100.'),
    help: 'Remove ions present in at least this share of MS1 spectra. Empty is off.' },
  { key: 'intensity_power', label: 'Intensity exponent (cosine)', levels: BOTH,
    check: (v) => (v > 0 ? '' : 'Must be above 0.'),
    help: '0.5 uses square-root intensities.' },
  { key: 'mz_power', label: 'm/z exponent (cosine)', levels: BOTH, check: nonNegative,
    help: '0 ignores m/z in the weighting.' },
];

const GENERAL = [
  { key: 'centroid_profile', label: 'Centroid profile spectra', checkbox: true,
    help: 'Applies to spectra that the file declares as profile data.' },
  { key: 'blank_fold', label: 'Blank fold', check: nonNegative,
    help: 'With a blank run, keep an MS1 peak only if it is this many times the blank peak.' },
];

const NETWORK = [
  { key: 'network.min_score', label: 'Network minimum score',
    check: (v) => (v >= 0 && v <= 1 ? '' : 'Must be between 0 and 1.'),
    help: 'Also defines "similar partners" for hiding promiscuous spectra.' },
  { key: 'network.min_matched', label: 'Network minimum matched peaks', check: count,
    help: 'Spectra with fewer peaks than this are reported as sparse.' },
  { key: 'network.top_k', label: 'Network top K neighbours', check: positiveInteger,
    help: 'An edge needs each end among the other\u2019s K best.' },
  { key: 'network.max_component', label: 'Network largest cluster', check: count,
    help: 'Edges are added strongest first; one that would make a cluster exceed this is skipped. 0 is no limit.' },
];

const get = (object, path) => path.split('.').reduce((value, key) => value?.[key], object);
function set(object, path, value) {
  const keys = path.split('.');
  const last = keys.pop();
  keys.reduce((target, key) => target[key], object)[last] = value;
}

export class SettingsForm {
  constructor({ form, basic, more, advanced, onChange }) {
    this.form = form;
    this.advanced = advanced;
    this.controls = [];
    this.defaults = null;
    this.containers = { basic, more };
    form.addEventListener('submit', (event) => event.preventDefault());
    form.addEventListener('input', () => { this.validate(); onChange(); });
  }

  setDefaults(defaults) {
    this.defaults = structuredClone(defaults);
    this.controls = [];
    const levelGrid = (fields) => {
      const grid = h('div', { class: 'settings-grid' },
        h('span', { class: 'column-title' }),
        h('span', { class: 'column-title' }, 'MS1'),
        h('span', { class: 'column-title' }, 'MS2'));
      for (const field of fields) {
        const help = h('span', { class: 'help', id: `help-${field.key}` }, field.help);
        grid.append(h('div', { class: 'row-label' }, h('label', { for: `set-${field.levels[0]}.${field.key}`, title: field.help }, field.label), help));
        for (const level of BOTH) {
          grid.append(field.levels.includes(level)
            ? this.control(field, `${level}.${field.key}`, `${level.toUpperCase()} ${field.label}`, help.id)
            : h('span', { class: 'not-applicable' }, 'Not used'));
        }
      }
      return grid;
    };
    const generalGrid = (fields) => {
      const grid = h('div', { class: 'settings-grid' });
      for (const field of fields) {
        const help = h('span', { class: 'help', id: `help-${field.key}` }, field.help);
        grid.append(
          h('div', { class: 'row-label' }, h('label', { for: `set-${field.key}`, title: field.help }, field.label), help),
          this.control(field, field.key, field.label, help.id),
          h('span'));
      }
      return grid;
    };
    this.containers.basic.replaceChildren(levelGrid(BASIC));
    this.containers.more.replaceChildren(
      levelGrid(ADVANCED),
      h('h3', {}, 'General'), generalGrid(GENERAL),
      h('h3', {}, 'Network'), generalGrid(NETWORK));
    this.reset();
  }

  control(field, path, name, helpId) {
    const id = `set-${path}`;
    const error = h('span', { class: 'field-error', id: `error-${path}` });
    let input;
    if (field.options) {
      input = h('select', { id }, ...field.options.map(([value, label]) => h('option', { value }, label)));
    } else if (field.checkbox) {
      input = h('input', { id, type: 'checkbox' });
    } else {
      input = h('input', { id, type: 'number', step: 'any', inputmode: 'decimal', placeholder: field.optional ? 'off' : null });
    }
    input.setAttribute('aria-label', name);
    input.setAttribute('aria-describedby', `${helpId} ${error.id}`);
    this.controls.push({ field, path, input, error });
    return h('div', {}, input, error);
  }

  reset() {
    this.fill(this.defaults);
  }

  /** Show a whole parameter object, such as one from a saved session. */
  fill(params) {
    for (const { field, path, input } of this.controls) {
      const value = get(params, path);
      if (field.checkbox) input.checked = Boolean(value);
      else if (field.options) input.value = value ?? '';
      // Six significant digits hide the f32 round-off of the Rust defaults.
      else input.value = value === null || value === undefined ? '' : String(Number((value * (field.scale ?? 1)).toPrecision(6)));
    }
    this.validate();
  }

  /** The raw field values, valid or not, to put back with `restore`. */
  snapshot() {
    return this.controls.map(({ field, input }) => (field.checkbox ? input.checked : input.value));
  }

  restore(values) {
    this.controls.forEach(({ field, input }, i) => {
      if (field.checkbox) input.checked = values[i];
      else input.value = values[i];
    });
    this.validate();
  }

  /** Write `values` ({path: number}, in stored units) into their fields. */
  assign(values) {
    for (const { field, path, input } of this.controls) {
      if (path in values) input.value = String(values[path] * (field.scale ?? 1));
    }
    this.validate();
  }

  /** Whether every field named in `values` holds that value. */
  matches(values) {
    return this.controls.every(({ field, path, input }) =>
      !(path in values) || (input.value.trim() !== '' && Number(input.value) === values[path] * (field.scale ?? 1)));
  }

  /** Show errors and return the parameters, or null if anything is invalid. */
  validate() {
    if (!this.defaults) return null;
    const params = structuredClone(this.defaults);
    let valid = true;
    for (const { field, path, input, error } of this.controls) {
      let message = '';
      if (field.checkbox) set(params, path, input.checked);
      else if (field.options) {
        if (!field.options.some(([value]) => value === input.value)) message = 'Choose a value.';
        set(params, path, input.value);
      }
      else if (input.validity.badInput) message = 'Enter a number.';
      else if (input.value.trim() === '') {
        if (field.optional) set(params, path, null);
        else message = 'A value is required.';
      } else {
        const value = Number(input.value);
        message = Number.isFinite(value) ? field.check(value) : 'Enter a number.';
        set(params, path, value / (field.scale ?? 1));
      }
      error.textContent = message;
      input.setAttribute('aria-invalid', String(message !== ''));
      if (message) valid = false;
    }
    for (const level of BOTH) {
      const { da, ppm } = params[level].tolerance;
      if (da === 0 && ppm === 0) {
        const control = this.controls.find((c) => c.path === `${level}.tolerance.da`);
        control.error.textContent = 'Da and ppm cannot both be 0.';
        control.input.setAttribute('aria-invalid', 'true');
        valid = false;
      }
    }
    return valid ? params : null;
  }

  focusFirstError() {
    const bad = this.form.querySelector('[aria-invalid="true"]');
    if (!bad) return;
    if (this.advanced.contains(bad)) this.advanced.open = true;
    bad.focus();
  }
}
