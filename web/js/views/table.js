// Virtualised table: only the rows in view are in the document, so tables of
// hundreds of thousands of rows stay responsive.
import { clamp, frame, h } from './util.js';

const OVERSCAN = 8;
let tables = 0;

export class VirtualTable {
  /**
   * `columns` is `[{title, width (in ch), value(key) -> string}]`;
   * `onActivate(key)` runs on click, Enter or space.
   */
  constructor({ container, label, columns, onActivate }) {
    this.container = container;
    this.onActivate = onActivate;
    this.id = `vtable-${tables++}`;
    this.keys = [];
    this.active = -1;
    this.rowHeight = 32;

    this.colgroup = h('colgroup');
    this.header = h('tr', { 'aria-rowindex': 1 });
    this.body = h('tbody');
    this.table = h('table', { role: 'grid', tabindex: 0, 'aria-label': label },
      this.colgroup, h('thead', {}, this.header), this.body);
    this.layout(columns);
    container.classList.add('vtable');
    container.replaceChildren(this.table);

    this.redraw = frame(() => this.render());
    container.addEventListener('scroll', this.redraw, { passive: true });
    new ResizeObserver(this.redraw).observe(container);
    this.body.addEventListener('click', (event) => {
      const row = event.target.closest('tr[data-row]');
      if (row) this.activate(Number(row.dataset.row));
    });
    this.table.addEventListener('keydown', (event) => this.key(event));
  }

  /** Replace the columns, keeping the rows and the selection. */
  setColumns(columns) {
    this.layout(columns);
    this.render();
  }

  layout(columns) {
    this.columns = columns;
    this.colgroup.replaceChildren(...columns.map(({ width }) => {
      const col = h('col');
      col.style.width = `${width}ch`;
      return col;
    }));
    this.header.replaceChildren(...columns.map(({ title }) => h('th', { scope: 'col' }, title)));
    this.table.style.minWidth = `${columns.reduce((sum, { width }) => sum + width, 0)}ch`;
  }

  /** `keys` is any array-like; rows appear in its order. */
  setRows(keys) {
    this.keys = keys;
    this.active = -1;
    this.table.setAttribute('aria-rowcount', String(keys.length + 1));
    this.table.removeAttribute('aria-activedescendant');
    this.container.scrollTop = 0;
    this.render();
  }

  render() {
    const count = this.keys.length;
    const visible = Math.ceil((this.container.clientHeight || 400) / this.rowHeight) + 2 * OVERSCAN;
    const first = clamp(Math.floor(this.container.scrollTop / this.rowHeight) - OVERSCAN, 0, Math.max(0, count - visible));
    const last = Math.min(count, first + visible);
    const spacer = (rows) => {
      const cell = h('td', { colspan: this.columns.length });
      cell.style.height = `${rows * this.rowHeight}px`;
      return h('tr', { class: 'spacer', 'aria-hidden': 'true', hidden: rows === 0 }, cell);
    };
    const rows = [spacer(first)];
    for (let row = first; row < last; row++) {
      const key = this.keys[row];
      rows.push(h('tr', {
        id: `${this.id}-${row}`, 'data-row': row, 'aria-rowindex': row + 2,
        'aria-selected': String(row === this.active),
      }, ...this.columns.map(({ value }) => {
        const text = value(key);
        return h('td', { title: text }, text);
      })));
    }
    rows.push(spacer(count - last));
    this.body.replaceChildren(...rows);

    // The row height depends on the reader's font settings.
    const measured = this.body.rows[1]?.hasAttribute('data-row') ? this.body.rows[1].getBoundingClientRect().height : 0;
    if (measured > 0 && Math.abs(measured - this.rowHeight) > 0.5) {
      this.rowHeight = measured;
      this.redraw();
    }
  }

  select(row) {
    this.active = row;
    // Keep the row clear of the sticky header.
    const header = this.table.tHead.offsetHeight;
    const top = row * this.rowHeight;
    const { scrollTop, clientHeight } = this.container;
    if (top < scrollTop) this.container.scrollTop = top;
    else if (top + this.rowHeight + header > scrollTop + clientHeight) {
      this.container.scrollTop = top + this.rowHeight + header - clientHeight;
    }
    this.render();
    this.table.setAttribute('aria-activedescendant', `${this.id}-${row}`);
  }

  activate(row) {
    this.select(row);
    this.onActivate(this.keys[row]);
  }

  key(event) {
    if (!this.keys.length || event.ctrlKey || event.metaKey || event.altKey) return;
    if ((event.key === 'Enter' || event.key === ' ') && this.active >= 0) {
      event.preventDefault();
      this.activate(this.active);
      return;
    }
    const page = Math.max(1, Math.floor(this.container.clientHeight / this.rowHeight) - 2);
    const move = { ArrowUp: -1, ArrowDown: 1, PageUp: -page, PageDown: page, Home: -Infinity, End: Infinity }[event.key];
    if (move === undefined) return;
    event.preventDefault();
    this.select(clamp(this.active < 0 ? 0 : this.active + move, 0, this.keys.length - 1));
  }
}
