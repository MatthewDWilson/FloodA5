// featurepopup.js — the popup a left click on a feature of a local 3D tileset opens:
// the feature's properties (featureinfo.js), and for a building of the *Flooded
// buildings* box its depth at the time shown and its maximum over the run. The
// engine picks (capabilities.featureInfo: pickFeature(x, y) → {source, layer,
// properties, …} | null, or a promise of it); a click where there is no feature with
// metadata does nothing. Closed by ✕, Esc, or a click elsewhere (a drag, which moves
// the view, leaves it open).

import { CLICK, hasMetadata, featureId, popupHtml, floodRows, floodHtml, propertiesJson, popupPosition } from './featureinfo.js';
import { isClick } from './plot.js';

export class FeaturePopup {
  /**
   * @param o { engine, anchor: the element the popup is placed after (same containing block as
   *            the right-click menu), buildings: () => the BuildingsController or null, log }
   */
  constructor(o) {
    Object.assign(this, o);
    this.info = null; this.job = 0; this.shown = '';
    const el = this.el = document.createElement('div');
    el.id = 'feature-popup'; el.className = 'feature-popup'; el.hidden = true;
    el.setAttribute('role', 'dialog'); el.setAttribute('aria-label', 'Feature properties');
    el.addEventListener('contextmenu', e => e.preventDefault());
    el.addEventListener('click', e => {
      if (e.target.closest('.fi-close')) this.close();
      else if (e.target.closest('.fi-copy')) this.copy(e.target.closest('.fi-copy'));
    });
    this.anchor.after(el);
    // a click (not a drag) anywhere but on the popup closes it; on a feature the map's click opens it again
    let down = null;
    document.addEventListener('pointerdown', e => {
      down = e.button === 0 && !el.hidden && !el.contains(e.target) ? { x: e.clientX, y: e.clientY, t: performance.now() } : null;
    }, true);
    document.addEventListener('pointerup', e => {
      if (e.button === 0 && down && isClick(down, { x: e.clientX, y: e.clientY, t: performance.now() }, CLICK)) this.close();
      down = null;
    }, true);
    document.addEventListener('keydown', e => { if (e.key === 'Escape' && !el.hidden) this.close(); });
  }

  get available() { return !!(this.engine.capabilities?.featureInfo && this.engine.pickFeature); }

  /** A left click at window (cx, cy), canvas (x, y): the feature there, if it has metadata. */
  async click(cx, cy, x, y) {
    if (!this.available) return null;
    const job = ++this.job;
    let info = null;
    try { info = await this.engine.pickFeature(x, y); } catch (e) { this.log?.(`Feature pick: ${e.message || e}`, 'warn'); info = null; }
    if (job !== this.job || !info || !hasMetadata(info)) return null;
    this.show(info, cx, cy);
    return info;
  }

  show(info, cx, cy) {
    const el = this.el;
    this.info = info; this.shown = '';
    el.innerHTML = popupHtml(info);
    el.hidden = false;
    this.refresh();
    const p = popupPosition(cx, cy, el.offsetWidth, el.offsetHeight, window.innerWidth, window.innerHeight);
    el.style.left = `${p.x}px`; el.style.top = `${p.y}px`;
    clearInterval(this.timer);
    this.timer = setInterval(() => this.refresh(), 250);        // (the time shown, the buildings' data arriving)
  }

  close() {
    this.job++;
    clearInterval(this.timer); this.timer = null;
    this.el.hidden = true; this.info = null; this.shown = '';
  }

  /** The flood rows of a building, at the time shown (redrawn only when they change). */
  refresh() {
    if (!this.info) return;
    const bc = this.buildings?.(), data = bc?.data ?? null;
    const rows = data ? floodRows(data, featureId(this.info), bc.frame(), bc.threshold) : [];
    const html = floodHtml(rows, bc?.threshold);
    if (html === this.shown) return;
    this.shown = html;
    const f = this.el.querySelector('.fi-flood');
    if (f) f.innerHTML = html;
  }

  async copy(btn) {
    if (!this.info) return;
    const text = propertiesJson(this.info);
    let ok = false;
    try { await navigator.clipboard.writeText(text); ok = true; } catch { ok = false; }
    if (!ok) {                                                  // (no clipboard API: http on another host)
      const ta = document.createElement('textarea');
      ta.value = text; ta.style.position = 'fixed'; ta.style.opacity = '0';
      document.body.appendChild(ta); ta.select();
      try { ok = document.execCommand('copy'); } catch { ok = false; }
      ta.remove();
    }
    btn.textContent = ok ? 'Copied' : 'Copy failed';
    setTimeout(() => { btn.textContent = 'Copy'; }, 1200);
  }

  /** For tests (window.__flooda5api.featureInfo.state). */
  state() {
    return this.el.hidden ? null : {
      info: this.info,
      title: this.el.querySelector('.fi-title')?.textContent ?? '',
      rows: [...this.el.querySelectorAll('.fi-props > tbody:not(.fi-flood) > tr')].map(tr => [tr.cells[0].textContent, tr.cells[1].textContent, tr.title]),
      flood: [...this.el.querySelectorAll('.fi-flood > tr:not(.fi-flood-title)')].map(tr => [tr.cells[0].textContent, tr.cells[1].textContent]),
      left: this.el.style.left, top: this.el.style.top,
    };
  }
}
