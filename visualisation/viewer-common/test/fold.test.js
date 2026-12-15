import { test } from 'node:test';
import assert from 'node:assert/strict';
import { FOLD_PREFIX, foldKey, foldOpen, foldValue, foldHtml, restoreFolds, setFoldStatus } from '../js/fold.js';
import { UI_HTML } from '../js/ui.js';

const memStore = (init = {}) => {
  const m = new Map(Object.entries(init));
  return { m, get: k => (m.has(k) ? m.get(k) : null), set: (k, v) => m.set(k, v) };
};

test('fold: keys, the stored state over the default', () => {
  assert.equal(foldKey('basemap'), 'flooda5.fold.basemap');
  assert.ok(foldKey('run.mesh').startsWith(FOLD_PREFIX));
  assert.equal(foldOpen(null, true), true);
  assert.equal(foldOpen(null, false), false);
  assert.equal(foldOpen('', true), true);            // (cleared: the default)
  assert.equal(foldOpen('junk', false), false);
  assert.equal(foldOpen('1', false), true);
  assert.equal(foldOpen('0', true), false);
  // only a choice that differs from the default is kept
  assert.equal(foldValue(true, true), '');
  assert.equal(foldValue(false, false), '');
  assert.equal(foldValue(true, false), '1');
  assert.equal(foldValue(false, true), '0');
});

test('fold: the HTML of a section', () => {
  assert.equal(foldHtml('run.mesh', 'Mesh', '<dl></dl>'),
               '<details class="fold" data-fold="run.mesh"><summary><h3>Mesh</h3></summary><dl></dl></details>');
  assert.match(foldHtml('a"b', 'T', '', { open: true, tag: 'h2', status: 'x' }),
               /^<details class="fold" data-fold="a&quot;b" open><summary><h2>T<\/h2> <span class="fold-status">x<\/span><\/summary>/);
});

test('fold: restoreFolds applies the stored choice, else the markup default', () => {
  const mk = (name, open) => ({ dataset: { fold: name }, open });
  const ds = [mk('a', true), mk('b', false), mk('c', true), mk('d', false)];
  const root = { querySelectorAll: () => ds };
  restoreFolds(root, memStore({ 'flooda5.fold.c': '0', 'flooda5.fold.d': '1' }));
  assert.deepEqual(ds.map(d => d.open), [true, false, false, true]);
  assert.deepEqual(ds.map(d => d.dataset.dflt), ['1', '0', '1', '0']);
  // again (a redrawn tab keeps its default from the first time)
  restoreFolds(root, memStore());
  assert.deepEqual(ds.map(d => d.open), [true, false, true, false]);
});

test('fold: the status in a closed title', () => {
  const el = { textContent: '', title: '' };
  setFoldStatus(el, 'OpenStreetMap');
  assert.equal(el.textContent, 'OpenStreetMap');
  assert.equal(el.title, 'OpenStreetMap');
  setFoldStatus(el, null);
  assert.equal(el.textContent, '');
  setFoldStatus(null, 'x');                           // (no element: nothing)
});

test('fold: the Layers tab — every section collapsible, Variable and Parameters open', () => {
  const layers = UI_HTML.slice(UI_HTML.indexOf('<div id="tab-layers"'), UI_HTML.indexOf('<section class="buttons">'));
  const sections = layers.match(/<section[^>]*>/g);
  const folds = [...layers.matchAll(/<details class="fold" data-fold="([\w.]+)"( open)?>/g)].map(m => [m[1], !!m[2]]);
  assert.equal(folds.length, sections.length);
  assert.deepEqual(folds.filter(f => f[1]).map(f => f[0]), ['variable', 'parameters']);
  assert.equal(new Set(folds.map(f => f[0])).size, folds.length);         // (keys unique)
  // a title's switch is outside its summary (it switches the feature; the title opens and closes)
  for (const id of ['flow-on', 'show-bed', 'bldg-on']) {
    const at = layers.indexOf(`id="${id}"`);
    assert.ok(at > 0, id);
    const before = layers.slice(0, at);
    assert.ok(before.lastIndexOf('<summary>') <= before.lastIndexOf('</summary>'), `${id} not in a summary`);
    assert.match(layers.slice(at - 120, at + 120), /aria-label="[^"]+"/);
  }
  // the sections code shows and hides keep their ids
  for (const id of ['hazard-section', 'inputs-section', 'bldg-section', 'time-section', 'flow-section']) {
    assert.match(layers, new RegExp(`<section id="${id}"`));
  }
});
