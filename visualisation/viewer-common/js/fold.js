// fold.js — the panel's collapsible sections (Layers, Run and About tabs).
//
// A section is a native <details class="fold" data-fold="NAME"> whose
// <summary> holds its heading (h2 in Layers, h3 in Run and About) and,
// optionally, a short status shown while it is closed (.fold-status). A
// section whose title has a switch (Flow, Bed surface, Flooded buildings)
// keeps the checkbox outside the <summary>, as the details' sibling drawn on
// the title line (css: .fold-check): the checkbox only switches the feature,
// the title only opens and closes the section, with the mouse and the keyboard.
//
// The markup's `open` attribute is the default; a choice that differs from it
// is kept in this browser (flooda5.fold.NAME = '1' | '0'; back to the default:
// the key is cleared), so a changed default reaches everyone who never chose.

export const FOLD_PREFIX = 'flooda5.fold.';

/** The localStorage key of a section's open state. */
export const foldKey = name => `${FOLD_PREFIX}${name}`;

/** Whether a section is open: the stored choice ('1' | '0'), else its default. */
export function foldOpen(stored, dflt) {
  return stored === '1' ? true : stored === '0' ? false : !!dflt;
}

/** What to store for a section left `open` with default `dflt`: '' (the default) or '1' | '0'. */
export function foldValue(open, dflt) {
  return !!open === !!dflt ? '' : open ? '1' : '0';
}

const escAttr = s => String(s).replace(/&/g, '&amp;').replace(/"/g, '&quot;').replace(/</g, '&lt;');

/**
 * The HTML of a collapsible section (Run and About tabs). `title` and `body`
 * are HTML (escaped by the caller); `open`: the default; `tag`: the heading.
 */
export function foldHtml(name, title, body, { open = false, tag = 'h3', status = '' } = {}) {
  const st = status ? ` <span class="fold-status">${status}</span>` : '';
  return `<details class="fold" data-fold="${escAttr(name)}"${open ? ' open' : ''}>` +
         `<summary><${tag}>${title}</${tag}>${st}</summary>${body}</details>`;
}

/**
 * Open or close every section under `root` as kept in this browser (its
 * default otherwise). Call it once right after the markup is inserted (the
 * default is read from the markup then).
 */
export function restoreFolds(root, store) {
  for (const d of root.querySelectorAll('details.fold[data-fold]')) {
    if (d.dataset.dflt === undefined) d.dataset.dflt = d.open ? '1' : '0';
    d.open = foldOpen(store.get(foldKey(d.dataset.fold)), d.dataset.dflt === '1');
  }
}

/**
 * Keep the sections' open state under `root` (one listener for markup
 * inserted later too: `toggle` does not bubble, so it is caught on the way
 * down); `onToggle(details)` after each.
 */
export function trackFolds(root, store, onToggle = null) {
  root.addEventListener('toggle', e => {
    const d = e.target;
    if (!(d instanceof Element) || !d.matches('details.fold[data-fold]') || d.dataset.dflt === undefined) return;
    store.set(foldKey(d.dataset.fold), foldValue(d.open, d.dataset.dflt === '1'));
    onToggle?.(d);
  }, true);
}

/** Set the status shown in a section's closed title ('' hides it). `el`: the .fold-status element. */
export function setFoldStatus(el, text) {
  if (!el) return;
  const t = text ? String(text) : '';
  if (el.textContent !== t) el.textContent = t;
  el.title = t;
}
