# Models of the Giro3D viewer

| File | What | Source | Licence |
|---|---|---|---|
| `boat-speed-a.glb` | the boat of boat mode (`../js/boat.js`): a low-poly speedboat, 3.4 m long, y up, bow towards +z, keel at y = 0 | Kenney, *Watercraft Kit* 2.1 (2024-04-19), `Models/GLB format/boat-speed-a.glb`, <https://kenney.nl/assets/watercraft-kit> | CC0 1.0 (`License.txt`) |
| `Textures/colormap.png` | the kit's palette texture, which the model references by that relative path | the same kit, `Models/GLB format/Textures/colormap.png` | CC0 1.0 |
| `License.txt` | the kit's licence file, unchanged | the same kit | — |

The files are unchanged copies from the kit (SHA-256: `boat-speed-a.glb`
`d6d56054…e2e8b2`, `colormap.png` `31113835…a68de`). CC0 asks for nothing;
we credit Kenney (www.kenney.nl) here and in `docs/USER_GUIDE.md` §6.2.

Other boats of the kit (rowing boats, a fishing boat, tugs) load the same
way: the same palette texture, y up, bow towards +z. Change `BOAT_MODEL` in
`../js/boat.js` (and the hull dimensions in `BOAT_DEFAULTS`,
`../../viewer-common/js/boat-physics.js`).
