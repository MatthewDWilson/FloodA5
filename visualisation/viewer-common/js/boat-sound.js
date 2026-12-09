// boat-sound.js — the boat's engine note, synthesised with Web Audio (boat
// v2; no audio files). Off by default: started only from a user's gesture
// (the HUD's checkbox or the M key), as browsers require for audio. The
// parameters (pitch, loudness, brightness with the engine speed) are pure:
// boat-effects.js engineSound.
//
// The note: a sawtooth at the firing frequency and a square an octave below,
// their loudness pulsed at a quarter of the frequency (the beat of an
// outboard), through a low-pass filter; under it, band-passed noise for the
// water rushing past.

import { engineSound } from './boat-effects.js';

export class EngineSound {
  constructor() { this.ctx = null; this.n = null; }

  get on() { return !!this.ctx; }

  /** Start (call from a user gesture's handler). */
  async start() {
    if (this.ctx) return;
    const AC = globalThis.AudioContext || globalThis.webkitAudioContext;
    if (!AC) throw new Error('this browser has no Web Audio');
    const ctx = new AC();
    const master = ctx.createGain(); master.gain.value = 0; master.connect(ctx.destination);
    const lp = ctx.createBiquadFilter(); lp.type = 'lowpass'; lp.Q.value = 0.8; lp.frequency.value = 500; lp.connect(master);
    const pulse = ctx.createGain(); pulse.gain.value = 0.75; pulse.connect(lp);
    const o1 = ctx.createOscillator(); o1.type = 'sawtooth'; o1.frequency.value = 50;
    const o2 = ctx.createOscillator(); o2.type = 'square'; o2.frequency.value = 25;
    const g2 = ctx.createGain(); g2.gain.value = 0.35;
    o1.connect(pulse); o2.connect(g2); g2.connect(pulse);
    const lfo = ctx.createOscillator(); lfo.type = 'sine'; lfo.frequency.value = 12;
    const lfoDepth = ctx.createGain(); lfoDepth.gain.value = 0.25;
    lfo.connect(lfoDepth); lfoDepth.connect(pulse.gain);
    // the water: two seconds of white noise, looped, band-passed
    const buf = ctx.createBuffer(1, 2 * ctx.sampleRate, ctx.sampleRate), data = buf.getChannelData(0);
    for (let i = 0; i < data.length; i++) data[i] = Math.random() * 2 - 1;
    const noise = ctx.createBufferSource(); noise.buffer = buf; noise.loop = true;
    const bp = ctx.createBiquadFilter(); bp.type = 'bandpass'; bp.frequency.value = 800; bp.Q.value = 0.5;
    const ng = ctx.createGain(); ng.gain.value = 0;
    noise.connect(bp); bp.connect(ng); ng.connect(ctx.destination);
    for (const s of [o1, o2, lfo, noise]) s.start();
    this.ctx = ctx;
    this.n = { master, lp, o1, o2, lfo, ng };
    // (not awaited: without the page's user activation it waits for one)
    ctx.resume().catch(() => {});
  }

  /** Follow the engine: speed rpm (0…1), load (|throttle|), the boat's speed (m/s). */
  update(rpm, load, speed) {
    if (!this.ctx) return;
    const s = engineSound(rpm, load, speed), t = this.ctx.currentTime, k = 0.06, n = this.n;
    n.o1.frequency.setTargetAtTime(s.freq, t, k);
    n.o2.frequency.setTargetAtTime(s.freq / 2, t, k);
    n.lfo.frequency.setTargetAtTime(s.freq / 4, t, k);
    n.lp.frequency.setTargetAtTime(s.cutoff, t, k);
    n.master.gain.setTargetAtTime(s.gain, t, k);
    n.ng.gain.setTargetAtTime(s.noise, t, 0.3);
  }

  stop() {
    const ctx = this.ctx;
    this.ctx = null; this.n = null;
    ctx?.close().catch(() => {});
  }
}
