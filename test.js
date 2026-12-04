// test.js -- the canceller's tests, on both WebAssembly builds.
//
//   ./build.sh && node test.js
//
// What matters here:
//
//   * **With no radar it is a delay and nothing else**: the output is the
//     input, sample for sample, latencySamples later. Not "close" -- the dry
//     path goes through no filter at all.
//   * **It finds a radar and takes it out**: a sweep repeating 40 times a
//     second over a voice-like signal is locked in about a second, measured to
//     a few hundredths of a hertz, and the voice comes out 10 dB or more
//     clearer. A sweep that is not a whole number of samples long does as well.
//   * **It lets go**: a radar that stops is released, a reset releases it at
//     once, and afterwards the output is the input again.
//   * **The two builds agree**, bit for bit, and with the native one if
//     dist/othr_cli has been built.
//   * **IQ**: the same, on a complex stream, with two radars in the band at
//     once; and a repeating signal too narrow to be a radar is not touched.
//
// These are synthetic, so they run anywhere. The measurements against real
// radars are in README.md.

const assert = require('assert');
const path = require('path');

const fs = require('fs');
const os = require('os');
const { execFileSync } = require('child_process');
const { create } = require('./loader.js');

let pass = 0;
let chain = Promise.resolve();
const t = (name, fn) => {
    chain = chain.then(async () => {
        try { await fn(); console.log('ok    ' + name); pass++; }
        catch (e) { console.log('FAIL  ' + name + '\n      ' + (e && e.stack || e)); process.exitCode = 1; }
    });
};

const RATE = 12000;
// mulberry32. Not a one-line LCG: in doubles the usual one
// loses its low bits and falls into a cycle a few hundred samples long -- noise
// that repeats 28.6 times a second, which this stage, correctly, locks on to
// and removes.
let seed = 11;
const rnd = () => {
    seed = (seed + 0x6D2B79F5) | 0;
    let z = Math.imul(seed ^ (seed >>> 15), 1 | seed);
    z = (z + Math.imul(z ^ (z >>> 7), 61 | z)) ^ z;
    return ((z ^ (z >>> 14)) >>> 0) / 2147483648 - 1;
};

// Noise through a crude band-pass (two one-pole filters), with a syllable's
// worth of amplitude movement: nothing like speech to listen to, but like it in
// the two ways that matter here -- it is in the voice band and it never repeats.
function voice(n, amp) {
    const out = new Float32Array(n);
    let lp = 0, hp = 0, prev = 0;
    for (let i = 0; i < n; i++) {
        const w = rnd();
        lp += 0.55 * (w - lp);
        hp = 0.9 * (hp + lp - prev);
        prev = lp;
        out[i] = amp * hp * (0.35 + Math.abs(Math.sin(2 * Math.PI * 2.3 * i / RATE)));
    }
    return out;
}

// A linear sweep from 300 to 2700 Hz, `rate` times a second, starting again
// exactly where it started before: an FMCW radar as SSB audio hears it.
function radar(n, rate, amp, from = 0, to = n) {
    const out = new Float32Array(n);
    const T = 1 / rate;
    for (let i = from; i < to; i++) {
        const u = ((i / RATE) % T) / T;
        out[i] = amp * Math.cos(2 * Math.PI * (300 * u * T + 0.5 * 2400 * u * u * T) + 0.4);
    }
    return out;
}

const add = (a, b) => a.map((v, i) => v + b[i]);
const power = (a, from, to) => { let s = 0; for (let i = from; i < to; i++) s += a[i] * a[i]; return s / (to - from); };
const db = (x) => 10 * Math.log10(x);

// Run `input` through a processor in callback-sized blocks; returns the output
// lined up with the input (the latency taken off), and the status at each block.
async function run(input, opts = {}, onBlock) {
    const p = await create(opts.rate || RATE, opts);
    const lat = p.latencySamples;
    const total = input.length + lat;
    const raw = new Float32Array(total + 1024);
    const bi = new Float32Array(1024), bo = new Float32Array(1024);
    const log = [];
    for (let pos = 0; pos < total; pos += 1024) {
        bi.fill(0);
        if (pos < input.length) bi.set(input.subarray(pos, Math.min(pos + 1024, input.length)));
        if (onBlock) onBlock(p, pos);
        p.process(bi, bo);
        raw.set(bo, pos);
        const s = p.status();
        log.push({ t: (pos + 1024) / (opts.rate || RATE), locked: s.locked, rateHz: s.rateHz });
    }
    return { out: raw.subarray(lat, lat + input.length), p, log, lat };
}

// Voice against everything else in the output, in dB, over [from, to).
function snr(out, v, from, to) {
    let err = 0, sig = 0;
    for (let i = from; i < to; i++) { err += (out[i] - v[i]) ** 2; sig += v[i] * v[i]; }
    return db(sig / err);
}

for (const simd of [true, false]) {
    const which = simd ? 'simd' : 'scalar';

    t(`${which}: with no radar the output is the input, delayed, exactly`, async () => {
        const n = 8 * RATE;
        const x = add(voice(n, 0.2), Float32Array.from({ length: n }, (_, i) => 0.05 * Math.sin(2 * Math.PI * 1000 * i / RATE)));
        const { out, p, log } = await run(x, { simd });
        assert.ok(p.supported);
        assert.ok(p.latencySamples > 0.4 * RATE && p.latencySamples < 0.7 * RATE, `latency ${p.latencySamples}`);
        assert.ok(log.every((l) => !l.locked), 'locked on a voice and a tone');
        for (let i = 0; i < n; i++) assert.strictEqual(out[i], x[i], `sample ${i}`);
    });

    t(`${which}: a 40 Hz radar 10 dB over a voice is found and removed`, async () => {
        const n = 12 * RATE;
        const v = voice(n, 0.05);
        const r = radar(n, 40, Math.sqrt(2 * 10 * power(v, 0, n)));
        const x = add(v, r);
        const { out, p, log } = await run(x, { simd });
        const first = log.find((l) => l.locked);
        assert.ok(first && first.t <= 1.5, `locked at ${first && first.t}`);
        const s = p.status();
        assert.ok(Math.abs(s.rateHz - 40) < 0.02, `rate ${s.rateHz}`);
        const before = snr(x, v, 3 * RATE, n), after = snr(out, v, 3 * RATE, n);
        assert.ok(before < -9 && before > -11, `before ${before}`);
        assert.ok(after > 9, `after ${after.toFixed(1)} dB`);
        assert.ok(s.reductionDb > 8, `reduction ${s.reductionDb}`);
    });

    t(`${which}: fast quality is half the delay and nearly as good`, async () => {
        const n = 12 * RATE;
        const v = voice(n, 0.05);
        const x = add(v, radar(n, 40, Math.sqrt(2 * 10 * power(v, 0, n))));
        const best = await run(x, { simd });
        const fast = await run(x, { simd, quality: 'fast' });
        assert.ok(fast.lat < 0.6 * best.lat, `${fast.lat} vs ${best.lat}`);
        assert.ok(snr(fast.out, v, 3 * RATE, n) > 8, `fast ${snr(fast.out, v, 3 * RATE, n).toFixed(1)} dB`);
    });
}

t('a sweep that is not a whole number of samples: 47.7 Hz', async () => {
    const n = 12 * RATE;
    const v = voice(n, 0.05);
    const x = add(v, radar(n, 47.7, Math.sqrt(2 * 10 * power(v, 0, n))));
    const { out, p } = await run(x);
    assert.ok(Math.abs(p.status().rateHz - 47.7) < 0.03, `rate ${p.status().rateHz}`);
    assert.ok(snr(out, v, 3 * RATE, n) > 9, `after ${snr(out, v, 3 * RATE, n).toFixed(1)} dB`);
});

t('a radar that stops is let go, and the audio is the input again', async () => {
    const n = 20 * RATE;
    const v = voice(n, 0.05);
    const x = add(v, radar(n, 50, 0.2, 0, 8 * RATE));
    const { out, log } = await run(x);
    assert.ok(log.some((l) => l.locked && l.t < 8));
    const released = log.find((l) => l.t > 8 && !l.locked);
    assert.ok(released && released.t < 8 + 6, `released at ${released && released.t}`);
    for (let i = 16 * RATE; i < n; i++) assert.strictEqual(out[i], x[i], `sample ${i}`);
});

t('a retune off a radar: the radar still in the delay line is taken out, not played', async () => {
    const n = 10 * RATE, at = 6 * RATE;
    const v = voice(n, 0.05);
    // the radar stops where the retune falls: before it one frequency, after it another
    const x = add(v, radar(n, 40, Math.sqrt(2 * 10 * power(v, 0, n)), 0, at));
    let did = false;
    const { out, p } = await run(x, {}, (pr, pos) => { if (!did && pos >= at) { did = true; pr.reset(); } });
    // the last half second before the retune was still inside the stage when it came
    const from = at - Math.floor(0.5 * RATE), to = at - Math.floor(0.05 * RATE);
    assert.ok(snr(x, v, from, to) < -9);
    assert.ok(snr(out, v, from, to) > 8, `tail ${snr(out, v, from, to).toFixed(1)} dB`);
    assert.strictEqual(p.status().locked, false);
    for (let i = at + 4 * RATE; i < n; i++) assert.strictEqual(out[i], x[i], `sample ${i}`);
});

t('when the radar goes, none is put into the audio that follows', async () => {
    // The comb is built from the sweeps just past, and the weights from a
    // second of evidence: left alone, both go on subtracting a radar that is
    // no longer there, which adds one. Whether or not anybody says so, and
    // whenever they say it.
    const n = 10 * RATE, at = 6 * RATE;
    const v = voice(n, 0.05);
    const r = radar(n, 40, Math.sqrt(2 * 10 * power(v, 0, n)), 0, at);
    const x = add(v, r);
    const radarP = power(r, at - RATE, at);
    for (const when of [null, 0, 1024, 3072]) {
        let did = when === null;
        const { out } = await run(x, {}, (pr, pos) => { if (!did && pos >= at + when) { did = true; pr.reset(); } });
        let err = 0;
        for (let i = at; i < at + Math.floor(0.3 * RATE); i++) err += (out[i] - x[i]) ** 2;
        const added = db(err / Math.floor(0.3 * RATE) / radarP);
        assert.ok(added < -12, `reset ${when === null ? 'never' : `${when} samples after`}: ${added.toFixed(1)} dB of radar added`);
    }
});

t('a retune within a radar: it is taken back in under a second', async () => {
    const n = 10 * RATE, at = 5 * RATE;
    const v = voice(n, 0.05);
    const x = add(v, radar(n, 40, Math.sqrt(2 * 10 * power(v, 0, n))));
    let did = false;
    const { log } = await run(x, {}, (pr, pos) => { if (!did && pos >= at) { did = true; pr.reset(); } });
    const back = log.find((l) => l.t > at / RATE + 0.1 && l.locked);
    assert.ok(back && back.t - at / RATE < 1.0, `back after ${back && (back.t - at / RATE).toFixed(2)} s`);
});

t('a reset lets go at once', async () => {
    const n = 8 * RATE;
    const x = add(voice(n, 0.05), radar(n, 40, 0.2));
    let wasLocked = false, after = null;
    await run(x, {}, (p, pos) => {
        if (after === null && pos >= 4 * RATE) { wasLocked = p.status().locked; p.reset(); after = p.status().locked; }
    });
    assert.strictEqual(wasLocked, true);
    assert.strictEqual(after, false);
});

t('restore level brings the output back up to the input', async () => {
    const n = 12 * RATE;
    const v = voice(n, 0.05);
    const x = add(v, radar(n, 40, Math.sqrt(2 * 10 * power(v, 0, n))));
    const plain = await run(x);
    const made = await run(x, {}, (p, pos) => { if (pos === 0) p.setMakeup(true); });
    const inP = power(x, 6 * RATE, n);
    assert.ok(db(power(plain.out, 6 * RATE, n) / inP) < -8, 'the radar was most of the level');
    assert.ok(Math.abs(db(power(made.out, 6 * RATE, n) / inP)) < 1.5, `made up to ${db(power(made.out, 6 * RATE, n) / inP).toFixed(1)} dB`);
    assert.ok(made.p.status().makeupDb > 8);
});

t('a rate it cannot run at passes the audio through and says so', async () => {
    const x = voice(4096, 0.1);
    const p = await create(48000);
    const out = new Float32Array(x.length);
    p.process(x, out);
    assert.strictEqual(p.supported, false);
    assert.deepStrictEqual(Array.from(out), Array.from(x));
});

t('the two builds, and the native one, agree bit for bit', async () => {
    const n = 10 * RATE;
    const v = voice(n, 0.05);
    const x = add(v, radar(n, 47.7, 0.25));
    const a = await run(x, { simd: true });
    const b = await run(x, { simd: false });
    assert.deepStrictEqual(Array.from(a.out), Array.from(b.out));
    const cli = path.join(__dirname, 'dist', 'othr_cli');
    if (!fs.existsSync(cli)) { console.log('      (no dist/othr_cli: native build not compared)'); return; }
    const fin = path.join(os.tmpdir(), `othr-test-${process.pid}.in`), fout = fin + '.out';
    fs.writeFileSync(fin, Buffer.from(x.buffer));
    execFileSync(cli, ['--raw', String(RATE), '--quiet', fin, fout]);
    const nb = fs.readFileSync(fout);
    fs.unlinkSync(fin); fs.unlinkSync(fout);
    assert.deepStrictEqual(Array.from(new Float32Array(nb.buffer, nb.byteOffset, nb.length >> 2)), Array.from(a.out));
});

// ── IQ ───────────────────────────────────────────────────────────────────────

const IQ_RATE = 48000;

// Complex noise, flat across the band.
function iqNoise(n, amp) {
    const i = new Float32Array(n), q = new Float32Array(n);
    for (let k = 0; k < n; k++) { i[k] = amp * rnd(); q[k] = amp * rnd(); }
    return { i, q };
}

// A sweep `width` Hz wide about `centre`, `rate` times a second: an FMCW radar
// as an IQ stream sees it.
function iqRadar(n, rate, centre, width, amp, from = 0, to = n) {
    const i = new Float32Array(n), q = new Float32Array(n);
    const T = 1 / rate;
    for (let k = from; k < to; k++) {
        const t = k / IQ_RATE, u = (t % T) / T;
        const ph = 2 * Math.PI * (centre * t + (-width / 2) * u * T + 0.5 * width * u * u * T);
        i[k] = amp * Math.cos(ph);
        q[k] = amp * Math.sin(ph);
    }
    return { i, q };
}

const iqAdd = (a, b) => ({ i: add(a.i, b.i), q: add(a.q, b.q) });

async function runIQ(x, opts = {}) {
    const p = await create(IQ_RATE, { ...opts, iq: true });
    const lat = p.latencySamples, n = x.i.length, total = n + lat;
    const oi = new Float32Array(total + 1024), oq = new Float32Array(total + 1024);
    const bi = new Float32Array(1024), bq = new Float32Array(1024), bo = new Float32Array(1024), bp = new Float32Array(1024);
    const log = [];
    for (let pos = 0; pos < total; pos += 1024) {
        bi.fill(0); bq.fill(0);
        if (pos < n) { bi.set(x.i.subarray(pos, Math.min(pos + 1024, n))); bq.set(x.q.subarray(pos, Math.min(pos + 1024, n))); }
        p.processIQ(bi, bq, bo, bp);
        oi.set(bo, pos); oq.set(bp, pos);
        log.push({ t: (pos + 1024) / IQ_RATE, radars: p.status().radars });
    }
    return { i: oi.subarray(lat, lat + n), q: oq.subarray(lat, lat + n), p, log };
}

// What is left that should not be there, against what should: `clean` is the
// stream without the radars.
function iqSnr(out, clean, from, to) {
    let err = 0, sig = 0;
    for (let k = from; k < to; k++) {
        err += (out.i[k] - clean.i[k]) ** 2 + (out.q[k] - clean.q[k]) ** 2;
        sig += clean.i[k] ** 2 + clean.q[k] ** 2;
    }
    return db(sig / err);
}

t('IQ: with no radar the output is the input, delayed, exactly', async () => {
    const n = 6 * IQ_RATE;
    const x = iqNoise(n, 0.1);
    const { i, q, p, log } = await runIQ(x);
    assert.ok(p.supported && p.latencySamples > 0.4 * IQ_RATE && p.latencySamples < 0.8 * IQ_RATE, `latency ${p.latencySamples}`);
    assert.ok(log.every((l) => l.radars.length === 0));
    for (let k = 0; k < n; k++) { assert.strictEqual(i[k], x.i[k], `I ${k}`); assert.strictEqual(q[k], x.q[k], `Q ${k}`); }
});

t('IQ: two radars at once, each found where it is and removed', async () => {
    const n = 10 * IQ_RATE;
    const clean = iqNoise(n, 0.02);
    // each about 14 dB over the noise in its own band
    const x = iqAdd(iqAdd(clean, iqRadar(n, 40, 8000, 12000, 0.07)), iqRadar(n, 50, -11000, 10000, 0.07));
    const { i, q, p, log } = await runIQ(x);
    const r = p.status().radars.slice().sort((a, b) => a.centreHz - b.centreHz);
    assert.strictEqual(r.length, 2, JSON.stringify(r));
    assert.ok(Math.abs(r[0].rateHz - 50) < 0.03 && Math.abs(r[0].centreHz + 11000) < 1500, JSON.stringify(r[0]));
    assert.ok(Math.abs(r[1].rateHz - 40) < 0.03 && Math.abs(r[1].centreHz - 8000) < 1500, JSON.stringify(r[1]));
    assert.ok(r[0].widthHz > 7000 && r[0].widthHz < 13000 && r[1].widthHz > 9000 && r[1].widthHz < 15000, JSON.stringify(r));
    const first = log.find((l) => l.radars.length === 2);
    assert.ok(first && first.t <= 2.5, `both locked at ${first && first.t}`);
    const before = iqSnr(x, clean, 4 * IQ_RATE, n), after = iqSnr({ i, q }, clean, 4 * IQ_RATE, n);
    assert.ok(before < -10, `before ${before}`);
    assert.ok(after > 3 && after - before > 14, `after ${after.toFixed(1)} dB, from ${before.toFixed(1)}`);
});

t('IQ: a signal too narrow to be a radar is left alone', async () => {
    const n = 6 * IQ_RATE;
    // repeats 40 times a second, but 4 kHz wide: a data mode, not a radar
    const x = iqAdd(iqNoise(n, 0.02), iqRadar(n, 40, 5000, 4000, 0.07));
    const { i, p } = await runIQ(x);
    assert.strictEqual(p.status().locks, 0);
    for (let k = 0; k < n; k++) assert.strictEqual(i[k], x.i[k], `I ${k}`);
});

t('IQ: the two builds agree bit for bit', async () => {
    const n = 6 * IQ_RATE;
    const x = iqAdd(iqNoise(n, 0.02), iqRadar(n, 40, 3000, 12000, 0.07));
    const a = await runIQ(x, { simd: true }), b = await runIQ(x, { simd: false });
    assert.deepStrictEqual(Array.from(a.i), Array.from(b.i));
    assert.deepStrictEqual(Array.from(a.q), Array.from(b.q));
});

t('IQ at 12 kHz: a radar that fills the whole stream is still found and removed', async () => {
    // The default IQ mode. A radar is wider than this stream, so there is no
    // part of the band without it to measure it against.
    const fs = 12000, n = 10 * fs;
    const ci = new Float32Array(n), cq = new Float32Array(n), i = new Float32Array(n), q = new Float32Array(n);
    for (let k = 0; k < n; k++) {
        ci[k] = 0.02 * rnd(); cq[k] = 0.02 * rnd();
        const tt = k / fs, u = (tt % 0.025) / 0.025;
        const ph = 2 * Math.PI * (-5700 * u * 0.025 + 0.5 * 11400 * u * u * 0.025);
        i[k] = ci[k] + 0.07 * Math.cos(ph); q[k] = cq[k] + 0.07 * Math.sin(ph);
    }
    const p = await create(fs, { iq: true });
    const lat = p.latencySamples, total = n + lat;
    const oi = new Float32Array(total + 1024), oq = new Float32Array(total + 1024);
    const bi = new Float32Array(1024), bq = new Float32Array(1024), bo = new Float32Array(1024), bp = new Float32Array(1024);
    let lockedAt = null;
    for (let pos = 0; pos < total; pos += 1024) {
        bi.fill(0); bq.fill(0);
        if (pos < n) { bi.set(i.subarray(pos, Math.min(pos + 1024, n))); bq.set(q.subarray(pos, Math.min(pos + 1024, n))); }
        p.processIQ(bi, bq, bo, bp);
        oi.set(bo, pos); oq.set(bp, pos);
        if (lockedAt === null && p.status().radars.length) lockedAt = (pos + 1024) / fs;
    }
    assert.ok(lockedAt !== null && lockedAt <= 2, `locked at ${lockedAt}`);
    let before = 0, after = 0;
    for (let k = 4 * fs; k < 9 * fs; k++) {
        before += (i[k] - ci[k]) ** 2 + (q[k] - cq[k]) ** 2;
        after += (oi[k + lat] - ci[k]) ** 2 + (oq[k + lat] - cq[k]) ** 2;
    }
    assert.ok(db(before / after) > 15, `radar down ${db(before / after).toFixed(1)} dB`);
});

t('IQ at 12 kHz: with no radar the output is still the input, delayed, exactly', async () => {
    const fs = 12000, n = 5 * fs;
    const i = new Float32Array(n), q = new Float32Array(n);
    for (let k = 0; k < n; k++) { i[k] = 0.1 * rnd(); q[k] = 0.1 * rnd(); }
    const p = await create(fs, { iq: true });
    const lat = p.latencySamples;
    const pad = (a) => { const b = new Float32Array(n + lat); b.set(a); return b; };
    const oi = new Float32Array(n + lat), oq = new Float32Array(n + lat);
    p.processIQ(pad(i), pad(q), oi, oq);
    assert.strictEqual(p.status().locks, 0);
    for (let k = 0; k < n; k++) assert.strictEqual(oi[k + lat], i[k], `I ${k}`);
});

chain.then(() => console.log(`\n${pass} passed`));
