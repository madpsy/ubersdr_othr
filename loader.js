// loader.js -- the WebAssembly module under node, for test.js and bench.js.
// A page wants the same few calls; UberSDR's is static/v2/src/lib/othr/processor.js.

'use strict';

const fs = require('fs');
const path = require('path');

const GET = { latency: 0, locked: 1, rateHz: 2, score: 3, inPower: 4, outPower: 5, lockedS: 6, supported: 7, gain: 8, locks: 9 };

/** opts.simd (default true), opts.quality 'best' | 'fast', opts.iq for an IQ stream. */
async function create(rate, opts = {}) {
    const file = path.join(__dirname, 'dist', opts.simd === false ? 'othr-scalar.wasm' : 'othr-simd.wasm');
    const { instance } = await WebAssembly.instantiate(fs.readFileSync(file), {});
    const x = instance.exports;
    const h = (opts.iq ? x.othr_create_iq_ex : x.othr_create_ex)(rate, 0.2, 1, 8, opts.quality === 'fast' ? 1 : 2);
    if (!h) throw new Error('out of memory');
    const inPtr = x.othr_in(h), outPtr = x.othr_out(h), inQ = x.othr_in_q(h), outQ = x.othr_out_q(h);
    const get = (id) => x.othr_get(h, id);
    const supported = get(GET.supported) > 0;
    return {
        abi: x.othr_abi(),
        supported,
        latencySamples: supported ? get(GET.latency) : 0,
        process(input, output) {
            for (let pos = 0; pos < input.length; pos += 4096) {
                const n = Math.min(4096, input.length - pos);
                new Float32Array(x.memory.buffer).set(input.subarray(pos, pos + n), inPtr >> 2);
                x.othr_process(h, n);
                output.set(new Float32Array(x.memory.buffer, outPtr, n), pos);
            }
        },
        /** IQ: I and Q in, I and Q out. */
        processIQ(i, q, oi, oq) {
            for (let pos = 0; pos < i.length; pos += 4096) {
                const n = Math.min(4096, i.length - pos);
                const mem = new Float32Array(x.memory.buffer);
                mem.set(i.subarray(pos, pos + n), inPtr >> 2);
                mem.set(q.subarray(pos, pos + n), inQ >> 2);
                x.othr_process(h, n);
                oi.set(new Float32Array(x.memory.buffer, outPtr, n), pos);
                oq.set(new Float32Array(x.memory.buffer, outQ, n), pos);
            }
        },
        reset() { x.othr_reset(h); },
        setMakeup(on) { x.othr_set(h, 0, on ? 1 : 0); },
        status() {
            const pin = get(GET.inPower), pout = get(GET.outPower), locked = get(GET.locked) > 0;
            return {
                supported, locked, rateHz: get(GET.rateHz), score: get(GET.score),
                reductionDb: locked && pin > 0 && pout > 0 ? Math.max(0, 10 * Math.log10(pin / pout)) : 0,
                lockedS: get(GET.lockedS), makeupDb: 20 * Math.log10(Math.max(1, get(GET.gain))), locks: get(GET.locks),
                // Every radar being tracked: one at most in audio, several in IQ,
                // where each also has a place in the band and a width.
                radars: Array.from({ length: get(10) }, (_, i) => ({
                    rateHz: x.othr_radar(h, i, 0), score: x.othr_radar(h, i, 1), lockedS: x.othr_radar(h, i, 2),
                    centreHz: x.othr_radar(h, i, 3), widthHz: x.othr_radar(h, i, 4),
                })),
            };
        },
    };
}

module.exports = { create };
