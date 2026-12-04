// bench.js -- what the WebAssembly builds cost, on a file.
//
//   ./build.sh && node bench.js <in.f32> [rate] [best|fast]
//
// <in.f32> is raw mono float32 (othr_cli --raw writes and reads the same).
// Prints, for each build, the time taken as a share of one core and the worst
// single 1024-sample call, which is what an audio callback would feel.

'use strict';

const fs = require('fs');
const { create } = require('./loader.js');

async function run(simd, rate, input, quality) {
    const p = await create(rate, { simd, quality });
    const bi = new Float32Array(1024), bo = new Float32Array(1024);
    let worst = 0;
    const t0 = process.hrtime.bigint();
    for (let pos = 0; pos < input.length; pos += 1024) {
        bi.fill(0);
        bi.set(input.subarray(pos, Math.min(pos + 1024, input.length)));
        const b0 = process.hrtime.bigint();
        p.process(bi, bo);
        worst = Math.max(worst, Number(process.hrtime.bigint() - b0) / 1e6);
    }
    return { secs: Number(process.hrtime.bigint() - t0) / 1e9, worst, status: p.status() };
}

(async () => {
    const [file, rateArg, quality] = process.argv.slice(2);
    if (!file) { console.error('usage: node bench.js <in.f32> [rate=12000] [best|fast]'); process.exit(2); }
    const rate = Number(rateArg) || 12000;
    const buf = fs.readFileSync(file);
    const input = new Float32Array(buf.buffer, buf.byteOffset, buf.length >> 2);
    for (const simd of [true, false]) {
        await run(simd, rate, input, quality); // warm the engine's compiler
        const r = await run(simd, rate, input, quality);
        console.log(`${simd ? 'simd  ' : 'scalar'}  ${(100 * r.secs / (input.length / rate)).toFixed(2)}% of one core`
            + `  worst 1024-sample call ${r.worst.toFixed(2)} ms (${(1000 * 1024 / rate).toFixed(0)} ms of audio)`
            + (r.status.locked ? `  locked at ${r.status.rateHz.toFixed(3)} Hz` : '  not locked'));
    }
})();
