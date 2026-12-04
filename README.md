# ubersdr_othr

Removes over-the-horizon radar from demodulated audio.

An OTH radar on HF is a buzz 10–20 kHz wide at its sweep rate: 40 a second for the Russian 29B6
"Kontayner", 25 or 50 for the British one on Cyprus, a handful of rates for the Chinese "Foghorn".
In an SSB passband it is often 10 dB or more above the station you are trying to hear.

It also repeats exactly, sweep after sweep, for as long as it dwells, because its own Doppler
processing needs it to. So it can be predicted from the sweeps either side and subtracted, which
leaves what doesn't repeat: the station under it.

This repository is the canceller, in C++ with no dependencies, built two ways:

- **`othr_cli`**, a command-line tool that cleans a WAV file.
- **`othr-simd.wasm` / `othr-scalar.wasm`**, a 32 KB WebAssembly module for a browser. The
  [UberSDR](https://github.com/madpsy/ka9q_ubersdr) web client runs it ahead of its noise reduction.

Builds of both are on the [latest release](https://github.com/madpsy/ubersdr_othr/releases/tag/latest).

## What it does to real radars

Speech 10 dB over the noise floor was placed under recordings of three radars, demodulated to
12 kHz USB audio (200–2800 Hz) and passed through an AGC, as a receiver would deliver it. The
figure is the voice against everything else left in the audio, in dB.

| Radar | Radar covers | As received | Cleaned | Cleaned, `--fast` | Cleaned, after 48 kbps Opus |
|---|---|---|---|---|---|
| 29B6, strong | whole passband | −8.6 | +7.6 | +7.7 | +6.7 |
| | lower half | −4.1 | +8.6 | +8.2 | +8.1 |
| | upper half | −4.4 | +9.0 | +8.8 | +8.3 |
| 50 Hz radar | whole passband | −2.4 | +8.1 | +7.9 | +7.6 |
| | lower half | +0.7 | +7.6 | +7.3 | +7.3 |
| | upper half | +0.7 | +9.1 | +8.9 | +8.7 |
| 29B6, weak | whole passband | −1.9 | +9.4 | +8.8 | +9.0 |
| | lower half | +3.4 | +8.5 | +8.1 | +8.3 |
| | upper half | +3.0 | +10.6 | +10.1 | +10.2 |
| **Mean** | | **−1.5** | **+8.7** | **+8.4** | **+8.2** |

With the radar gone entirely and only the noise floor left, the same measurement gives about +11.

Other results from the same recordings:

- **Lock:** about 1.0 s after a radar appears. A radar that was there in the last five minutes
  and comes back at the same rate locks in about half that.
- **Release:** about 4.5 s after it stops. From then on the output is the input, sample for sample.
- **False locks:** none on speech with noise, noise alone, two STANAG-type modems, two busy FT8
  channels and a steady carrier, with and without Opus.
- **Cost:** 0.6% of one core as WebAssembly with SIMD, 0.9% without (Apple M-series, 12 kHz
  audio). The worst single 1024-sample call was under 1 ms.

The limits of those tests: the speech was synthesised, the AGC was a model of a typical one, and
only two radar types were available (the 29B6 and one 50 Hz radar). Short bursts were tested by
keying a 29B6 recording on and off, not with a real burst radar.

## What it doesn't do

- **The first second of a burst gets through.** Lock takes about a second and the stage only
  looks half a second back, so a radar that transmits in 2-second bursts is only partly removed
  the first time. Later bursts at the same rate are caught sooner.
- **One radar at a time.** With two radars at different rates in the same passband, only one is
  tracked.
- **Sweep rates of 15–100 a second.** Slower radars (ocean-current radars at 1–4 Hz, the Chinese
  wideband one at 10 Hz) are not tracked.
- **Audio at 8–24 kHz.** Anything else is passed through untouched; resample it first.
- **Mono.**
- **It can't tell radars apart by width.** In a 2.6 kHz passband only the sweep rate is visible,
  so a 50 Hz Cyprus and a 50 Hz Foghorn look the same.
- **A carrier on an exact multiple of the sweep rate is treated as radar** while one is locked.

## The command-line tool

```
othr_cli [options] <in.wav> <out.wav>

  --fast         one pass: half the delay, a little less taken out
  --makeup       bring the level back up once the radar is out
  --raw RATE     in and out are raw mono float32 at RATE Hz
  --quiet        do not report what was found
  --bench        print the time taken
  --status FILE  one line per block: time locked rate score
```

The input is demodulated audio (SSB or AM, as you would listen to it): 16- or 24-bit PCM or
32-bit float WAV. The first channel is used. The output is the same format, mono, and lines up
with the input. Use `-` as the output to only report what was found:

```
$ othr_cli recording.wav -
radar      1.02 s to    34.47 s   40.000 sweeps/s
radar present for 33.5 of 50.0 s; the stage adds 540 ms of delay when run live
```

`--makeup` matters for audio that has been through an AGC: the AGC turned everything down for the
radar, so with the radar removed the audio is quieter by about the radar-to-signal ratio.

## The WebAssembly module

The module is freestanding. It imports nothing and exports its memory and these functions
(`othr.h` has the details):

```c
Othr  *othr_create(float sample_rate);          // or othr_create_ex, for --fast
float *othr_in(Othr *);                         // write up to 4096 samples here
float *othr_out(Othr *);                        // read them back from here
int    othr_process(Othr *, int n);
void   othr_reset(Othr *);                      // a retune: forget the radar
void   othr_set(Othr *, int id, float value);   // OTHR_SET_MAKEUP
float  othr_get(Othr *, int id);                // latency, locked, rate, ...
```

The output is the input delayed by `othr_get(o, OTHR_GET_LATENCY)` samples (540 ms at 12 kHz, or
275 ms for one pass), whether or not a radar is present, so locking and releasing don't glitch.
An instance is never freed: make a new instance of the module for a new stream.

`loader.js` is a complete example under node. `othr-wasm.js` in the release is both builds as
base64 in a JS module, for a page that would sooner bundle them than serve them.

## How it works

`othr.cpp` opens with the full description. In short:

1. **Analytic signal.** The Doppler shift on the radar is a phase turn per sweep, which only a
   complex signal can carry.
2. **Tracker.** Every quarter second it looks for autocorrelation that is high at one lag and its
   multiples and low everywhere between, in the whole passband and in four slices of it. The
   second half of that test is what rejects voiced speech and data modes.
3. **Comb.** Each sample of radar is estimated as the mean of the samples 1 to 8 sweeps before and
   up to 0.2 s after, each turned back by the Doppler phase. The sweep length is measured to a
   fraction of a sample and read through a windowed-sinc interpolator.
4. **Weights.** In each time-frequency cell the estimate is scaled by how well it explains the
   audio there over the last second. This is what leaves the half of a passband the radar doesn't
   reach alone.
5. **Second pass.** The weighted estimate is nearly pure radar, so a comb over it is cleaner than
   one over the audio. That is what gets subtracted.

The output is the input, delayed, minus the estimate. Nothing but the estimate goes through any
filter.

## Building

```
./build.sh               # everything this machine can build, into dist/
./build.sh --test        # and run the tests
./build.sh --cross       # also the arm64 Linux tool, on an x86-64 Linux host
./build.sh --publish     # upload dist/ to the rolling "latest" release (asks first)
```

- **The tool** needs any C++17 compiler. On Linux it is linked statically.
- **The WebAssembly modules** need `clang++` with a wasm32 target, `wasm-ld` and `node`
  (`apt-get install clang lld nodejs`). Apple's clang has no wasm32 target; without one the
  WebAssembly build is skipped. There's no emscripten and no libc.
- **Publishing** needs the GitHub CLI, logged in. It uploads whatever release files are in
  `dist/`, so a second machine can add its own tool with `./build.sh --native --publish`.

`test.js` runs synthetic radars through both WebAssembly builds and checks they agree bit for bit
with each other and with the native tool. `bench.js` times them.

## Licence

GPL-3.0, as UberSDR is. See `LICENSE`.
