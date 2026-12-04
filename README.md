# ubersdr_othr

Removes over-the-horizon radar from demodulated audio, or from an IQ stream.

An OTH radar on HF is a buzz 10–20 kHz wide at its sweep rate: 40 a second for the Russian 29B6
"Kontayner", 25 or 50 for the British one on Cyprus, a handful of rates for the Chinese "Foghorn".
In an SSB passband it is often 10 dB or more above the station you are trying to hear.

It also repeats exactly, sweep after sweep, for as long as it dwells, because its own Doppler
processing needs it to. So it can be predicted from the sweeps either side and subtracted, which
leaves what doesn't repeat: the station under it.

It works on two kinds of input:

- **Audio**: demodulated SSB or AM, mono, 8–24 kHz. One radar at a time.
- **IQ**: the complex baseband, 8–384 kHz. Every radar in the band is found and tracked on its
  own. Because the whole 10–20 kHz of each radar is visible, the lock is steadier and a little
  more comes out, and it happens ahead of any AGC.

This repository is the canceller, in C++ with no dependencies, built two ways:

- **`othr_cli`**, a command-line tool that cleans a WAV file.
- **`othr-simd.wasm` / `othr-scalar.wasm`**, a 50 KB WebAssembly module for a browser. The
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

The same nine cases through the IQ mode, cancelling on the 96 kHz IQ and then demodulating:
**+9.4 dB** on average, +7.9 at worst (from −1.9 as received).

Other results from the same recordings:

- **Lock:** about 1.0 s after a radar appears. A radar that was there in the last five minutes
  and comes back at the same rate locks in about half that.
- **Release:** about 4.5 s after it stops. From then on the output is the input, sample for sample.
- **False locks:** none on speech with noise, noise alone, two STANAG-type modems, two busy FT8
  channels and a steady carrier, with and without Opus.
- **Cost, audio:** 0.6% of one core as WebAssembly with SIMD, 0.9% without (Apple M-series,
  12 kHz audio). The worst single 1024-sample call was under 1 ms.
- **Cost, IQ:** natively, about 1–3% of one core for a 48 or 96 kHz stream with a radar in it,
  and 7% for a 384 kHz stream with two. With no radar it is a fraction of that.
- **IQ, several radars:** a 384 kHz capture of 15 m with a 50 Hz and a 40 Hz radar 70 kHz apart
  had both found, each with its own rate, place and width. Seven other 384 kHz captures with no
  radar in them (40 m, 30 m, 17 m, 12 m and 10 m, with FT8, modems and broadcast stations) gave no
  locks.

The limits of those tests: the speech was synthesised, the AGC was a model of a typical one, and
only two radar types were available (the 29B6 and one 50 Hz radar). Short bursts were tested by
keying a 29B6 recording on and off, not with a real burst radar.

## What it doesn't do

- **The first second of a burst gets through.** Lock takes about a second and the stage only
  looks half a second back, so a radar that transmits in 2-second bursts is only partly removed
  the first time. Later bursts at the same rate are caught sooner.
- **Audio: one radar at a time.** With two radars at different rates in the same passband, only
  one is tracked. IQ tracks up to three, each at least 7 kHz wide and no more than about 29 kHz.
- **Sweep rates of 15–100 a second.** Slower radars (ocean-current radars at 1–4 Hz, the Chinese
  wideband one at 10 Hz) are not tracked.
- **Audio at 8–24 kHz, IQ at 8–384 kHz.** Anything else is passed through untouched.
- **A narrow IQ stream can't say how wide a radar is.** At 24 kHz and below a radar fills the
  stream, so it is tracked on the whole of it and no width or position is reported.
- **Audio is mono.**
- **In audio it can't tell radars apart by width.** In a 2.6 kHz passband only the sweep rate is
  visible, so a 50 Hz Cyprus and a 50 Hz Foghorn look the same. In IQ the width is reported.
- **A carrier on an exact multiple of the sweep rate is treated as radar** while one is locked.

## The command-line tool

```
othr_cli [options] <in.wav> <out.wav>

  --iq           in and out are IQ (two channels, I then Q), not audio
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

With `--iq` the input is an IQ recording, a two-channel WAV with I on the left and Q on the right,
and so is the output:

```
$ othr_cli --iq 15m-384k.wav cleaned.wav
radar      1.51 s to    20.59 s   50.000 sweeps/s     +80.1 kHz from centre, 20.4 kHz wide
radar      1.51 s to    20.59 s   40.000 sweeps/s    +151.5 kHz from centre, 12.6 kHz wide
```

`--makeup` matters for audio that has been through an AGC: the AGC turned everything down for the
radar, so with the radar removed the audio is quieter by about the radar-to-signal ratio.

## The WebAssembly module

The module is freestanding. It imports nothing and exports its memory and these functions
(`othr.h` has the details):

```c
Othr  *othr_create(float sample_rate);          // audio; othr_create_ex for --fast
Othr  *othr_create_iq(float sample_rate);       // IQ
float *othr_in(Othr *);                         // write up to 4096 samples here
float *othr_out(Othr *);                        // read them back from here
float *othr_in_q(Othr *);                       // IQ: Q goes in here
float *othr_out_q(Othr *);                      //     and comes out here
int    othr_process(Othr *, int n);
void   othr_reset(Othr *);                      // a retune: forget the radar
void   othr_set(Othr *, int id, float value);   // OTHR_SET_MAKEUP
float  othr_get(Othr *, int id);                // latency, locked, rate, radars, ...
float  othr_radar(Othr *, int i, int field);    // radar i: rate, centre, width, ...
```

The output is the input delayed by `othr_get(o, OTHR_GET_LATENCY)` samples (540 ms for audio at
12 kHz, or 275 ms for one pass; 614 ms for IQ), whether or not a radar is present, so locking and
releasing don't glitch.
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

In IQ there is no analytic-signal step, and a front end does the rest: it cuts the band into
overlapping frames, finds anything over 7 kHz wide that stands 6 dB clear of the quiet part of the
band, and gives each such region a core of its own on just that slice, shifted to zero and
resampled to 24–48 kHz. Whether a region is a radar is the core's tracker's decision: a broadcast
station gets a core too, which finds nothing that repeats and does nothing. The estimates go back
into their own bins and are subtracted at full rate.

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
