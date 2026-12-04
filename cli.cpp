/*
 * cli.cpp - the canceller on a file. Not part of the WebAssembly module.
 *
 *   othr_cli [options] <in> <out>
 *
 * <in> is demodulated audio: a WAV file (16- or 24-bit PCM or 32-bit float;
 * the first channel is used), or with --raw RATE, headerless mono float32.
 * <out> is written in the same form, mono, and lined up with the input: the
 * stage's delay is taken off. Use - for <out> to write nothing.
 *
 * With --iq, <in> is an IQ recording instead: a two-channel WAV, I then Q, at
 * up to 384 kHz (raw: interleaved float32 pairs). Every radar in the band is
 * found and removed, and <out> is IQ again.
 *
 * What it found goes to stderr: each radar locked and let go, with its rate.
 *
 *   --iq            <in> and <out> are IQ, not audio
 *   --raw RATE      <in> and <out> are raw mono float32 at RATE Hz
 *   --fast          one pass instead of two: half the delay, a little less out
 *   --makeup        bring the level back up once the radar is out
 *   --quiet         say nothing
 *   --bench         print the time taken
 *   --status FILE   one line per block: time locked rate score
 *
 * and for experiments (the defaults are what the page uses):
 *   --lookahead S   seconds of future the comb may use (0.2)
 *   --ahead N       frames of future the weights may use (1)
 *   --past N        past sweeps in the template (8)
 *   --reset-at S    call othr_reset S seconds in, as a retune does
 *   --block N       samples per call (1024)
 */
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

#include "othr.h"

namespace {

struct Audio {
    float rate = 0;
    int bits = 16;      /* 16, 24 or 32 (float) */
    std::vector<float> x;
    std::vector<float> q; /* the second channel, if there is one */
};

uint32_t le32(const unsigned char *p) { return p[0] | p[1] << 8 | p[2] << 16 | (uint32_t)p[3] << 24; }
uint16_t le16(const unsigned char *p) { return (uint16_t)(p[0] | p[1] << 8); }

bool read_all(const char *path, std::vector<unsigned char> &buf) {
    FILE *f = fopen(path, "rb");
    if (!f) { perror(path); return false; }
    unsigned char tmp[65536];
    size_t n;
    while ((n = fread(tmp, 1, sizeof tmp, f)) > 0) buf.insert(buf.end(), tmp, tmp + n);
    fclose(f);
    return true;
}

bool read_wav(const char *path, Audio &a) {
    std::vector<unsigned char> b;
    if (!read_all(path, b)) return false;
    if (b.size() < 12 || memcmp(b.data(), "RIFF", 4) || memcmp(b.data() + 8, "WAVE", 4)) {
        fprintf(stderr, "%s: not a WAV file (use --raw RATE for raw float32)\n", path);
        return false;
    }
    int fmt = 0, ch = 0, bits = 0;
    size_t pos = 12;
    while (pos + 8 <= b.size()) {
        const uint32_t len = le32(&b[pos + 4]);
        const unsigned char *d = &b[pos + 8];
        size_t have = b.size() - pos - 8;
        if (len < have) have = len;
        if (!memcmp(&b[pos], "fmt ", 4) && have >= 16) {
            fmt = le16(d);
            ch = le16(d + 2);
            a.rate = (float)le32(d + 4);
            bits = le16(d + 14);
            if (fmt == 0xFFFE && have >= 26) fmt = le16(d + 24); /* extensible: the real format */
        } else if (!memcmp(&b[pos], "data", 4)) {
            if (!ch || !((fmt == 1 && (bits == 16 || bits == 24)) || (fmt == 3 && bits == 32))) {
                fprintf(stderr, "%s: only 16/24-bit PCM and 32-bit float WAV are read\n", path);
                return false;
            }
            const int bytes = bits / 8;
            const size_t frames = have / ((size_t)bytes * ch);
            a.bits = bits;
            auto sample = [&](const unsigned char *s) -> float {
                if (fmt == 3) { float v; memcpy(&v, s, 4); return v; }
                if (bits == 16) return (int16_t)le16(s) / 32768.0f;
                return (int32_t)((uint32_t)s[0] << 8 | (uint32_t)s[1] << 16 | (uint32_t)s[2] << 24) / 2147483648.0f;
            };
            a.x.resize(frames);
            if (ch >= 2) a.q.resize(frames);
            for (size_t i = 0; i < frames; i++) {
                const unsigned char *s = d + i * (size_t)bytes * ch;
                a.x[i] = sample(s);
                if (ch >= 2) a.q[i] = sample(s + bytes);
            }
            return true;
        }
        pos += 8 + (size_t)len + (len & 1);
    }
    fprintf(stderr, "%s: no audio in it\n", path);
    return false;
}

bool write_wav(const char *path, const float *x, const float *q, size_t n, float rate, int bits) {
    FILE *f = fopen(path, "wb");
    if (!f) { perror(path); return false; }
    const int bytes = bits / 8, ch = q ? 2 : 1;
    const uint32_t data = (uint32_t)(n * bytes * ch), r = (uint32_t)rate;
    unsigned char h[44] = {'R', 'I', 'F', 'F', 0, 0, 0, 0, 'W', 'A', 'V', 'E', 'f', 'm', 't', ' ', 16, 0, 0, 0};
    auto p32 = [&](int o, uint32_t v) {
        h[o] = (unsigned char)(v & 255);
        h[o + 1] = (unsigned char)(v >> 8 & 255);
        h[o + 2] = (unsigned char)(v >> 16 & 255);
        h[o + 3] = (unsigned char)(v >> 24);
    };
    p32(4, 36 + data);
    h[20] = bits == 32 ? 3 : 1;
    h[22] = (unsigned char)ch;
    p32(24, r);
    p32(28, r * bytes * ch);
    h[32] = (unsigned char)(bytes * ch);
    h[34] = (unsigned char)bits;
    memcpy(h + 36, "data", 4);
    p32(40, data);
    fwrite(h, 1, 44, f);
    std::vector<unsigned char> out(n * bytes * ch);
    for (size_t k = 0; k < n * ch; k++) {
        const float xv = ch == 2 ? (k & 1 ? q[k / 2] : x[k / 2]) : x[k];
        unsigned char *d = &out[k * bytes];
        if (bits == 32) { memcpy(d, &xv, 4); continue; }
        const float v = xv < -1 ? -1 : xv > 1 ? 1 : xv;
        if (bits == 16) {
            const int s = (int)(v * 32767.0f + (v >= 0 ? 0.5f : -0.5f));
            d[0] = (unsigned char)(s & 255);
            d[1] = (unsigned char)(s >> 8 & 255);
        } else {
            const int s = (int)(v * 8388607.0f + (v >= 0 ? 0.5f : -0.5f));
            d[0] = (unsigned char)(s & 255);
            d[1] = (unsigned char)(s >> 8 & 255);
            d[2] = (unsigned char)(s >> 16 & 255);
        }
    }
    fwrite(out.data(), 1, out.size(), f);
    fclose(f);
    return true;
}

void usage() {
    fprintf(stderr,
            "usage: othr_cli [options] <in.wav> <out.wav>\n"
            "  cancels over-the-horizon radar in demodulated (SSB/AM) audio, 8-24 kHz,\n"
            "  or with --iq in an IQ recording (two channels, I and Q), 8-384 kHz\n"
            "  --iq           in and out are IQ\n"
            "  --raw RATE     in and out are raw mono float32 at RATE Hz\n"
            "  --fast         one pass: half the delay, a little less taken out\n"
            "  --makeup       bring the level back up once the radar is out\n"
            "  --quiet        do not report what was found\n"
            "  --bench        print the time taken\n"
            "  --status FILE  one line per block: time locked rate score\n"
            "  --lookahead S  --ahead N  --past N  --block N   (experiments)\n"
            "  use - for <out> to write nothing\n");
}

} // namespace

int main(int argc, char **argv) {
    float lookahead = 0.2f, raw = 0;
    int ahead = 1, past = 8, passes = 2, block = 1024, makeup = 0, bench = 0, quiet = 0, iq = 0;
    const char *status = 0, *inPath = 0, *outPath = 0;
    double resetAt = -1; /* --reset-at SEC: othr_reset part-way through, as a retune does */
    for (int i = 1; i < argc; i++) {
        const char *a = argv[i];
        const bool more = i + 1 < argc;
        if (!strcmp(a, "--lookahead") && more) lookahead = (float)atof(argv[++i]);
        else if (!strcmp(a, "--ahead") && more) ahead = atoi(argv[++i]);
        else if (!strcmp(a, "--past") && more) past = atoi(argv[++i]);
        else if (!strcmp(a, "--passes") && more) passes = atoi(argv[++i]);
        else if (!strcmp(a, "--block") && more) block = atoi(argv[++i]);
        else if (!strcmp(a, "--status") && more) status = argv[++i];
        else if (!strcmp(a, "--raw") && more) raw = (float)atof(argv[++i]);
        else if (!strcmp(a, "--reset-at") && more) resetAt = atof(argv[++i]);
        else if (!strcmp(a, "--fast")) passes = 1;
        else if (!strcmp(a, "--iq")) iq = 1;
        else if (!strcmp(a, "--makeup")) makeup = 1;
        else if (!strcmp(a, "--bench")) bench = 1;
        else if (!strcmp(a, "--quiet")) quiet = 1;
        else if (!strcmp(a, "-h") || !strcmp(a, "--help")) { usage(); return 0; }
        else if (a[0] == '-' && a[1]) { fprintf(stderr, "unknown option %s\n", a); usage(); return 2; }
        else if (!inPath) inPath = a;
        else if (!outPath) outPath = a;
        else { usage(); return 2; }
    }
    if (!inPath || !outPath) { usage(); return 2; }
    if (block < 1 || block > OTHR_MAX_BLOCK) { fprintf(stderr, "--block must be 1..%d\n", OTHR_MAX_BLOCK); return 2; }

    Audio in;
    if (raw > 0) {
        std::vector<unsigned char> b;
        if (!read_all(inPath, b)) return 1;
        in.rate = raw;
        in.bits = 32;
        if (iq) {
            const size_t n = b.size() / 8;
            in.x.resize(n);
            in.q.resize(n);
            for (size_t i = 0; i < n; i++) {
                memcpy(&in.x[i], &b[i * 8], 4);
                memcpy(&in.q[i], &b[i * 8 + 4], 4);
            }
        } else {
            in.x.resize(b.size() / 4);
            memcpy(in.x.data(), b.data(), in.x.size() * 4);
        }
    } else if (!read_wav(inPath, in)) {
        return 1;
    }
    const float fs = in.rate;
    if (iq && in.q.size() != in.x.size()) {
        fprintf(stderr, "%s: --iq needs two channels, I and Q\n", inPath);
        return 1;
    }

    Othr *o = iq ? othr_create_iq_ex(fs, lookahead, ahead, past, passes) : othr_create_ex(fs, lookahead, ahead, past, passes);
    if (!o) { fprintf(stderr, "out of memory\n"); return 1; }
    if (othr_get(o, OTHR_GET_SUPPORTED) == 0) {
        fprintf(stderr, iq ? "%s: %.0f Hz; IQ is handled at 8000-384000 Hz.\n"
                           : "%s: %.0f Hz audio; this works on 8000-24000 Hz. Resample it first, or is it IQ (--iq)?\n", inPath, fs);
        return 1;
    }
    othr_set(o, OTHR_SET_MAKEUP, (float)makeup);
    const int lat = (int)othr_get(o, OTHR_GET_LATENCY);

    FILE *sf = status ? fopen(status, "w") : 0;
    const size_t total = in.x.size() + lat; /* run on, so the tail comes out */
    std::vector<float> out(total), outq(iq ? total : 0);
    /* Radars come and go; each is reported once, when it goes. In IQ there can
     * be several at once, told apart by where they are in the band. */
    struct Seen { bool on; double since, rateSum, centre, width; long n; };
    Seen seen[8] = {};
    double lockedFor = 0;
    const auto t0 = std::chrono::steady_clock::now();
    for (size_t pos = 0; pos < total; pos += block) {
        const int n = (int)(total - pos < (size_t)block ? total - pos : block);
        float *ib = othr_in(o), *qb = othr_in_q(o);
        for (int i = 0; i < n; i++) {
            ib[i] = pos + i < in.x.size() ? in.x[pos + i] : 0;
            if (iq) qb[i] = pos + i < in.q.size() ? in.q[pos + i] : 0;
        }
        if (resetAt >= 0 && pos / fs >= resetAt) { othr_reset(o); resetAt = -1; }
        othr_process(o, n);
        memcpy(out.data() + pos, othr_out(o), n * sizeof(float));
        if (iq) memcpy(outq.data() + pos, othr_out_q(o), n * sizeof(float));
        const double now = (pos + n) / fs;
        const int radars = (int)othr_get(o, OTHR_GET_RADARS);
        if (sf) {
            fprintf(sf, "%.4f %d %.4f %.3f", now, radars, othr_get(o, OTHR_GET_RATE_HZ), othr_get(o, OTHR_GET_SCORE));
            for (int r = 1; r < radars; r++) fprintf(sf, " %.4f", othr_radar(o, r, OTHR_RADAR_RATE_HZ));
            fprintf(sf, "\n");
        }
        bool still[8] = {};
        for (int r = 0; r < radars; r++) {
            const double rate = othr_radar(o, r, OTHR_RADAR_RATE_HZ);
            const double centre = othr_radar(o, r, OTHR_RADAR_CENTRE_HZ);
            int k = -1;
            for (int j = 0; j < 8 && k < 0; j++) if (seen[j].on && seen[j].centre == centre) k = j;
            for (int j = 0; j < 8 && k < 0; j++) if (!seen[j].on) { k = j; seen[j] = {true, now, 0, centre, 0, 0}; }
            if (k < 0) continue;
            seen[k].rateSum += rate;
            seen[k].n++;
            seen[k].width = othr_radar(o, r, OTHR_RADAR_WIDTH_HZ);
            still[k] = true;
        }
        const bool last = pos + block >= total;
        for (int k = 0; k < 8; k++) {
            if (!seen[k].on || (still[k] && !last)) continue;
            lockedFor += now - seen[k].since;
            if (!quiet) {
                fprintf(stderr, "radar  %8.2f s to %8.2f s  %7.3f sweeps/s", seen[k].since, now, seen[k].rateSum / (seen[k].n ? seen[k].n : 1));
                if (iq && seen[k].width > 0) fprintf(stderr, "  %+8.1f kHz from centre, %.1f kHz wide", seen[k].centre / 1e3, seen[k].width / 1e3);
                else if (iq) fprintf(stderr, "  fills the stream");
                fprintf(stderr, "\n");
            }
            seen[k].on = false;
        }
    }
    const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    if (sf) fclose(sf);

    if (strcmp(outPath, "-")) {
        if (raw > 0) {
            FILE *f = fopen(outPath, "wb");
            if (!f) { perror(outPath); return 1; }
            if (iq) {
                for (size_t i = 0; i < in.x.size(); i++) { fwrite(&out[lat + i], 4, 1, f); fwrite(&outq[lat + i], 4, 1, f); }
            } else {
                fwrite(out.data() + lat, 4, in.x.size(), f);
            }
            fclose(f);
        } else if (!write_wav(outPath, out.data() + lat, iq ? outq.data() + lat : 0, in.x.size(), fs, in.bits)) {
            return 1;
        }
    }

    if (!quiet) {
        const double dur = in.x.size() / fs;
        if (!(int)othr_get(o, OTHR_GET_LOCKS)) fprintf(stderr, "no radar found in %.1f s of %s\n", dur, iq ? "IQ" : "audio");
        else fprintf(stderr, "radar present for %.1f of %.1f s; the stage adds %.0f ms of delay when run live\n",
                     lockedFor > dur ? dur : lockedFor, dur, 1000.0 * lat / fs);
    }
    if (bench) fprintf(stderr, "%.3f s for %.1f s of audio: %.2f%% of one core\n", secs, in.x.size() / fs,
                       100 * secs / (in.x.size() / fs));
    return 0;
}
