/*
 * othr.cpp - the canceller. othr.h says what it is for; this is how.
 *
 *   x ──Hilbert──► z ──comb──► e1 ──weights──► r1 ──comb──► e2 ──weights──► r2
 *                  │                                                        │
 *                  └──────────────── delay ─────────────────────────(−)────► y
 *
 * z is the analytic signal (the Doppler shift on the radar is a phase turn per
 * sweep, which only a complex signal can carry). A tracker watches z for
 * something that repeats and nothing else does: autocorrelation high at one lag
 * and its multiples, low everywhere between (voiced speech and data modes fail
 * the second half). While it is locked:
 *
 *   comb     the radar at sample n is estimated as the mean of z one, two, ...
 *            sweeps before and after n, each turned back by the Doppler phase.
 *            The sweep is not a whole number of samples, so each is read through
 *            a short windowed-sinc interpolator.
 *   weights  that estimate also carries a little of everything else. In each
 *            time-frequency cell it is scaled by how well it explains z there
 *            (a least-squares weight over about a second), so it is subtracted
 *            only where the radar actually is: half a passband of radar leaves
 *            the other half alone.
 *   again    r1 is nearly pure radar, so a comb over *it* is cleaner than one
 *            over z; the second pass is what is subtracted. r1 also gives the
 *            Doppler phase, free of the speech that biases it in z.
 *
 * y is x delayed minus the real part of r2, so with no radar the stage is a
 * pure delay: nothing but the estimate passes through any of the filters.
 *
 * Everything is sized from the sample rate in othr_create and allocated there.
 * The tracker's FFTs are the only bursty work, and they are spread one slice
 * per chunk of audio so no callback pays for a whole step.
 */
#include "othr.h"

namespace {

typedef float f32;
typedef double f64;

const f64 PI = 3.14159265358979323846;

/* ------------------------------------------------------------------ math */

inline f64 xfloor(f64 x) { return __builtin_floor(x); }
inline f64 xsqrt(f64 x) { return __builtin_sqrt(x); }
inline f32 xsqrtf(f32 x) { return __builtin_sqrtf(x); }
inline f64 xabs(f64 x) { return x < 0 ? -x : x; }

/* sin and cos to ~1e-13: reduce to [-pi/4, pi/4], then Taylor. */
void sincos(f64 x, f64 &s, f64 &c) {
    const f64 k = xfloor(x * (2.0 / PI) + 0.5);
    const f64 r = (x - k * 1.57079632673412561417e+00) - k * 6.07710050650619224932e-11;
    const f64 r2 = r * r;
    const f64 sn = r * (1 + r2 * (-1.0 / 6 + r2 * (1.0 / 120 + r2 * (-1.0 / 5040 + r2 * (1.0 / 362880
                   + r2 * (-1.0 / 39916800 + r2 * (1.0 / 6227020800.0)))))));
    const f64 cs = 1 + r2 * (-0.5 + r2 * (1.0 / 24 + r2 * (-1.0 / 720 + r2 * (1.0 / 40320
                   + r2 * (-1.0 / 3628800 + r2 * (1.0 / 479001600.0 + r2 * (-1.0 / 87178291200.0)))))));
    switch ((int)((long long)k & 3)) {
        case 0: s = sn; c = cs; break;
        case 1: s = cs; c = -sn; break;
        case 2: s = -sn; c = -cs; break;
        default: s = -cs; c = sn; break;
    }
}

f64 xatan(f64 x) {
    /* |x| <= 1 on entry. Two half-angle steps bring it under 0.25. */
    for (int i = 0; i < 2; i++) x = x / (1 + xsqrt(1 + x * x));
    const f64 x2 = x * x;
    const f64 a = x * (1 + x2 * (-1.0 / 3 + x2 * (1.0 / 5 + x2 * (-1.0 / 7 + x2 * (1.0 / 9 + x2 * (-1.0 / 11
                  + x2 * (1.0 / 13 + x2 * (-1.0 / 15))))))));
    return 4 * a;
}

f64 xatan2(f64 y, f64 x) {
    if (x == 0 && y == 0) return 0;
    if (xabs(x) >= xabs(y)) {
        const f64 a = xatan(y / x);
        return x > 0 ? a : (y >= 0 ? a + PI : a - PI);
    }
    const f64 a = xatan(x / y);
    return y > 0 ? PI / 2 - a : -PI / 2 - a;
}

template <typename T> T *alloc(size_t n) { return (T *)othr_alloc(n * sizeof(T)); }

int pow2_at_least(f64 v) {
    int n = 1;
    while (n < v) n *= 2;
    return n;
}

/* ------------------------------------------------------------------- FFT */

/* Radix-2, split real/imaginary, twiddles stored contiguously per stage so the
 * butterfly loop is four plain array expressions the compiler vectorises. */
struct FFT {
    int n;
    uint32_t *rev;
    f32 *twr, *twi; /* stage with half-size h starts at h - 1 */

    bool init(int size) {
        n = size;
        rev = alloc<uint32_t>(n);
        twr = alloc<f32>(n);
        twi = alloc<f32>(n);
        if (!rev || !twr || !twi) return false;
        int bits = 0;
        while ((1 << bits) < n) bits++;
        for (int i = 0; i < n; i++) {
            uint32_t x = (uint32_t)i, y = 0;
            for (int b = 0; b < bits; b++) { y = (y << 1) | (x & 1); x >>= 1; }
            rev[i] = y;
        }
        for (int h = 1; h < n; h *= 2) {
            for (int j = 0; j < h; j++) {
                f64 s, c;
                sincos(-PI * j / h, s, c);
                twr[h - 1 + j] = (f32)c;
                twi[h - 1 + j] = (f32)s;
            }
        }
        return true;
    }

    void forward(f32 *__restrict re, f32 *__restrict im) const {
        for (int i = 0; i < n; i++) {
            const int j = (int)rev[i];
            if (j > i) {
                f32 t = re[i]; re[i] = re[j]; re[j] = t;
                t = im[i]; im[i] = im[j]; im[j] = t;
            }
        }
        for (int h = 1; h < n; h *= 2) {
            const f32 *__restrict tr = twr + h - 1;
            const f32 *__restrict ti = twi + h - 1;
            for (int i = 0; i < n; i += 2 * h) {
                f32 *__restrict ar = re + i;
                f32 *__restrict ai = im + i;
                f32 *__restrict br = re + i + h;
                f32 *__restrict bi = im + i + h;
                for (int j = 0; j < h; j++) {
                    const f32 xr = br[j] * tr[j] - bi[j] * ti[j];
                    const f32 xi = br[j] * ti[j] + bi[j] * tr[j];
                    br[j] = ar[j] - xr;
                    bi[j] = ai[j] - xi;
                    ar[j] += xr;
                    ai[j] += xi;
                }
            }
        }
    }

    /* Unscaled inverse: the forward transform with the parts swapped. */
    void inverse(f32 *re, f32 *im) const { forward(im, re); }
};

/* ------------------------------------------------------------------ rings */

/* A complex ring written twice, a ring's length apart, so any run of up to
 * `size` samples reads as one contiguous array. */
struct CRing {
    f32 *re, *im;
    uint32_t size, mask;

    bool init(int n) {
        size = (uint32_t)n;
        mask = size - 1;
        re = alloc<f32>(2 * (size_t)n);
        im = alloc<f32>(2 * (size_t)n);
        return re && im;
    }
    inline void put(int64_t i, f32 r, f32 m) {
        const uint32_t k = (uint32_t)i & mask;
        re[k] = re[k + size] = r;
        im[k] = im[k + size] = m;
    }
    inline const f32 *r(int64_t i) const { return re + ((uint32_t)i & mask); }
    inline const f32 *m(int64_t i) const { return im + ((uint32_t)i & mask); }
};

/* --------------------------------------------------------------- the comb */

const int TAPS = 12;     /* interpolator length */
const int MAX_SWEEPS = 16;

struct Tap {
    int off;      /* first sample of the interpolator, relative to n */
    f32 h[TAPS];
    f32 cr, ci;   /* Doppler turn, already divided by the number of taps */
};

/* Windowed-sinc coefficients to read a signal at integer + mu. */
void frac_filter(f64 mu, f32 *h) {
    for (int jj = 0; jj < TAPS; jj++) {
        const f64 u = (jj - TAPS / 2 + 1) - mu;
        f64 v;
        if (xabs(u) < 1e-9) {
            v = 1;
        } else if (xabs(u) >= TAPS / 2) {
            v = 0;
        } else {
            f64 s, c, ws, wc;
            sincos(PI * u, s, c);
            sincos(PI * u / (TAPS / 2), ws, wc);
            v = s / (PI * u) * 0.5 * (1 + wc);
        }
        h[jj] = (f32)v;
    }
}

inline void tap_read(const Tap &t, const f32 *__restrict re, const f32 *__restrict im, f32 &sr, f32 &si) {
    f32 a = 0, b = 0;
    for (int j = 0; j < TAPS; j++) {
        a += t.h[j] * re[j];
        b += t.h[j] * im[j];
    }
    sr = a;
    si = b;
}

/* -------------------------------------------------------- weighting stage */

const int ZFRAMES = 64; /* analysed frames of z kept for the second pass */

struct Stage {
    CRing est;      /* comb output going in */
    int64_t estN;   /* [0, estN) written */
    int64_t estNZ;  /* last index written non-zero, or -1 */
    CRing out;      /* weighted estimate coming out */
    int64_t outN;   /* [0, outN) final */
    int64_t frame;  /* next frame to analyse */
    f32 *Er, *Ei;   /* [eframes][n] */
    int64_t *eid;   /* frame number in each slot, -1 for an all-zero frame */
    f32 *num, *den; /* [ls][nb] per-frame products */
    uint8_t *pnz;   /* [ls] */
    f32 *snum, *sden;
    int ppos, live; /* live: frames in the window with anything in them */
};

/* ---------------------------------------------------------------- tracker */

const int NBANDS = 5; /* the whole passband, then four slices of it */
const f64 AUDIO_EDGES[5] = {200, 850, 1500, 2150, 2800};
const f64 RATE_MIN = 15, RATE_MAX = 100;
const f64 ACQ_PEAK = 0.5, ACQ_BASE = 0.2, OFF_RATIO = 0.5, HOLD_SCORE = 0.15;
const int CONFIRM = 3, RELEASE_STEPS = 12, BURST_RELEASE_STEPS = 32;
const f32 WEIGHT_MAX = 1;
const f64 FRAME_GATE = 0.2; /* a frame's estimate explains this much of the frame, or is scaled down */

/* ------------------------------------------------------------------- core */

/* Everything from z onward: the tracker, the comb and the weights, on one
 * complex stream. Audio feeds it an analytic signal; IQ feeds it one radar's
 * slice of the band, shifted to zero. Samples go in with core_push and the
 * radar estimate comes out of the last stage's ring at the same index,
 * `latency` samples behind. */
struct Core {
    f64 fs;
    int passes, kPast, weightAhead;
    int lookahead;  /* samples of future the comb may use */
    int combAhead;  /* that plus the interpolator's reach */
    int latency;    /* samples from a z going in to its estimate being final */
    f64 edges[5];   /* the passband, and where it is cut in four, Hz */

    CRing z;
    int64_t zN;     /* samples pushed; also the core's clock */

    /* frames */
    int n, hop, nb, ls, eframes;
    f32 *win;
    FFT fft;
    f32 *fr, *fi;   /* scratch frame */
    f32 *Zr, *Zi;   /* [ZFRAMES][n] */
    int64_t *zid;
    Stage st[2];

    /* comb */
    Tap past[MAX_SWEEPS], fut[MAX_SWEEPS];
    int nPast, nFut;
    f64 period;     /* samples; what the comb uses */
    f64 phase;

    /* Doppler phase from r1 */
    f64 fbr, fbi;
    int64_t fbN, fbCount;

    /* tracker */
    int locked;
    f64 trk;        /* the tracker's own period, samples */
    f64 cand;
    f64 lastP;      /* the period of the last lock, for a burst radar coming back */
    int64_t lastPT;
    int bursty;     /* this lock is a radar coming back: ride out its gaps */
    int64_t combUntil; /* after a reset: samples before this still get the old radar's comb */
    int64_t resetZ;    /* where the last reset fell */
    int count, miss, fine;
    f64 trkPhase, score;
    int64_t lockT, unlockT, locks;
    int step, sinceStep;
    int acqW, holdW, acqN, holdN, lneed;
    FFT fftA, fftH;
    f32 *jr, *ji, *p2;
    f32 *mag[NBANDS];
    f32 *fullR, *fullI;
    f32 *scratch;
    int jobKind, jobSlice, jobN, jobL, jobBin[5];
    f64 jobR0[NBANDS];
};

/* ------------------------------------------------------------- comb setup */

void set_rotations(Core *o) {
    const int nt = o->nPast + o->nFut;
    if (!nt) return;
    for (int k = 1; k <= o->nPast; k++) {
        f64 s, c;
        sincos(k * o->phase, s, c);
        o->past[k - 1].cr = (f32)(c / nt);
        o->past[k - 1].ci = (f32)(s / nt);
    }
    for (int k = 1; k <= o->nFut; k++) {
        f64 s, c;
        sincos(-k * o->phase, s, c);
        o->fut[k - 1].cr = (f32)(c / nt);
        o->fut[k - 1].ci = (f32)(s / nt);
    }
}

void set_period(Core *o, f64 p) {
    o->period = p;
    o->nPast = o->kPast;
    int nf = (int)(o->lookahead / p);
    if (nf > MAX_SWEEPS) nf = MAX_SWEEPS;
    o->nFut = nf;
    for (int k = 1; k <= o->nPast; k++) {
        const f64 pos = -k * p;
        const f64 fl = xfloor(pos);
        o->past[k - 1].off = (int)fl - TAPS / 2 + 1;
        frac_filter(pos - fl, o->past[k - 1].h);
    }
    for (int k = 1; k <= o->nFut; k++) {
        const f64 pos = k * p;
        const f64 fl = xfloor(pos);
        o->fut[k - 1].off = (int)fl - TAPS / 2 + 1;
        frac_filter(pos - fl, o->fut[k - 1].h);
    }
    set_rotations(o);
}

/* pastOnly: after a reset the sweeps ahead are another frequency's audio, so
 * the estimate is made from those behind alone, and scaled up to match. */
inline void comb(const Core *o, const CRing &src, int64_t i, bool pastOnly, f32 &er, f32 &ei) {
    f32 ar = 0, ai = 0;
    for (int k = 0; k < o->nPast; k++) {
        const Tap &t = o->past[k];
        f32 sr, si;
        tap_read(t, src.r(i + t.off), src.m(i + t.off), sr, si);
        ar += sr * t.cr - si * t.ci;
        ai += sr * t.ci + si * t.cr;
    }
    if (pastOnly) {
        const f32 up = o->nPast ? (f32)(o->nPast + o->nFut) / o->nPast : 0;
        er = ar * up;
        ei = ai * up;
        return;
    }
    for (int k = 0; k < o->nFut; k++) {
        const Tap &t = o->fut[k];
        f32 sr, si;
        tap_read(t, src.r(i + t.off), src.m(i + t.off), sr, si);
        ar += sr * t.cr - si * t.ci;
        ai += sr * t.ci + si * t.cr;
    }
    er = ar;
    ei = ai;
}

/* ------------------------------------------------------------ the tracker */

/* Value of a complex sequence at a fractional index. */
void interp(const f32 *re, const f32 *im, int len, f64 pos, f64 &vr, f64 &vi) {
    const f64 fl = xfloor(pos);
    f32 h[TAPS];
    frac_filter(pos - fl, h);
    const int base = (int)fl - TAPS / 2 + 1;
    f64 a = 0, b = 0;
    for (int j = 0; j < TAPS; j++) {
        const int k = base + j;
        if (k < 0 || k >= len) continue;
        a += h[j] * re[k];
        b += h[j] * im[k];
    }
    vr = a;
    vi = b;
}

/* The largest value within w of c, and where a parabola through it peaks. */
void peak_near(const f32 *mag, int len, f64 c, f64 w, f64 &pos, f64 &val) {
    int lo = (int)(c - w), hi = (int)(c + w) + 2;
    if (lo < 1) lo = 1;
    if (hi > len - 1) hi = len - 1;
    if (hi <= lo) { pos = c; val = 0; return; }
    int j = lo;
    for (int i = lo; i < hi; i++) if (mag[i] > mag[j]) j = i;
    f64 off = 0;
    if (j > lo && j < hi - 1) {
        const f64 p = mag[j - 1], q = mag[j], s = mag[j + 1];
        const f64 den = p - 2 * q + s;
        if (den != 0) off = 0.5 * (p - s) / den;
    }
    pos = j + off;
    val = mag[j];
}

/* k-th smallest of v[0..n), destroying v. */
f32 select_kth(f32 *v, int n, int k) {
    int lo = 0, hi = n - 1;
    while (lo < hi) {
        const f32 pivot = v[(lo + hi) / 2];
        int i = lo, j = hi;
        while (i <= j) {
            while (v[i] < pivot) i++;
            while (v[j] > pivot) j--;
            if (i <= j) { const f32 t = v[i]; v[i] = v[j]; v[j] = t; i++; j--; }
        }
        if (k <= j) hi = j;
        else if (k >= i) lo = i;
        else break;
    }
    return v[k];
}

/* How much autocorrelation there is away from the repeats. A radar has none;
 * voiced speech whose pitch divides the period, and data modes, have plenty. */
f64 off_level(Core *o, const f32 *mag, int len, f64 L) {
    const int g = (int)(0.003 * o->fs);
    int hi = (int)(2.5 * L);
    if (hi > len) hi = len;
    int n = 0;
    for (int i = g; i < hi; i++) {
        const f64 d1 = i - L, d2 = i - 2 * L;
        if ((d1 >= -g && d1 <= g) || (d2 >= -g && d2 <= g)) continue;
        o->scratch[n++] = mag[i];
    }
    if (!n) return 1;
    return select_kth(o->scratch, n, (int)(0.99 * (n - 1)));
}

bool acquire_band(Core *o, const f32 *mag, int len, f64 &lag, f64 &pk) {
    const int a = (int)(o->fs / RATE_MAX), b = (int)(o->fs / RATE_MIN);
    if (b >= len) return false;
    f32 mx = 0;
    for (int i = a; i < b; i++) { o->scratch[i - a] = mag[i]; if (mag[i] > mx) mx = mag[i]; }
    const f64 base = select_kth(o->scratch, b - a, (b - a) / 2);
    int i = a;
    while (i < b && mag[i] < 0.85f * mx) i++;
    while (i + 1 < b && mag[i + 1] > mag[i]) i++;
    peak_near(mag, len, i, 1, lag, pk);
    /* Locked on every second (third, fourth) sweep? Take the real one. */
    for (int m = 4; m >= 2; m--) {
        const f64 c = lag / m;
        if (c < a) continue;
        f64 l2, p2;
        peak_near(mag, len, c, 2, l2, p2);
        if (p2 >= 0.6 * pk && p2 > 5 * base) { lag = l2; pk = p2; break; }
    }
    return pk >= ACQ_PEAK && base <= ACQ_BASE && off_level(o, mag, len, lag) <= OFF_RATIO * pk;
}

/* The period that makes the first sweeps line up best, to a fraction of a
 * sample: the tracker's own figure is good to a part in a thousand, and at
 * 2.5 kHz of audio eight sweeps of that is most of a cycle. */
f64 refine(Core *o, f64 p0) {
    int kmax = 8;
    while (kmax > 1 && kmax * p0 * 1.003 + TAPS >= o->jobL) kmax--;
    const int steps = 41;
    f64 v[41];
    int best = 0;
    for (int s = 0; s < steps; s++) {
        const f64 p = p0 * (1 + (-0.002 + 0.004 * s / (steps - 1)));
        f64 sum = 0;
        for (int k = 1; k <= kmax; k++) {
            f64 vr, vi;
            interp(o->fullR, o->fullI, o->jobL, k * p, vr, vi);
            sum += xsqrt(vr * vr + vi * vi);
        }
        v[s] = sum;
        if (sum > v[best]) best = s;
    }
    f64 off = 0;
    if (best > 0 && best < steps - 1) {
        const f64 den = v[best - 1] - 2 * v[best] + v[best + 1];
        if (den != 0) off = 0.5 * (v[best - 1] - v[best + 1]) / den;
    }
    return p0 * (1 + (-0.002 + 0.004 * (best + off) / (steps - 1)));
}

void start_job(Core *o) {
    const int kind = o->locked ? 2 : 1;
    int w = kind == 2 ? o->holdW : o->acqW;
    if (o->zN < w) {
        if (kind == 1) return; /* acquire only on a full window */
        w = (int)o->zN;
    }
    /* ...and one that is all from after the last reset: what came before is
     * another frequency's audio. */
    if (kind == 1 && o->zN - o->resetZ < w) return;
    o->jobKind = kind;
    o->jobSlice = 0;
    o->jobN = kind == 2 ? o->holdN : o->acqN;
    o->jobL = o->jobN / 2 < o->lneed ? o->jobN / 2 : o->lneed;
    if (o->jobL > o->jobN - w) o->jobL = o->jobN - w; /* lags the zero padding keeps clean */
    const f32 *zr = o->z.r(o->zN - w), *zi = o->z.m(o->zN - w);
    f64 mr = 0, mi = 0;
    for (int i = 0; i < w; i++) { mr += zr[i]; mi += zi[i]; }
    mr /= w;
    mi /= w;
    for (int i = 0; i < w; i++) { o->jr[i] = zr[i] - (f32)mr; o->ji[i] = zi[i] - (f32)mi; }
    for (int i = w; i < o->jobN; i++) o->jr[i] = o->ji[i] = 0;
    /* Signed: a slice of IQ is centred on zero, so half of it is negative
     * frequencies, which sit at the top of the transform. */
    for (int b = 0; b < 5; b++) o->jobBin[b] = (int)xfloor(o->edges[b] * o->jobN / o->fs + 0.5);
}

void job_decide(Core *o);

void run_job_slice(Core *o) {
    if (!o->jobKind) return;
    const FFT &f = o->jobKind == 2 ? o->fftH : o->fftA;
    const int N = o->jobN, L = o->jobL;
    if (o->jobSlice == 0) {
        f.forward(o->jr, o->ji);
        for (int k = o->jobBin[0]; k < o->jobBin[4]; k++) {
            const int i = k & (N - 1);
            o->p2[i] = o->jr[i] * o->jr[i] + o->ji[i] * o->ji[i];
        }
        for (int l = 0; l < L; l++) o->fullR[l] = o->fullI[l] = 0;
        o->jobR0[0] = 0;
        o->jobSlice = 1;
        return;
    }
    if (o->jobSlice <= 4) {
        const int b = o->jobSlice; /* 1..4: the four slices of the passband */
        for (int i = 0; i < N; i++) o->jr[i] = o->ji[i] = 0;
        for (int k = o->jobBin[b - 1]; k < o->jobBin[b]; k++) o->jr[k & (N - 1)] = o->p2[k & (N - 1)];
        f.inverse(o->jr, o->ji);
        const f64 r0 = o->jr[0];
        o->jobR0[b] = r0;
        o->jobR0[0] += r0;
        const f32 inv = r0 > 0 ? (f32)(1 / r0) : 0;
        f32 *m = o->mag[b];
        for (int l = 0; l < L; l++) {
            const f32 re = o->jr[l], im = o->ji[l];
            m[l] = xsqrtf(re * re + im * im) * inv;
            o->fullR[l] += re;
            o->fullI[l] += im;
        }
        o->jobSlice++;
        return;
    }
    const f32 inv = o->jobR0[0] > 0 ? (f32)(1 / o->jobR0[0]) : 0;
    for (int l = 0; l < L; l++) {
        o->mag[0][l] = xsqrtf(o->fullR[l] * o->fullR[l] + o->fullI[l] * o->fullI[l]) * inv;
    }
    job_decide(o);
    o->jobKind = 0;
}

void use_period(Core *o, f64 fresh) {
    /* The radar's clock and ours do not drift on the scale of a dwell, so the
     * fine period is averaged for as long as the lock lasts. */
    o->fine++;
    const f64 g = o->fine < 32 ? 1.0 / o->fine : 1.0 / 32;
    const f64 p = o->fine == 1 ? fresh : o->period + (fresh - o->period) * g;
    f64 vr, vi;
    interp(o->fullR, o->fullI, o->jobL, p, vr, vi);
    o->trkPhase = xatan2(vi, vr);
    if (o->fbCount < (int64_t)(0.5 * o->fs)) o->phase = o->trkPhase;
    set_period(o, p);
}

void job_decide(Core *o) {
    const int L = o->jobL;
    if (o->jobKind == 1) {
        f64 bestLag = 0, bestPk = 0;
        bool ok = false;
        for (int b = 0; b < NBANDS; b++) {
            if (o->jobR0[b] <= 0) continue;
            f64 lag, pk;
            if (acquire_band(o, o->mag[b], L, lag, pk) && pk > bestPk) { bestLag = lag; bestPk = pk; ok = true; }
        }
        o->score = bestPk;
        if (!ok) { o->cand = 0; o->count = 0; return; }
        if (o->cand > 0 && xabs(bestLag - o->cand) / o->cand < 0.01) o->count++;
        else { o->cand = bestLag; o->count = 1; }
        /* A radar that was here a moment ago at this very rate (the Chinese ones
         * come in bursts of a few seconds) need not prove itself three times. */
        const bool back = o->lastP > 0 && xabs(bestLag - o->lastP) / o->lastP < 0.01
                          && o->zN - o->lastPT < (int64_t)(300 * o->fs);
        if (o->count >= (back ? 1 : CONFIRM)) {
            o->locked = 1;
            o->bursty = back;
            o->trk = bestLag;
            o->miss = 0;
            o->fine = 0;
            o->fbr = o->fbi = 0;
            o->fbCount = 0;
            o->lockT = o->zN;
            o->locks++;
            use_period(o, refine(o, o->trk));
        }
        return;
    }
    /* Holding: is it still there at the period we have? */
    const f64 P = o->trk;
    f64 best = -1;
    int bi = 0;
    for (int b = 0; b < NBANDS; b++) {
        if (o->jobR0[b] <= 0) continue;
        f64 pos, c1;
        peak_near(o->mag[b], L, P, 2, pos, c1);
        const f64 sc = c1 - off_level(o, o->mag[b], L, P);
        if (sc > best) { best = sc; bi = b; }
    }
    o->score = best < 0 ? 0 : best;
    if (best >= HOLD_SCORE) {
        int m = 8;
        while (m > 1 && m * P * 1.004 + 4 >= L) m--;
        f64 lag, v;
        const f64 w = 0.004 * m * P;
        peak_near(o->mag[bi], L, m * P, w < 2 ? 2 : w, lag, v);
        o->trk = 0.8 * o->trk + 0.2 * lag / m;
        o->miss = 0;
        use_period(o, refine(o, o->trk));
    } else if (++o->miss >= (o->bursty ? BURST_RELEASE_STEPS : RELEASE_STEPS)) {
        o->locked = 0;
        o->cand = 0;
        o->count = 0;
        o->unlockT = o->zN;
        o->lastP = o->period;
        o->lastPT = o->zN;
    }
}

/* ------------------------------------------------------- weighting stages */

/* Analyse frame j of the stage's estimate against z, then put out the frame
 * weightAhead behind it. */
void stage_frame(Core *o, Stage &s, bool first, bool active) {
    const int n = o->n, H = o->hop, nb = o->nb;
    const int64_t j = s.frame;
    const int64_t start = (j - 1) * H;

    /* z's frame: made by the first stage, read back by the second. */
    const int zs = (int)(j & (ZFRAMES - 1));
    f32 *Zr = o->Zr + (size_t)zs * n, *Zi = o->Zi + (size_t)zs * n;
    if (first) {
        if (active) {
            const f32 *zr = o->z.r(start), *zi = o->z.m(start);
            for (int i = 0; i < n; i++) { Zr[i] = zr[i] * o->win[i]; Zi[i] = zi[i] * o->win[i]; }
            o->fft.forward(Zr, Zi);
            o->zid[zs] = j;
        } else {
            o->zid[zs] = -1;
        }
    }
    const bool haveZ = o->zid[zs] == j;

    /* The estimate's frame. Nothing in it: nothing to transform. */
    const int es = (int)(j % o->eframes);
    f32 *Er = s.Er + (size_t)es * n, *Ei = s.Ei + (size_t)es * n;
    const bool nz = haveZ && s.estNZ >= start;
    if (nz) {
        const f32 *er = s.est.r(start), *ei = s.est.m(start);
        for (int i = 0; i < n; i++) { Er[i] = er[i] * o->win[i]; Ei[i] = ei[i] * o->win[i]; }
        o->fft.forward(Er, Ei);
        s.eid[es] = j;
    } else {
        s.eid[es] = -1;
    }

    /* Slide the window of products along by one frame. */
    f32 *pn = s.num + (size_t)s.ppos * nb, *pd = s.den + (size_t)s.ppos * nb;
    if (s.pnz[s.ppos]) {
        for (int b = 0; b < nb; b++) { s.snum[b] -= pn[b]; s.sden[b] -= pd[b]; }
        s.live--;
    }
    if (nz) {
        for (int b = 0; b < nb; b++) {
            pn[b] = Zr[b] * Er[b] + Zi[b] * Ei[b];
            pd[b] = Er[b] * Er[b] + Ei[b] * Ei[b];
            s.snum[b] += pn[b];
            s.sden[b] += pd[b];
        }
        s.live++;
    }
    s.pnz[s.ppos] = nz ? 1 : 0;
    s.ppos = (s.ppos + 1) % o->ls;
    if (!s.live) {
        for (int b = 0; b < nb; b++) s.snum[b] = s.sden[b] = 0; /* no drift carried over */
    }

    /* Put out frame jw. */
    const int64_t jw = j - o->weightAhead;
    if (jw >= 0) {
        const int ws = (int)(jw % o->eframes);
        const int64_t ostart = (jw - 1) * H;
        if (s.eid[ws] == jw && s.live) {
            const f32 *Wr = s.Er + (size_t)ws * n, *Wi = s.Ei + (size_t)ws * n;
            f32 *fr = o->fr, *fi = o->fi;
            /* The weights are a second's worth of evidence, so for a while
             * after the radar goes - it stopped, or the dial left it - they
             * still say "subtract"; and the comb, built from the sweeps just
             * past, still has a radar to offer. Subtracting it from audio with
             * no radar in it *adds* one. This frame's own agreement with its
             * estimate has no such memory: an estimate that explains nothing
             * of this frame is not used on it. */
            f32 gate = 1;
            const int zj = (int)(jw & (ZFRAMES - 1));
            if (o->zid[zj] == jw) {
                const f32 *Yr = o->Zr + (size_t)zj * n, *Yi = o->Zi + (size_t)zj * n;
                f64 num = 0, den = 0;
                for (int b = 0; b < nb; b++) {
                    num += Yr[b] * Wr[b] + Yi[b] * Wi[b];
                    den += Wr[b] * Wr[b] + Wi[b] * Wi[b];
                }
                const f64 rho = den > 0 ? num / den : 0;
                gate = (f32)(rho <= 0 ? 0 : rho >= FRAME_GATE ? 1 : rho / FRAME_GATE);
            }
            for (int b = 0; b < nb; b++) {
                const int lo = b > 0 ? b - 1 : b, hi = b < nb - 1 ? b + 1 : b;
                f32 num = 0, den = 0;
                for (int k = lo; k <= hi; k++) { num += s.snum[k]; den += s.sden[k]; }
                f32 w = den > 0 ? num / den : 0;
                if (w < 0) w = 0;
                if (w > WEIGHT_MAX) w = WEIGHT_MAX;
                fr[b] = gate * w * Wr[b];
                fi[b] = gate * w * Wi[b];
            }
            for (int b = nb; b < n; b++) fr[b] = fi[b] = 0;
            o->fft.inverse(fr, fi);
            const f32 sc = 1.0f / n;
            for (int i = 0; i < H; i++) {
                const f32 a = fr[i] * o->win[i] * sc, b2 = fi[i] * o->win[i] * sc;
                s.out.put(ostart + i, *s.out.r(ostart + i) + a, *s.out.m(ostart + i) + b2);
            }
            for (int i = H; i < n; i++) {
                s.out.put(ostart + i, fr[i] * o->win[i] * sc, fi[i] * o->win[i] * sc);
            }
        } else {
            for (int i = H; i < n; i++) s.out.put(ostart + i, 0, 0);
        }
        s.outN = jw * H;
    }
    s.frame++;
}

void advance(Core *o) {
    const int H = o->hop;
    const bool active = o->locked || (o->unlockT >= 0 && o->zN - o->unlockT < (int64_t)(o->ls + ZFRAMES) * H);
    for (int p = 0; p < o->passes; p++) {
        Stage &s = o->st[p];
        const CRing &src = p == 0 ? o->z : o->st[0].out;
        const int64_t srcN = p == 0 ? o->zN : o->st[0].outN;
        /* Locked: every sample gets an estimate. After a reset: only the
         * samples that were already in hand, in both passes - the second
         * pass's comb reaches back into the first's estimate, and left running
         * it would go on predicting the old radar into the new frequency's
         * audio for as many sweeps as it has taps. */
        (void)active;
        const bool on = o->locked != 0 || s.estN < o->combUntil;
        while (s.estN + o->combAhead < srcN) {
            f32 er = 0, ei = 0;
            if (on && s.estN > 0) {
                comb(o, src, s.estN, !o->locked, er, ei);
                if (er != 0 || ei != 0) s.estNZ = s.estN;
            }
            s.est.put(s.estN, er, ei);
            s.estN++;
        }
        while (s.estN >= (s.frame + 1) * H) stage_frame(o, s, p == 0, active);

        if (p == 0) {
            /* The Doppler phase, from the first estimate: one sweep against the
             * one before it. */
            const f64 a = 1.0 / (2.0 * o->fs);
            for (; o->fbN < s.outN; o->fbN++) {
                if (!o->locked || o->fbN <= 0) continue;
                const Tap &t = o->past[0];
                f32 br, bi;
                tap_read(t, s.out.r(o->fbN + t.off), s.out.m(o->fbN + t.off), br, bi);
                const f32 ar = *s.out.r(o->fbN), ai = *s.out.m(o->fbN);
                o->fbr += (ar * br + ai * bi - o->fbr) * a;
                o->fbi += (ai * br - ar * bi - o->fbi) * a;
                o->fbCount++;
            }
            if (o->locked && o->fbCount >= (int64_t)(0.5 * o->fs) && (o->fbr != 0 || o->fbi != 0)) {
                o->phase = xatan2(o->fbi, o->fbr);
                set_rotations(o);
            }
        }
    }
}

bool stage_init(Core *o, Stage &s, int ring) {
    if (!s.est.init(ring) || !s.out.init(ring)) return false;
    s.estN = 0;
    s.estNZ = -1;
    s.outN = 0;
    s.frame = 0;
    s.Er = alloc<f32>((size_t)o->eframes * o->n);
    s.Ei = alloc<f32>((size_t)o->eframes * o->n);
    s.eid = alloc<int64_t>(o->eframes);
    s.num = alloc<f32>((size_t)o->ls * o->nb);
    s.den = alloc<f32>((size_t)o->ls * o->nb);
    s.pnz = alloc<uint8_t>(o->ls);
    s.snum = alloc<f32>(o->nb);
    s.sden = alloc<f32>(o->nb);
    if (!s.Er || !s.Ei || !s.eid || !s.num || !s.den || !s.pnz || !s.snum || !s.sden) return false;
    for (int i = 0; i < o->eframes; i++) s.eid[i] = -1;
    s.ppos = 0;
    s.live = 0;
    return true;
}


bool core_init(Core *o, f64 fs, f32 lookahead_s, int weight_ahead, int past, int passes, const f64 *edges, bool allBins) {
    o->fs = fs;
    o->unlockT = -1;
    for (int b = 0; b < 5; b++) o->edges[b] = edges[b];

    if (past < 1) past = 1;
    if (past > MAX_SWEEPS) past = MAX_SWEEPS;
    if (weight_ahead < 0) weight_ahead = 0;
    if (weight_ahead > 16) weight_ahead = 16;
    if (lookahead_s < 0) lookahead_s = 0;
    if (lookahead_s > 0.4f) lookahead_s = 0.4f;
    o->passes = passes == 1 ? 1 : 2;
    o->kPast = past;
    o->weightAhead = weight_ahead;
    o->lookahead = (int)(lookahead_s * fs);
    o->combAhead = o->lookahead + TAPS / 2 + 1;

    o->n = pow2_at_least(0.03 * fs); /* 43 ms at 12 kHz */
    o->hop = o->n / 2;
    /* An analytic signal has nothing below zero, so half the bins will do. */
    o->nb = allBins ? o->n : o->n / 2 + 1;
    o->ls = (int)(1.0 * fs / o->hop + 0.5);
    o->eframes = weight_ahead + 2;
    o->latency = o->passes * (o->combAhead + (2 + weight_ahead) * o->hop) + 1;

    if (!o->z.init(pow2_at_least(2.2 * fs))) return false;
    const int small = pow2_at_least(0.9 * fs);

    o->win = alloc<f32>(o->n);
    o->fr = alloc<f32>(o->n);
    o->fi = alloc<f32>(o->n);
    o->Zr = alloc<f32>((size_t)ZFRAMES * o->n);
    o->Zi = alloc<f32>((size_t)ZFRAMES * o->n);
    o->zid = alloc<int64_t>(ZFRAMES);
    if (!o->win || !o->fr || !o->fi || !o->Zr || !o->Zi || !o->zid || !o->fft.init(o->n)) return false;
    for (int i = 0; i < ZFRAMES; i++) o->zid[i] = -1;
    for (int i = 0; i < o->n; i++) {
        f64 s, c;
        sincos(2 * PI * i / o->n, s, c);
        o->win[i] = (f32)xsqrt(0.5 * (1 - c)); /* root of a periodic Hann: overlap-adds to one */
    }
    for (int p = 0; p < 2; p++) {
        if (!stage_init(o, o->st[p], small)) return false;
    }

    /* tracker */
    o->step = (int)(0.25 * fs);
    o->acqW = (int)(0.5 * fs);
    o->holdW = (int)(2.0 * fs);
    o->lneed = (int)(8.05 * fs / RATE_MIN) + 32;
    o->acqN = pow2_at_least(o->acqW + 2.5 * fs / RATE_MIN + 16);
    o->holdN = pow2_at_least(o->holdW + o->lneed);
    o->jr = alloc<f32>(o->holdN);
    o->ji = alloc<f32>(o->holdN);
    o->p2 = alloc<f32>(o->holdN);
    o->fullR = alloc<f32>(o->lneed);
    o->fullI = alloc<f32>(o->lneed);
    o->scratch = alloc<f32>(o->lneed);
    if (!o->jr || !o->ji || !o->p2 || !o->fullR || !o->fullI || !o->scratch) return false;
    for (int b = 0; b < NBANDS; b++) {
        o->mag[b] = alloc<f32>(o->lneed);
        if (!o->mag[b]) return false;
    }
    return o->fftA.init(o->acqN) && o->fftH.init(o->holdN);
}

inline void core_push(Core *o, f32 re, f32 im) {
    o->z.put(o->zN, re, im);
    o->zN++;
}

/* After pushing c samples (at most a hop): move the stages on, and give the
 * tracker its turn. */
void core_run(Core *o, int c) {
    advance(o);
    o->sinceStep += c;
    if (o->sinceStep >= o->step && !o->jobKind) {
        o->sinceStep = 0;
        start_job(o);
        /* Looking for a radar is five small transforms: do them now, and the
         * answer is a fifth of a second sooner. Holding one is five large
         * ones, a slice at a time. */
        while (o->jobKind == 1) run_job_slice(o);
    } else {
        run_job_slice(o);
    }
}

/* A retune. The tracker starts again, but two things are kept.
 *
 * The audio already in the delay line is the old frequency's, radar and all,
 * and it has yet to come out: it goes on being combed with the radar it was
 * locked to, or the listener hears half a second of bare radar on arriving
 * somewhere quiet.
 *
 * And the rate is remembered, as for a burst radar: a retune within a radar's
 * 10-20 kHz lands on the same radar, and it need not prove itself three times
 * over to be taken back. */
void core_reset(Core *o) {
    if (o->locked) {
        o->unlockT = o->zN;
        o->combUntil = o->zN;
        o->lastP = o->period;
        o->lastPT = o->zN;
    }
    o->resetZ = o->zN;
    o->locked = 0;
    o->cand = 0;
    o->count = 0;
    o->miss = 0;
    o->jobKind = 0;
    o->score = 0;
}

/* Still putting out an estimate (locked, or the tail of one just released)? */
inline bool core_busy(const Core *o) {
    return o->locked || (o->unlockT >= 0 && o->zN - o->unlockT < (int64_t)(o->ls + ZFRAMES + 8) * o->hop + o->latency);
}

inline void core_estimate(const Core *o, int64_t i, f32 &re, f32 &im) {
    const Stage &last = o->st[o->passes - 1];
    if (i >= 0 && i < last.outN) { re = *last.out.r(i); im = *last.out.m(i); }
    else { re = 0; im = 0; }
}

/* ------------------------------------------------------------ IQ front end */

/*
 * In IQ the radar is seen whole: 10-20 kHz of it, where an SSB passband sees
 * two or three. That is a steadier lock and a better template, and it is
 * ahead of any AGC. It also means there can be several radars in the band at
 * once, each with its own rate, so the band is cut up first:
 *
 *   x ──frames──► FFT ──┬─ bins of radar A ─► core A ─┐
 *                       ├─ bins of radar B ─► core B ─┼─► FFT⁻¹ ──(−)──► y
 *                       │                             │            ▲
 *                       └─ power spectrum ─► detector │   x, delayed
 *
 * The frames overlap by half under the root of a Hann window at both ends, so
 * taking a block of bins out, inverse-transforming it at its own size, and
 * overlap-adding gives that slice of the band as a stream at a lower rate,
 * centred on zero: the core's input. Its estimate goes back the same way, into
 * the same bins, and the sum of every radar's is subtracted from x. As in
 * audio, x itself goes through nothing but a delay.
 *
 * The detector is a threshold on the smoothed power spectrum: anything 6 dB
 * over the quiet part of the band and more than 7 kHz wide gets a core.
 * Whether it is a radar is the core's tracker's business, not the detector's:
 * a broadcast station gets a core too, which listens, finds nothing that
 * repeats, and costs next to nothing.
 */

const int NCH = 3;
const f64 REGION_MIN_HZ = 7000; /* the narrowest radars are 10 kHz; data modes stop at about 6 */

struct Channel {
    Core *core;         /* made the first time the slot is used */
    int active;
    int kc;             /* centre bin of the slice, even (see iq_analyse) */
    int d0, d1;         /* the bins it takes, from kc: the region and a margin, no more */
    f64 lo, hi, bw;     /* the region it was made for, Hz from the centre */
    int64_t off;        /* the band's decimated index minus the core's */
    int gone;           /* detector passes since the region was last seen */
    int64_t born;       /* frame it was (re)assigned */
    f32 *or_, *oi;      /* second half of the last slice frame, waiting for the next */
};

struct Iq {
    int N, Nh, M, Mh;
    f64 D;              /* N / M */
    f64 fsc;            /* the cores' rate */
    FFT fN, fM;
    f32 *winN, *winM;
    CRing x;
    int64_t t;
    int64_t aFrame, sFrame;
    f32 *Xr, *Xi, *mr, *mi;
    f32 *psd, *sm, *scratch;
    int psdFrames, detEvery, sinceDet;
    Channel ch[NCH];
    CRing est;
    int64_t estN;
    int delay;          /* samples before a frame of estimate can be made */
    int whole;          /* the stream is narrower than a radar: one core, on all of it */
    int passes;
    f32 lookahead;
    int weightAhead, past;
};

} // namespace

struct Othr {
    f64 fs;
    int iq, supported, latency;
    f32 *in, *inq, *out, *outq;
    int64_t t;

    /* audio: the dry path, the Hilbert transformer and one core */
    Core *core;
    f32 *x;             /* mirrored ring */
    uint32_t xsize, xmask;
    int hd;             /* Hilbert delay */
    f32 *hil;           /* 2*hd + 1 */

    Iq *q;

    /* levels */
    f64 pin, pout, gain;
    int makeup;
};

namespace {

bool iq_init(Othr *o, f32 lookahead_s, int weight_ahead, int past, int passes) {
    Iq *q = alloc<Iq>(1);
    if (!q) return false;
    o->q = q;
    const f64 fs = o->fs;
    q->N = pow2_at_least(0.03 * fs);
    q->Nh = q->N / 2;
    /* The cores run at 24-48 kHz: room for a 30 kHz radar, and for the comb's
     * interpolator, which wants the signal clear of the band's edges. A 12 kHz
     * stream is therefore interpolated, not decimated. */
    q->M = q->N;
    while (fs * q->M / q->N > 48000) q->M /= 2;
    while (fs * q->M / q->N < 24000) q->M *= 2;
    q->Mh = q->M / 2;
    q->D = (f64)q->N / q->M;
    q->fsc = fs / q->D;
    q->passes = passes;
    q->lookahead = lookahead_s;
    q->weightAhead = weight_ahead;
    q->past = past;
    if (!q->fN.init(q->N) || !q->fM.init(q->M)) return false;
    q->winN = alloc<f32>(q->N);
    q->winM = alloc<f32>(q->M);
    const int big = q->N > q->M ? q->N : q->M;
    q->Xr = alloc<f32>(q->N);
    q->Xi = alloc<f32>(q->N);
    q->mr = alloc<f32>(big);
    q->mi = alloc<f32>(big);
    q->psd = alloc<f32>(q->N);
    q->sm = alloc<f32>(q->N);
    q->scratch = alloc<f32>(q->N);
    if (!q->winN || !q->winM || !q->Xr || !q->Xi || !q->mr || !q->mi || !q->psd || !q->sm || !q->scratch) return false;
    for (int i = 0; i < q->N; i++) {
        f64 s, c;
        sincos(2 * PI * i / q->N, s, c);
        q->winN[i] = (f32)xsqrt(0.5 * (1 - c));
    }
    for (int i = 0; i < q->M; i++) {
        f64 s, c;
        sincos(2 * PI * i / q->M, s, c);
        q->winM[i] = (f32)xsqrt(0.5 * (1 - c));
    }
    for (int c = 0; c < NCH; c++) {
        q->ch[c].or_ = alloc<f32>(q->Mh);
        q->ch[c].oi = alloc<f32>(q->Mh);
        if (!q->ch[c].or_ || !q->ch[c].oi) return false;
    }
    /* A 12 kHz stream is narrower than any radar. One that is there fills it
     * edge to edge, so there is no quiet part of the band to measure it
     * against and the detector would never see it. Such a stream gets one core
     * on the whole of it, always, and the core's tracker says whether what is
     * in it repeats. */
    q->whole = fs <= 24000;
    q->detEvery = (int)(0.5 * fs / q->Nh + 0.5);
    if (q->detEvery < 1) q->detEvery = 1;

    /* What a core's latency will be, without making one: core_init's sum. */
    const int cn = pow2_at_least(0.03 * q->fsc);
    const int cAhead = (int)(lookahead_s * q->fsc) + TAPS / 2 + 1;
    const int coreLat = (passes == 1 ? 1 : 2) * (cAhead + (2 + weight_ahead) * (cn / 2)) + 1;
    q->delay = 2 * q->Nh + (int)(q->D * (coreLat + 2)) + 1;
    o->latency = q->delay + 2 * q->Nh + 1;
    return q->x.init(pow2_at_least(o->latency + 2 * q->N + OTHR_MAX_BLOCK))
        && q->est.init(pow2_at_least(4 * q->N + OTHR_MAX_BLOCK));
}

/* Give a region a channel. */
void iq_assign(Othr *o, Channel &c, f64 lo, f64 hi, f64 bw) {
    Iq *q = o->q;
    const f64 wmax = 0.6 * q->fsc;
    f64 mid = 0.5 * (lo + hi), w = hi - lo;
    if (w > wmax) w = wmax; /* wider than a core can take: its middle */
    c.lo = mid - w / 2;
    c.hi = mid + w / 2;
    c.bw = bw < w ? bw : w;
    int kc = (int)xfloor(mid * q->N / o->fs + 0.5);
    kc &= ~1;
    c.kc = kc;
    /* Only its own region goes to the core and comes back: another radar a
     * few kHz away is somebody else's, and to this core's comb it is noise
     * that half lines up (40 Hz and 50 Hz sweeps agree every tenth of a
     * second). */
    const int room = (q->M < q->N ? q->M : q->N) / 2;
    c.d0 = (int)xfloor((c.lo - 1500) * q->N / o->fs) - kc;
    c.d1 = (int)xfloor((c.hi + 1500) * q->N / o->fs) + 1 - kc;
    if (c.d0 < -room) c.d0 = -room;
    if (c.d1 > room) c.d1 = room;
    const f64 fc = kc * o->fs / q->N;
    const f64 a = c.lo - fc - 750, b = c.hi - fc + 750;
    const f64 edges[5] = {a, a + (b - a) / 4, a + (b - a) / 2, a + 3 * (b - a) / 4, b};
    if (!c.core) {
        c.core = alloc<Core>(1);
        if (!c.core || !core_init(c.core, q->fsc, q->lookahead, q->weightAhead, q->past, q->passes, edges, true)) {
            c.core = 0;
            return;
        }
    } else {
        core_reset(c.core);
        for (int i = 0; i < 5; i++) c.core->edges[i] = edges[i];
    }
    for (int i = 0; i < q->Mh; i++) c.or_[i] = c.oi[i] = 0;
    /* The slice frame about to be made is band frame aFrame, whose first
     * finished sample is band index (aFrame - 1) * Mh. */
    c.off = (q->aFrame - 1) * q->Mh - c.core->zN;
    c.active = 1;
    c.gone = 0;
    c.born = q->aFrame;
}

void iq_detect(Othr *o) {
    Iq *q = o->q;
    if (q->whole) {
        if (!q->ch[0].active) iq_assign(o, q->ch[0], -0.425 * o->fs, 0.425 * o->fs, 0);
        return;
    }
    const int N = q->N;
    const f64 df = o->fs / N;
    /* In order of frequency, smoothed over about 1 kHz. */
    int k = (int)(1000 / df);
    if (k < 1) k = 1;
    const int half = k / 2;
    f64 run = 0;
    for (int s = 0; s < N; s++) q->scratch[s] = q->psd[(s + N / 2) & (N - 1)];
    for (int s = -half; s < N; s++) {
        if (s + half < N) run += q->scratch[s + half];
        if (s - half - 1 >= 0) run -= q->scratch[s - half - 1];
        if (s >= 0) q->sm[s] = (f32)(run / (2 * half + 1));
    }
    /* The stream's own filter rolls off at the edges: look inside it. */
    const int e0 = (int)(N * 0.075), e1 = N - e0;
    int n = 0;
    for (int s = e0; s < e1; s++) q->scratch[n++] = q->sm[s];
    const f32 floor = select_kth(q->scratch, n, n / 5);
    const f32 thr = 4 * floor;
    const int gap = (int)(1500 / df);

    for (int c = 0; c < NCH; c++) if (q->ch[c].active) q->ch[c].gone++;

    int s = e0;
    while (s < e1) {
        if (q->sm[s] <= thr) { s++; continue; }
        int a = s, b = s;
        for (;;) {
            while (b < e1 && q->sm[b] > thr) b++;
            int g = b;
            while (g < e1 && g - b < gap && q->sm[g] <= thr) g++;
            if (g < e1 && g - b < gap && q->sm[g] > thr) { b = g; continue; }
            break;
        }
        s = b;
        const f64 lo = (a - N / 2) * df, hi = (b - N / 2) * df;
        if (hi - lo < REGION_MIN_HZ) continue;
        /* its width 6 dB down from its own plateau: what names the radar */
        n = 0;
        for (int i = a; i < b; i++) q->scratch[n++] = q->sm[i];
        const f32 plateau = select_kth(q->scratch, n, n / 2);
        int w0 = a, w1 = b - 1;
        while (w0 < b && q->sm[w0] < plateau / 4) w0++;
        while (w1 > w0 && q->sm[w1] < plateau / 4) w1--;
        const f64 bw = (w1 - w0 + 1) * df;

        /* Somebody's already? */
        int mine = -1;
        for (int c = 0; c < NCH; c++) {
            Channel &ch = q->ch[c];
            if (!ch.active) continue;
            const f64 ov = (hi < ch.hi ? hi : ch.hi) - (lo > ch.lo ? lo : ch.lo);
            const f64 smaller = hi - lo < ch.hi - ch.lo ? hi - lo : ch.hi - ch.lo;
            if (ov > 0.5 * smaller) { mine = c; break; }
        }
        if (mine >= 0) {
            q->ch[mine].gone = 0;
            q->ch[mine].bw = bw < q->ch[mine].hi - q->ch[mine].lo ? bw : q->ch[mine].hi - q->ch[mine].lo;
            continue;
        }
        /* A free slot, or failing that one that has listened for five seconds
         * and found nothing. Never one still putting out an estimate. */
        int slot = -1;
        for (int c = 0; c < NCH && slot < 0; c++) if (!q->ch[c].active) slot = c;
        for (int c = 0; c < NCH && slot < 0; c++) {
            Channel &ch = q->ch[c];
            if (!core_busy(ch.core) && (q->aFrame - ch.born) * q->Nh > 5 * o->fs) slot = c;
        }
        if (slot >= 0) iq_assign(o, q->ch[slot], lo, hi, bw);
    }
    /* A region that has been gone ten seconds gives its channel up. */
    for (int c = 0; c < NCH; c++) {
        Channel &ch = q->ch[c];
        if (ch.active && ch.gone > 20 && !core_busy(ch.core)) ch.active = 0;
    }
}

/* Band frame j: transform it, feed each channel its slice, and keep the
 * spectrum's running power for the detector. */
void iq_analyse(Othr *o) {
    Iq *q = o->q;
    const int N = q->N, M = q->M, Mh = q->Mh;
    const int64_t start = (q->aFrame - 1) * q->Nh;
    const f32 *xr = q->x.r(start), *xi = q->x.m(start);
    for (int i = 0; i < N; i++) { q->Xr[i] = xr[i] * q->winN[i]; q->Xi[i] = xi[i] * q->winN[i]; }
    q->fN.forward(q->Xr, q->Xi);

    const f32 a = q->psdFrames < 2 * q->detEvery ? 1.0f / (q->psdFrames + 1) : 1.0f / (2 * q->detEvery);
    for (int i = 0; i < N; i++) {
        const f32 p = q->Xr[i] * q->Xr[i] + q->Xi[i] * q->Xi[i];
        q->psd[i] += (p - q->psd[i]) * a;
    }
    q->psdFrames++;

    /* The slice is M bins about kc, moved to zero. Moving it is a turn of
     * e^(-j 2 pi kc n / N) counted from the start of each frame, and frames
     * start N/2 apart: with kc even every frame starts on the same phase. */
    const f32 sc = 1.0f / N;
    for (int c = 0; c < NCH; c++) {
        Channel &ch = q->ch[c];
        if (!ch.active) continue;
        for (int i = 0; i < M; i++) q->mr[i] = q->mi[i] = 0;
        for (int d = ch.d0; d < ch.d1; d++) {
            const int src = (ch.kc + d) & (N - 1), dst = d & (M - 1);
            q->mr[dst] = q->Xr[src];
            q->mi[dst] = q->Xi[src];
        }
        q->fM.inverse(q->mr, q->mi);
        for (int i = 0; i < Mh; i++) {
            core_push(ch.core, ch.or_[i] + q->mr[i] * q->winM[i] * sc, ch.oi[i] + q->mi[i] * q->winM[i] * sc);
        }
        for (int i = 0; i < Mh; i++) {
            ch.or_[i] = q->mr[Mh + i] * q->winM[Mh + i] * sc;
            ch.oi[i] = q->mi[Mh + i] * q->winM[Mh + i] * sc;
        }
        /* The core takes its samples a hop at a time. */
        const int hop = ch.core->hop;
        for (int done = 0; done < Mh; done += hop) core_run(ch.core, Mh - done < hop ? Mh - done : hop);
    }
    q->aFrame++;
    if (++q->sinceDet >= q->detEvery || (q->whole && !q->ch[0].active)) {
        q->sinceDet = 0;
        iq_detect(o);
    }
}

/* Band frame j of the estimate: every channel's slice back into its bins. */
void iq_synthesise(Othr *o) {
    Iq *q = o->q;
    const int N = q->N, M = q->M, Nh = q->Nh;
    const int64_t j = q->sFrame;
    bool any = false;
    for (int c = 0; c < NCH; c++) {
        Channel &ch = q->ch[c];
        if (!ch.core || !core_busy(ch.core)) continue;
        const int64_t first = (j - 1) * q->Mh - ch.off;
        bool nz = false;
        for (int i = 0; i < M; i++) {
            f32 re, im;
            core_estimate(ch.core, first + i, re, im);
            q->mr[i] = re * q->winM[i];
            q->mi[i] = im * q->winM[i];
            if (re != 0 || im != 0) nz = true;
        }
        if (!nz) continue;
        q->fM.forward(q->mr, q->mi);
        if (!any) { for (int i = 0; i < N; i++) q->Xr[i] = q->Xi[i] = 0; any = true; }
        for (int d = ch.d0; d < ch.d1; d++) {
            const int dst = (ch.kc + d) & (N - 1), src = d & (M - 1);
            q->Xr[dst] += q->mr[src];
            q->Xi[dst] += q->mi[src];
        }
    }
    const int64_t start = (j - 1) * Nh;
    if (any) {
        q->fN.inverse(q->Xr, q->Xi);
        const f32 sc = (f32)(q->D / N);
        for (int i = 0; i < Nh; i++) {
            q->est.put(start + i, *q->est.r(start + i) + q->Xr[i] * q->winN[i] * sc,
                       *q->est.m(start + i) + q->Xi[i] * q->winN[i] * sc);
        }
        for (int i = Nh; i < N; i++) q->est.put(start + i, q->Xr[i] * q->winN[i] * sc, q->Xi[i] * q->winN[i] * sc);
    } else {
        for (int i = Nh; i < N; i++) q->est.put(start + i, 0, 0);
    }
    q->estN = j * Nh;
    q->sFrame++;
}

int iq_process(Othr *o, int n) {
    Iq *q = o->q;
    const f64 a = 1.0 / o->fs;
    int done = 0;
    while (done < n) {
        int c = n - done;
        if (c > q->Nh) c = q->Nh;
        for (int i = 0; i < c; i++) {
            q->x.put(q->t, o->in[done + i], o->inq[done + i]);
            q->t++;
        }
        while (q->t >= (q->aFrame + 1) * q->Nh) iq_analyse(o);
        while (q->t >= (q->sFrame + 1) * q->Nh + q->delay) iq_synthesise(o);
        for (int i = 0; i < c; i++) {
            const int64_t idx = q->t - c + i - o->latency;
            f32 dr = 0, di = 0, yr = 0, yi = 0;
            if (idx >= 0) {
                dr = *q->x.r(idx);
                di = *q->x.m(idx);
                yr = dr;
                yi = di;
                if (idx < q->estN) { yr -= *q->est.r(idx); yi -= *q->est.m(idx); }
            }
            o->pin += ((f64)dr * dr + (f64)di * di - o->pin) * a;
            o->pout += ((f64)yr * yr + (f64)yi * yi - o->pout) * a;
            o->out[done + i] = yr;
            o->outq[done + i] = yi;
        }
        done += c;
    }
    o->t = q->t;
    return n;
}

/* The i-th radar being tracked, in either mode. */
const Core *radar_core(const Othr *o, int i, const Channel **chp) {
    if (chp) *chp = 0;
    if (!o->supported) return 0;
    if (!o->iq) return i == 0 && o->core->locked ? o->core : 0;
    for (int c = 0; c < NCH; c++) {
        const Channel &ch = o->q->ch[c];
        if (!ch.core || !ch.core->locked) continue;
        if (i-- == 0) { if (chp) *chp = &ch; return ch.core; }
    }
    return 0;
}

} // namespace

/* -------------------------------------------------------------------- API */

extern "C" {

int othr_abi(void) { return OTHR_ABI_VERSION; }

static Othr *create(float fsf, int iq, float lookahead_s, int weight_ahead, int past, int passes) {
    Othr *o = alloc<Othr>(1);
    if (!o) return 0;
    const f64 fs = fsf;
    o->fs = fs;
    o->iq = iq;
    o->in = alloc<f32>(OTHR_MAX_BLOCK);
    o->inq = alloc<f32>(OTHR_MAX_BLOCK);
    o->out = alloc<f32>(OTHR_MAX_BLOCK);
    o->outq = alloc<f32>(OTHR_MAX_BLOCK);
    if (!o->in || !o->inq || !o->out || !o->outq) return 0;
    o->gain = 1;
    passes = passes == 1 ? 1 : 2;

    if (iq) {
        o->supported = fs >= 8000 && fs <= 400000;
        if (!o->supported) return o;
        return iq_init(o, lookahead_s, weight_ahead, past, passes) ? o : 0;
    }

    o->supported = fs >= 8000 && fs <= 24000;
    if (!o->supported) return o;
    o->core = alloc<Core>(1);
    if (!o->core || !core_init(o->core, fs, lookahead_s, weight_ahead, past, passes, AUDIO_EDGES, false)) return 0;

    /* Hilbert transformer: odd taps of 2/(pi m), Blackman-windowed. */
    o->hd = (int)(0.0106 * fs + 0.5);
    o->hil = alloc<f32>(2 * o->hd + 1);
    if (!o->hil) return 0;
    for (int m = -o->hd; m <= o->hd; m++) {
        f64 v = 0;
        if (m & 1) {
            f64 s1, c1, s2, c2;
            sincos(PI * (m + o->hd) / o->hd, s1, c1);
            sincos(2 * PI * (m + o->hd) / o->hd, s2, c2);
            v = 2.0 / (PI * m) * (0.42 - 0.5 * c1 + 0.08 * c2);
        }
        /* stored reversed, so the filter is a plain dot product over x */
        o->hil[o->hd - m] = (f32)v;
    }
    o->latency = o->hd + o->core->latency;
    o->xsize = (uint32_t)pow2_at_least(o->latency + 2 * o->hd + 8);
    o->xmask = o->xsize - 1;
    o->x = alloc<f32>(2 * (size_t)o->xsize);
    return o->x ? o : 0;
}

Othr *othr_create_ex(float fs, float lookahead_s, int weight_ahead, int past, int passes) {
    return create(fs, 0, lookahead_s, weight_ahead, past, passes);
}

Othr *othr_create(float fs) { return create(fs, 0, 0.2f, 1, 8, 2); }

Othr *othr_create_iq_ex(float fs, float lookahead_s, int weight_ahead, int past, int passes) {
    return create(fs, 1, lookahead_s, weight_ahead, past, passes);
}

Othr *othr_create_iq(float fs) { return create(fs, 1, 0.2f, 1, 8, 2); }

float *othr_in(Othr *o) { return o->in; }
float *othr_in_q(Othr *o) { return o->inq; }
float *othr_out(Othr *o) { return o->out; }
float *othr_out_q(Othr *o) { return o->outq; }

void othr_reset(Othr *o) {
    if (!o->supported) return;
    if (!o->iq) { core_reset(o->core); return; }
    for (int c = 0; c < NCH; c++) if (o->q->ch[c].core) core_reset(o->q->ch[c].core);
}

void othr_set(Othr *o, int id, float v) {
    if (id == OTHR_SET_MAKEUP) o->makeup = v != 0;
}

float othr_get(Othr *o, int id) {
    const Core *c = radar_core(o, 0, 0);
    switch (id) {
        case OTHR_GET_LATENCY: return (float)o->latency;
        case OTHR_GET_LOCKED: return c ? 1.0f : 0.0f;
        case OTHR_GET_RATE_HZ: return othr_radar(o, 0, OTHR_RADAR_RATE_HZ);
        case OTHR_GET_SCORE: return o->supported && !o->iq ? (float)o->core->score : othr_radar(o, 0, OTHR_RADAR_SCORE);
        case OTHR_GET_IN_POWER: return (float)o->pin;
        case OTHR_GET_OUT_POWER: return (float)o->pout;
        case OTHR_GET_LOCKED_S: return othr_radar(o, 0, OTHR_RADAR_LOCKED_S);
        case OTHR_GET_SUPPORTED: return (float)o->supported;
        case OTHR_GET_MAKEUP_GAIN: return (float)o->gain;
        case OTHR_GET_LOCKS: {
            if (!o->supported) return 0;
            if (!o->iq) return (float)o->core->locks;
            int64_t n = 0;
            for (int k = 0; k < NCH; k++) if (o->q->ch[k].core) n += o->q->ch[k].core->locks;
            return (float)n;
        }
        case OTHR_GET_RADARS: {
            int n = 0;
            while (radar_core(o, n, 0)) n++;
            return (float)n;
        }
        case OTHR_GET_IQ: return (float)o->iq;
    }
    return 0;
}

float othr_radar(Othr *o, int i, int field) {
    const Channel *ch;
    const Core *c = radar_core(o, i, &ch);
    if (!c) return 0;
    switch (field) {
        case OTHR_RADAR_RATE_HZ: return c->period > 0 ? (float)(c->fs / c->period) : 0;
        case OTHR_RADAR_SCORE: return (float)c->score;
        case OTHR_RADAR_LOCKED_S: return (float)((c->zN - c->lockT) / c->fs);
        case OTHR_RADAR_CENTRE_HZ: return ch ? (float)(0.5 * (ch->lo + ch->hi)) : 0;
        case OTHR_RADAR_WIDTH_HZ: return ch ? (float)ch->bw : 0;
    }
    return 0;
}

int othr_process(Othr *o, int n) {
    if (n < 0 || n > OTHR_MAX_BLOCK) return -1;
    if (!o->supported) {
        for (int i = 0; i < n; i++) { o->out[i] = o->in[i]; o->outq[i] = o->inq[i]; }
        return n;
    }
    if (o->iq) return iq_process(o, n);

    Core *core = o->core;
    const f64 a = 1.0 / o->fs; /* one-second level smoothing */
    int done = 0;
    while (done < n) {
        int c = n - done;
        if (c > core->hop) c = core->hop;
        for (int i = 0; i < c; i++) {
            const f32 v = o->in[done + i];
            const uint32_t k = (uint32_t)o->t & o->xmask;
            o->x[k] = o->x[k + o->xsize] = v;
            o->t++;
            const int64_t zi = o->t - 1 - o->hd; /* the sample the filter is centred on */
            if (zi >= 0) {
                const f32 *__restrict xs = o->x + ((uint32_t)(zi - o->hd) & o->xmask);
                const f32 *__restrict h = o->hil;
                f32 acc = 0;
                const int len = 2 * o->hd + 1;
                for (int j = 0; j < len; j++) acc += h[j] * xs[j];
                core_push(core, xs[o->hd], acc);
            }
        }
        core_run(core, c);

        for (int i = 0; i < c; i++) {
            const int64_t idx = o->t - c + i - o->latency;
            f32 dry = 0, y = 0;
            if (idx >= 0) {
                f32 er, ei;
                core_estimate(core, idx, er, ei);
                dry = o->x[(uint32_t)idx & o->xmask];
                y = dry - er;
            }
            o->pin += ((f64)dry * dry - o->pin) * a;
            o->pout += ((f64)y * y - o->pout) * a;
            if (o->makeup) {
                f64 g = o->pout > 1e-12 ? xsqrt(o->pin / o->pout) : 1;
                if (g < 1) g = 1;
                if (g > 10) g = 10;
                o->gain += (g - o->gain) * a * 4;
                y = (f32)(y * o->gain);
            } else {
                o->gain = 1;
            }
            o->out[done + i] = y;
        }
        done += c;
    }
    return n;
}

} // extern "C"
