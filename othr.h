/*
 * othr.h - over-the-horizon radar canceller for demodulated audio.
 *
 * An OTH radar repeats its waveform exactly, sweep after sweep, for as long as
 * it dwells: that is what its own Doppler processing needs. In SSB audio it is
 * a buzz at the sweep rate (40 Hz for the Russian 29B6, 25/50 Hz for the
 * British one on Cyprus, a handful of rates for the Chinese ones), and because
 * it repeats it can be predicted from the sweeps either side and subtracted,
 * leaving what does not repeat: the station under it.
 *
 * One instance is one stream at one sample rate, of one of two kinds:
 *
 *   audio  demodulated (SSB, AM), mono, 8-24 kHz: othr_create. One radar.
 *   IQ     the complex baseband, I and Q, 8-384 kHz: othr_create_iq. Every
 *          radar in the band, each found and tracked on its own; and because
 *          the whole 10-20 kHz of each is seen, a steadier lock and a little
 *          more taken out than audio manages from the 2-3 kHz it sees.
 *
 * Samples go in and come out in blocks, delayed by a fixed
 * othr_get(OTHR_GET_LATENCY) samples whether or not a radar is present, so
 * locking and releasing never glitch.
 *
 * Freestanding: no libc, no imports. shim.cpp is the runtime.
 */
#ifndef OTHR_H
#define OTHR_H

#include <stddef.h>
#include <stdint.h>

#define OTHR_ABI_VERSION 2
#define OTHR_MAX_BLOCK 4096

#ifdef __cplusplus
extern "C" {
#endif

typedef struct Othr Othr;

/* Parameters, othr_set(). */
enum {
    OTHR_SET_MAKEUP = 0, /* 1: bring the cleaned audio back up to the input's level */
};

/* Readings, othr_get(). */
enum {
    OTHR_GET_LATENCY = 0,   /* samples of delay through the stage */
    OTHR_GET_LOCKED = 1,    /* 1 while a radar is being tracked */
    OTHR_GET_RATE_HZ = 2,   /* its repetition rate */
    OTHR_GET_SCORE = 3,     /* how radar-like the audio is, 0..1 */
    OTHR_GET_IN_POWER = 4,  /* smoothed mean square in */
    OTHR_GET_OUT_POWER = 5, /* and out, before make-up gain */
    OTHR_GET_LOCKED_S = 6,  /* seconds since the lock was made */
    OTHR_GET_SUPPORTED = 7, /* 0 if the sample rate is one this cannot run at */
    OTHR_GET_MAKEUP_GAIN = 8,
    OTHR_GET_LOCKS = 9,     /* locks made since create */
    OTHR_GET_RADARS = 10,   /* radars being tracked now: 0 or 1 in audio */
    OTHR_GET_IQ = 11,       /* 1 for an IQ instance */
};

/* What is known of one radar, othr_radar(). */
enum {
    OTHR_RADAR_RATE_HZ = 0,
    OTHR_RADAR_SCORE = 1,
    OTHR_RADAR_LOCKED_S = 2,
    OTHR_RADAR_CENTRE_HZ = 3, /* IQ: where it is, from the centre of the stream */
    OTHR_RADAR_WIDTH_HZ = 4,  /* IQ: how wide, 6 dB down; 0 when it fills a narrow stream edge to edge */
};

int othr_abi(void);

/* fs in Hz. Returns 0 if memory ran out. A rate outside 8-24 kHz gives an
 * instance that passes audio through (OTHR_GET_SUPPORTED says so). */
Othr *othr_create(float fs);

/* The same, with the knobs the bench uses: seconds of look-ahead for the comb,
 * frames of look-ahead for the weights, past sweeps in the template, passes. */
Othr *othr_create_ex(float fs, float lookahead_s, int weight_ahead, int past, int passes);

/* IQ instances: I in othr_in/othr_out, Q in othr_in_q/othr_out_q. */
Othr *othr_create_iq(float fs);
Othr *othr_create_iq_ex(float fs, float lookahead_s, int weight_ahead, int past, int passes);

float *othr_in(Othr *o);
float *othr_in_q(Othr *o);
float *othr_out(Othr *o);
float *othr_out_q(Othr *o);

/* Process n (<= OTHR_MAX_BLOCK) samples from othr_in() into othr_out(). */
int othr_process(Othr *o, int n);

/* Forget the radar (a retune): the tracker starts again. Audio is not dropped. */
void othr_reset(Othr *o);

/* Field `field` of radar i, 0 <= i < othr_get(OTHR_GET_RADARS). */
float othr_radar(Othr *o, int i, int field);

void othr_set(Othr *o, int id, float v);
float othr_get(Othr *o, int id);

/* shim.cpp */
void *othr_alloc(size_t n);

#ifdef __cplusplus
}
#endif

#endif
