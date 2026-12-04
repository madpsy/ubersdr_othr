/*
 * shim.cpp - the freestanding runtime: memory, and the mem* functions the
 * compiler may call on its own. No libc is linked into the WebAssembly module,
 * so it imports nothing.
 *
 * Memory is one bump arena from the linker's __heap_base, growing the
 * WebAssembly memory as it needs to. Nothing is freed: an instance allocates
 * everything in othr_create and lives as long as its module does: a new stream
 * is a new instance of the module.
 *
 * Built natively (the bench and the tests' reference), it is malloc.
 */
#include "othr.h"

#ifdef __wasm__

extern unsigned char __heap_base;

#define PAGE 65536u

static uintptr_t g_brk;

extern "C" void *othr_alloc(size_t n) {
    if (!g_brk) g_brk = ((uintptr_t)&__heap_base + 15) & ~(uintptr_t)15;
    n = (n + 15) & ~(size_t)15;
    if (n == 0) n = 16;
    const uintptr_t start = g_brk;
    if (n > (uintptr_t)0 - start) return 0;
    const uintptr_t end = start + n;
    const uintptr_t have = (uintptr_t)__builtin_wasm_memory_size(0) * PAGE;
    if (end > have) {
        const uintptr_t pages = (end - have + PAGE - 1) / PAGE;
        if (__builtin_wasm_memory_grow(0, pages) == (size_t)-1) return 0;
    }
    g_brk = end; /* fresh WebAssembly memory reads as zero */
    return (void *)start;
}

/* The compiler is told (build.sh: -fno-builtin-mem*) not to turn these loops
 * into calls to themselves. */
extern "C" void *memset(void *d, int c, size_t n) {
    unsigned char *p = (unsigned char *)d;
    while (n--) *p++ = (unsigned char)c;
    return d;
}

extern "C" void *memcpy(void *d, const void *s, size_t n) {
    unsigned char *p = (unsigned char *)d;
    const unsigned char *q = (const unsigned char *)s;
    if (n >= 16 && (((uintptr_t)p | (uintptr_t)q) & 3) == 0) {
        uint32_t *w = (uint32_t *)p;
        const uint32_t *r = (const uint32_t *)q;
        for (size_t i = 0, m = n / 4; i < m; i++) w[i] = r[i];
        p += n & ~(size_t)3;
        q += n & ~(size_t)3;
        n &= 3;
    }
    while (n--) *p++ = *q++;
    return d;
}

extern "C" void *memmove(void *d, const void *s, size_t n) {
    unsigned char *p = (unsigned char *)d;
    const unsigned char *q = (const unsigned char *)s;
    if (p < q) {
        while (n--) *p++ = *q++;
    } else if (p > q) {
        p += n;
        q += n;
        while (n--) *--p = *--q;
    }
    return d;
}

#else

#include <stdlib.h>

extern "C" void *othr_alloc(size_t n) { return calloc(1, n ? n : 1); }

#endif
