/*
 * NTT-accelerated native C99 prover and public verifier for ZK-SuperSymphony.
 * Zero external dependencies. Uses 4-prime 59-bit CRT-NTT (P ~ 2^235) for exact
 * negacyclic inner products mod (X^d + 1, q) across ZSS1 (d=16), ZSW1 (d=128),
 * and ZSY1 (d=256). Byte-for-byte compatible with terminal.py, wide_terminal.py,
 * and sync_terminal.py in both prove and verify directions.
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

typedef unsigned __int128 u128;

/* ---------- SHA-256 ---------- */
static const uint32_t SHA256_K[64] = {
    0x428a2f98,0x71374491,0xb5c0fbcf,0xe9b5dba5,0x3956c25b,0x59f111f1,0x923f82a4,0xab1c5ed5,
    0xd807aa98,0x12835b01,0x243185be,0x550c7dc3,0x72be5d74,0x80deb1fe,0x9bdc06a7,0xc19bf174,
    0xe49b69c1,0xefbe4786,0x0fc19dc6,0x240ca1cc,0x2de92c6f,0x4a7484aa,0x5cb0a9dc,0x76f988da,
    0x983e5152,0xa831c66d,0xb00327c8,0xbf597fc7,0xc6e00bf3,0xd5a79147,0x06ca6351,0x14292967,
    0x27b70a85,0x2e1b2138,0x4d2c6dfc,0x53380d13,0x650a7354,0x766a0abb,0x81c2c92e,0x92722c85,
    0xa2bfe8a1,0xa81a664b,0xc24b8b70,0xc76c51a3,0xd192e819,0xd6990624,0xf40e3585,0x106aa070,
    0x19a4c116,0x1e376c08,0x2748774c,0x34b0bcb5,0x391c0cb3,0x4ed8aa4a,0x5b9cca4f,0x682e6ff3,
    0x748f82ee,0x78a5636f,0x84c87814,0x8cc70208,0x90befffa,0xa4506ceb,0xbef9a3f7,0xc67178f2
};

typedef struct { uint32_t h[8]; uint8_t buf[64]; uint64_t len; size_t pos; } sha256_ctx;
static inline uint32_t ror32(uint32_t x, unsigned n) { return (x >> n) | (x << (32 - n)); }

static void sha256_compress(sha256_ctx *c, const uint8_t b[64]) {
    uint32_t w[64];
    for (int i = 0; i < 16; i++)
        w[i] = ((uint32_t)b[4*i]<<24)|((uint32_t)b[4*i+1]<<16)|((uint32_t)b[4*i+2]<<8)|b[4*i+3];
    for (int i = 16; i < 64; i++) {
        uint32_t s0 = ror32(w[i-15],7)^ror32(w[i-15],18)^(w[i-15]>>3);
        uint32_t s1 = ror32(w[i-2],17)^ror32(w[i-2],19)^(w[i-2]>>10);
        w[i] = w[i-16] + s0 + w[i-7] + s1;
    }
    uint32_t a=c->h[0],bb=c->h[1],cc=c->h[2],d=c->h[3],e=c->h[4],f=c->h[5],g=c->h[6],hh=c->h[7];
    for (int i = 0; i < 64; i++) {
        uint32_t S1 = ror32(e,6)^ror32(e,11)^ror32(e,25);
        uint32_t ch = (e&f)^((~e)&g);
        uint32_t t1 = hh + S1 + ch + SHA256_K[i] + w[i];
        uint32_t S0 = ror32(a,2)^ror32(a,13)^ror32(a,22);
        uint32_t maj = (a&bb)^(a&cc)^(bb&cc);
        uint32_t t2 = S0 + maj;
        hh=g; g=f; f=e; e=d+t1; d=cc; cc=bb; bb=a; a=t1+t2;
    }
    c->h[0]+=a; c->h[1]+=bb; c->h[2]+=cc; c->h[3]+=d;
    c->h[4]+=e; c->h[5]+=f; c->h[6]+=g; c->h[7]+=hh;
}

static void sha256_init(sha256_ctx *c) {
    c->h[0]=0x6a09e667; c->h[1]=0xbb67ae85; c->h[2]=0x3c6ef372; c->h[3]=0xa54ff53a;
    c->h[4]=0x510e527f; c->h[5]=0x9b05688c; c->h[6]=0x1f83d9ab; c->h[7]=0x5be0cd19;
    c->len = 0; c->pos = 0;
}

static void sha256_update(sha256_ctx *c, const void *data, size_t n) {
    const uint8_t *p = (const uint8_t *)data;
    c->len += n;
    while (n > 0) {
        size_t take = 64 - c->pos;
        if (take > n) take = n;
        memcpy(c->buf + c->pos, p, take);
        c->pos += take; p += take; n -= take;
        if (c->pos == 64) { sha256_compress(c, c->buf); c->pos = 0; }
    }
}

static void sha256_final(sha256_ctx *c, uint8_t out[32]) {
    uint64_t bits = c->len * 8;
    uint8_t pad = 0x80, zero = 0, lenb[8];
    sha256_update(c, &pad, 1);
    while (c->pos != 56) sha256_update(c, &zero, 1);
    for (int i = 0; i < 8; i++) lenb[i] = (uint8_t)(bits >> (56 - 8*i));
    sha256_update(c, lenb, 8);
    for (int i = 0; i < 8; i++) {
        out[4*i]   = (uint8_t)(c->h[i] >> 24);
        out[4*i+1] = (uint8_t)(c->h[i] >> 16);
        out[4*i+2] = (uint8_t)(c->h[i] >> 8);
        out[4*i+3] = (uint8_t)(c->h[i]);
    }
}

/* ---------- Keccak-f[1600] / SHAKE256 ---------- */
static const uint64_t KECCAK_RC[24] = {
    0x0000000000000001ULL,0x0000000000008082ULL,0x800000000000808aULL,0x8000000080008000ULL,
    0x000000000000808bULL,0x0000000080000001ULL,0x8000000080008081ULL,0x8000000000008009ULL,
    0x000000000000008aULL,0x0000000000000088ULL,0x0000000080008009ULL,0x000000008000000aULL,
    0x000000008000808bULL,0x800000000000008bULL,0x8000000000008089ULL,0x8000000000008003ULL,
    0x8000000000008002ULL,0x8000000000000080ULL,0x000000000000800aULL,0x800000008000000aULL,
    0x8000000080008081ULL,0x8000000000008080ULL,0x0000000080000001ULL,0x8000000080008008ULL
};
static const unsigned KECCAK_ROT[24] = {
    1,3,6,10,15,21,28,36,45,55,2,14,27,41,56,8,25,43,62,18,39,61,20,44
};
static const unsigned KECCAK_PI[24] = {
    10,7,11,17,18,3,5,16,8,21,24,4,15,23,19,13,12,2,20,14,22,9,6,1
};
static inline uint64_t rol64(uint64_t x, unsigned n) { return (x << n) | (x >> (64 - n)); }

static void keccak_f1600(uint64_t st[25]) {
    uint64_t bc[5];
    for (int r = 0; r < 24; r++) {
        for (int i = 0; i < 5; i++)
            bc[i] = st[i] ^ st[i+5] ^ st[i+10] ^ st[i+15] ^ st[i+20];
        for (int i = 0; i < 5; i++) {
            uint64_t t = bc[(i+4)%5] ^ rol64(bc[(i+1)%5], 1);
            for (int j = 0; j < 25; j += 5) st[j+i] ^= t;
        }
        uint64_t t = st[1];
        for (int i = 0; i < 24; i++) {
            unsigned j = KECCAK_PI[i];
            bc[0] = st[j];
            st[j] = rol64(t, KECCAK_ROT[i]);
            t = bc[0];
        }
        for (int j = 0; j < 25; j += 5) {
            for (int i = 0; i < 5; i++) bc[i] = st[j+i];
            for (int i = 0; i < 5; i++) st[j+i] ^= (~bc[(i+1)%5]) & bc[(i+2)%5];
        }
        st[0] ^= KECCAK_RC[r];
    }
}

static void shake256(const uint8_t *in, size_t inlen, uint8_t *out, size_t outlen) {
    uint64_t st[25];
    memset(st, 0, sizeof(st));
    const size_t rate = 136;
    while (inlen >= rate) {
        for (size_t i = 0; i < rate / 8; i++) {
            uint64_t v = 0;
            for (int b = 0; b < 8; b++) v |= (uint64_t)in[8*i + b] << (8*b);
            st[i] ^= v;
        }
        keccak_f1600(st);
        in += rate; inlen -= rate;
    }
    uint8_t blk[136];
    memset(blk, 0, rate);
    memcpy(blk, in, inlen);
    blk[inlen] ^= 0x1f;
    blk[rate - 1] ^= 0x80;
    for (size_t i = 0; i < rate / 8; i++) {
        uint64_t v = 0;
        for (int b = 0; b < 8; b++) v |= (uint64_t)blk[8*i + b] << (8*b);
        st[i] ^= v;
    }
    while (outlen > 0) {
        keccak_f1600(st);
        size_t take = outlen < rate ? outlen : rate;
        for (size_t i = 0; i < take; i++)
            out[i] = (uint8_t)(st[i / 8] >> (8 * (i % 8)));
        out += take; outlen -= take;
    }
}

typedef struct {
    uint8_t seed[128];
    size_t seed_len;
    uint64_t counter;
    uint8_t buf[8192];
    size_t pos;
} xof_t;

static void xof_init(xof_t *x, const void *tag, size_t tlen, const void *data, size_t dlen) {
    memcpy(x->seed, tag, tlen);
    memcpy(x->seed + tlen, data, dlen);
    x->seed_len = tlen + dlen;
    x->counter = 0;
    x->pos = 8192;
}

static uint64_t xof_word(xof_t *x) {
    if (x->pos == 8192) {
        uint8_t msg[136];
        memcpy(msg, x->seed, x->seed_len);
        for (int i = 0; i < 8; i++) msg[x->seed_len + i] = (uint8_t)(x->counter >> (8*i));
        shake256(msg, x->seed_len + 8, x->buf, 8192);
        x->counter++;
        x->pos = 0;
    }
    uint64_t v = 0;
    for (int i = 0; i < 8; i++) v |= (uint64_t)x->buf[x->pos + i] << (8*i);
    x->pos += 8;
    return v;
}

static u128 xof_below(xof_t *x, u128 n, int n_bits) {
    if (n > ((u128)1 << 64)) {
        u128 mask = (n_bits == 128) ? ~(u128)0 : (((u128)1 << n_bits) - 1);
        for (;;) {
            uint64_t hi = xof_word(x);
            uint64_t lo = xof_word(x);
            u128 v = (((u128)hi << 64) | lo) & mask;
            if (v < n) return v;
        }
    } else {
        u128 two64 = (u128)1 << 64;
        u128 limit = two64 - (two64 % n);
        for (;;) {
            u128 v = xof_word(x);
            if (v < limit) return v % n;
        }
    }
}

/* ---------- 4-Prime 59-bit CRT-NTT Engine ---------- */
static const uint64_t NTT_P[4] = {
    576460752303421441ULL,
    576460752303419393ULL,
    576460752303418369ULL,
    576460752303415297ULL
};
static const uint64_t NTT_PSI512[4] = {
    477411585040874748ULL,
    77790929280725338ULL,
    39152005512143818ULL,
    164506461897526267ULL
};
static const uint64_t CRT_INV01   = 576179277326708739ULL;
static const uint64_t CRT_INV01_2 = 383368735027972105ULL;
static const uint64_t CRT_INV012_3= 575960291253382721ULL;

static inline uint64_t mul64(uint64_t a, uint64_t b, uint64_t p) {
    return (uint64_t)(((u128)a * b) % p);
}
static inline uint64_t add64(uint64_t a, uint64_t b, uint64_t p) {
    uint64_t s = a + b;
    return s >= p ? s - p : s;
}
static inline uint64_t sub64(uint64_t a, uint64_t b, uint64_t p) {
    return a >= b ? a - b : a + p - b;
}
static uint64_t pow64(uint64_t a, uint64_t e, uint64_t p) {
    uint64_t r = 1;
    while (e) {
        if (e & 1) r = mul64(r, a, p);
        a = mul64(a, a, p);
        e >>= 1;
    }
    return r;
}

typedef struct {
    int d;
    uint64_t fwd_tw[4][256]; /* bit-reversed powers of psi for GS/CT negacyclic NTT */
    uint64_t inv_tw[4][256];
    uint64_t inv_d[4];
    /* Precomputed CRT constants mod q */
    u128 q;
    u128 M0, M01, M012, MP;
    uint64_t p0_mod_p1, p0_mod_p2, p0_mod_p3, p01_mod_p3;
} ntt_ctx_t;

static inline u128 mod_add(u128 a, u128 b, u128 q) { u128 s = a + b; return s >= q ? s - q : s; }
static inline u128 mod_sub(u128 a, u128 b, u128 q) { return a >= b ? a - b : a + q - b; }
static inline u128 mul_pow2_49(u128 x, u128 q) { x = (x << 25) % q; return (x << 24) % q; }
static inline u128 mod_mul(u128 a, u128 b, u128 q) {
    if (q < ((u128)1 << 64)) return (a * b) % q;
    const u128 M = ((u128)1 << 49) - 1;
    u128 a0 = a & M, a1 = a >> 49, b0 = b & M, b1 = b >> 49;
    u128 c0 = (a0 * b0) % q, c1 = (a0 * b1 + a1 * b0) % q, c2 = (a1 * b1) % q;
    u128 t = mod_add(mul_pow2_49(c2, q), c1, q);
    return mod_add(mul_pow2_49(t, q), c0, q);
}

static unsigned bitrev(unsigned x, int logn) {
    unsigned r = 0;
    for (int i = 0; i < logn; i++) { r = (r << 1) | (x & 1); x >>= 1; }
    return r;
}

static void ntt_init(ntt_ctx_t *ctx, int d, u128 q) {
    ctx->d = d;
    ctx->q = q;
    int logd = 0; while ((1 << logd) < d) logd++;
    for (int k = 0; k < 4; k++) {
        uint64_t p = NTT_P[k];
        uint64_t psi = pow64(NTT_PSI512[k], (uint64_t)(256 / d), p);
        uint64_t ipsi = pow64(psi, p - 2, p);
        uint64_t cur = 1, icur = 1;
        for (int i = 0; i < d; i++) {
            unsigned br = bitrev((unsigned)i, logd);
            ctx->fwd_tw[k][br] = cur;
            ctx->inv_tw[k][br] = icur;
            cur = mul64(cur, psi, p);
            icur = mul64(icur, ipsi, p);
        }
        ctx->inv_d[k] = pow64((uint64_t)d, p - 2, p);
    }
    ctx->M0   = (u128)NTT_P[0] % q;
    ctx->M01  = mod_mul(ctx->M0, (u128)NTT_P[1] % q, q);
    ctx->M012 = mod_mul(ctx->M01, (u128)NTT_P[2] % q, q);
    ctx->MP   = mod_mul(ctx->M012, (u128)NTT_P[3] % q, q);
    ctx->p0_mod_p1 = NTT_P[0] % NTT_P[1];
    ctx->p0_mod_p2 = NTT_P[0] % NTT_P[2];
    ctx->p0_mod_p3 = NTT_P[0] % NTT_P[3];
    ctx->p01_mod_p3 = mul64(ctx->p0_mod_p3, NTT_P[1] % NTT_P[3], NTT_P[3]);
}

/* Cooley-Tukey negacyclic forward NTT in-place (standard -> bit-reversed) */
static void ntt_fwd(uint64_t *a, int d, int k, const ntt_ctx_t *ctx) {
    const uint64_t p = NTT_P[k];
    const uint64_t *tw = ctx->fwd_tw[k];
    int t = d;
    for (int m = 1; m < d; m <<= 1) {
        t >>= 1;
        for (int i = 0; i < m; i++) {
            int j1 = 2 * i * t;
            uint64_t s = tw[m + i];
            for (int j = j1; j < j1 + t; j++) {
                uint64_t u = a[j];
                uint64_t v = mul64(a[j + t], s, p);
                a[j] = add64(u, v, p);
                a[j + t] = sub64(u, v, p);
            }
        }
    }
}

/* Gentleman-Sande negacyclic inverse NTT in-place (bit-reversed -> standard) */
static void ntt_inv(uint64_t *a, int d, int k, const ntt_ctx_t *ctx) {
    const uint64_t p = NTT_P[k];
    const uint64_t *tw = ctx->inv_tw[k];
    int t = 1;
    for (int m = d; m > 1; m >>= 1) {
        int h = m >> 1;
        int j1 = 0;
        for (int i = 0; i < h; i++) {
            uint64_t s = tw[h + i];
            for (int j = j1; j < j1 + t; j++) {
                uint64_t u = a[j], v = a[j + t];
                a[j] = add64(u, v, p);
                a[j + t] = mul64(sub64(u, v, p), s, p);
            }
            j1 += 2 * t;
        }
        t <<= 1;
    }
    uint64_t invd = ctx->inv_d[k];
    for (int i = 0; i < d; i++) a[i] = mul64(a[i], invd, p);
}

/* Convert a polynomial in R_q (centered or [0, q-1]) to 4-prime NTT representation: dst[4*d] */
static void poly_to_ntt(uint64_t *dst, const u128 *src, const ntt_ctx_t *ctx) {
    int d = ctx->d;
    for (int k = 0; k < 4; k++) {
        uint64_t p = NTT_P[k];
        uint64_t *lane = dst + k * d;
        for (int i = 0; i < d; i++) lane[i] = (uint64_t)(src[i] % p);
        ntt_fwd(lane, d, k, ctx);
    }
}

/* Convert 4-prime NTT accumulator (4*d uint64_t) back to R_q via inverse NTT + signed Garner CRT */
static void ntt_to_poly_acc(u128 *out, uint64_t *acc, const ntt_ctx_t *ctx) {
    int d = ctx->d;
    for (int k = 0; k < 4; k++) ntt_inv(acc + k * d, d, k, ctx);
    u128 q = ctx->q;
    for (int i = 0; i < d; i++) {
        uint64_t r0 = acc[i];
        uint64_t r1 = acc[d + i];
        uint64_t r2 = acc[2*d + i];
        uint64_t r3 = acc[3*d + i];

        uint64_t c0 = r0;
        uint64_t c1 = mul64(sub64(r1, c0 % NTT_P[1], NTT_P[1]), CRT_INV01, NTT_P[1]);
        uint64_t t2 = add64(c0 % NTT_P[2], mul64(c1 % NTT_P[2], ctx->p0_mod_p2, NTT_P[2]), NTT_P[2]);
        uint64_t c2 = mul64(sub64(r2, t2, NTT_P[2]), CRT_INV01_2, NTT_P[2]);
        uint64_t t3 = add64(c0 % NTT_P[3], mul64(c1 % NTT_P[3], ctx->p0_mod_p3, NTT_P[3]), NTT_P[3]);
        t3 = add64(t3, mul64(c2 % NTT_P[3], ctx->p01_mod_p3, NTT_P[3]), NTT_P[3]);
        uint64_t c3 = mul64(sub64(r3, t3, NTT_P[3]), CRT_INV012_3, NTT_P[3]);

        u128 v = (u128)c0 % q;
        v = mod_add(v, mod_mul((u128)c1 % q, ctx->M0, q), q);
        v = mod_add(v, mod_mul((u128)c2 % q, ctx->M01, q), q);
        v = mod_add(v, mod_mul((u128)c3 % q, ctx->M012, q), q);
        if (c3 > NTT_P[3] / 2) v = mod_sub(v, ctx->MP, q);
        out[i] = mod_add(out[i], v, q);
    }
}

/* Accumulate pointwise product in 4-prime NTT domain: acc += a_ntt * b_ntt */
static inline void ntt_mac(uint64_t *acc, const uint64_t *a_ntt, const uint64_t *b_ntt, int d) {
    for (int k = 0; k < 4; k++) {
        uint64_t p = NTT_P[k];
        uint64_t *c = acc + k * d;
        const uint64_t *a = a_ntt + k * d;
        const uint64_t *b = b_ntt + k * d;
        for (int i = 0; i < d; i++) {
            uint64_t prod = (uint64_t)(((u128)a[i] * b[i]) % p);
            uint64_t s = c[i] + prod;
            c[i] = s >= p ? s - p : s;
        }
    }
}

/* Exact inner product of len polynomials in R_q using pre-transformed b_ntt array */
static void dot_ntt_acc(u128 *out, const u128 *row, const uint64_t *vec_ntt, int len, const ntt_ctx_t *ctx) {
    int d = ctx->d;
    uint64_t acc[4 * 256];
    uint64_t tmp[4 * 256];
    memset(acc, 0, (size_t)4 * d * sizeof(uint64_t));
    for (int j = 0; j < len; j++) {
        const u128 *a = &row[(size_t)j * d];
        int nonzero = 0;
        for (int i = 0; i < d; i++) if (a[i]) { nonzero = 1; break; }
        if (!nonzero) continue;
        poly_to_ntt(tmp, a, ctx);
        ntt_mac(acc, tmp, &vec_ntt[(size_t)j * 4 * d], d);
    }
    ntt_to_poly_acc(out, acc, ctx);
}

/* ---------- Profiles, Sparse Challenges, Field Extension ---------- */
typedef struct {
    char version[5];
    u128 q;
    int q_bits;
    int d;
    int weight;
    int rank;
    int salt;
    int eval_salt;
    int word_bytes;
    u128 iota;
} profile_t;

typedef struct { int pos[64]; int sign[64]; int wt; } sparse_t;

static u128 mod_pow(u128 base, u128 exp, u128 q) {
    u128 res = 1; base %= q;
    while (exp > 0) {
        if (exp & 1) res = mod_mul(res, base, q);
        base = mod_mul(base, base, q);
        exp >>= 1;
    }
    return res;
}

static u128 find_iota(u128 q) {
    for (u128 g = 2; g < 100; g++)
        if (mod_pow(g, (q - 1) >> 1, q) == q - 1)
            return mod_pow(g, (q - 1) >> 2, q);
    return 0;
}

static void challenge_sparse(const uint8_t state[32], const profile_t *p, sparse_t *sp) {
    xof_t x;
    xof_init(&x, "challenge/", 10, state, 32);
    int avail[256];
    for (int i = 0; i < p->d; i++) avail[i] = i;
    int rem = p->d;
    sp->wt = p->weight;
    for (int k = 0; k < p->weight; k++) {
        int idx = (int)xof_below(&x, (u128)rem, 64);
        sp->pos[k] = avail[idx];
        memmove(&avail[idx], &avail[idx + 1], (rem - 1 - idx) * sizeof(int));
        rem--;
        sp->sign[k] = (xof_below(&x, 2, 64) != 0) ? 1 : -1;
    }
}

static void rq_mul_sparse_acc(u128 *out, const sparse_t *sp, const u128 *b, int d, u128 q) {
    for (int k = 0; k < sp->wt; k++) {
        int pos = sp->pos[k], sgn = sp->sign[k];
        if (sgn == 1) {
            for (int j = 0; j < d - pos; j++) out[pos + j] = mod_add(out[pos + j], b[j], q);
            for (int j = d - pos; j < d; j++) out[pos + j - d] = mod_sub(out[pos + j - d], b[j], q);
        } else {
            for (int j = 0; j < d - pos; j++) out[pos + j] = mod_sub(out[pos + j], b[j], q);
            for (int j = d - pos; j < d; j++) out[pos + j - d] = mod_add(out[pos + j - d], b[j], q);
        }
    }
}

static void k_mul(u128 out[8], const u128 a[8], const u128 b[8], u128 q, u128 iota) {
    u128 r[8] = {0};
    for (int i = 0; i < 8; i++) {
        if (!a[i]) continue;
        for (int j = 0; j < 8; j++) {
            if (!b[j]) continue;
            u128 pr = mod_mul(a[i], b[j], q);
            if (i + j < 8) r[i + j] = mod_add(r[i + j], pr, q);
            else r[i + j - 8] = mod_add(r[i + j - 8], mod_mul(pr, iota, q), q);
        }
    }
    memcpy(out, r, sizeof(r));
}

/* ---------- Binary I/O & Helpers ---------- */
typedef struct { const uint8_t *data; size_t len; size_t pos; } reader_t;
static int rd_take(reader_t *r, size_t n, const uint8_t **out) {
    if (r->pos + n > r->len) return 0;
    *out = r->data + r->pos; r->pos += n; return 1;
}
static u128 read_le(const uint8_t *p, int width) {
    u128 v = 0;
    for (int i = 0; i < width; i++) v |= ((u128)p[i]) << (8 * i);
    return v;
}
static void write_le(uint8_t *p, u128 v, int width) {
    for (int i = 0; i < width; i++) p[i] = (uint8_t)(v >> (8 * i));
}
static int rd_rings(reader_t *r, u128 *dst, int count, const profile_t *p) {
    size_t need = (size_t)count * p->d * p->word_bytes;
    const uint8_t *ptr;
    if (!rd_take(r, need, &ptr)) return 0;
    for (int i = 0; i < count * p->d; i++) {
        u128 v = read_le(ptr + (size_t)i * p->word_bytes, p->word_bytes);
        if (v >= p->q) return 0;
        dst[i] = v;
    }
    return 1;
}
static void pack_rings(uint8_t *dst, const u128 *src, int count, const profile_t *p) {
    for (int i = 0; i < count * p->d; i++)
        write_le(dst + (size_t)i * p->word_bytes, src[i], p->word_bytes);
}

static uint8_t *read_file(const char *path, size_t *out_len) {
    FILE *f = fopen(path, "rb");
    if (!f) return NULL;
    fseek(f, 0, SEEK_END);
    long sz = ftell(f);
    if (sz < 0) { fclose(f); return NULL; }
    rewind(f);
    uint8_t *buf = (uint8_t *)malloc((size_t)sz);
    if (!buf) { fclose(f); return NULL; }
    if (fread(buf, 1, (size_t)sz, f) != (size_t)sz) { free(buf); fclose(f); return NULL; }
    fclose(f);
    *out_len = (size_t)sz;
    return buf;
}

static int bitlen_u128(u128 v) { int b = 0; while (v > 0) { b++; v >>= 1; } return b; }

static int init_profile(const uint8_t ver[4], profile_t *p) {
    memset(p, 0, sizeof(*p));
    memcpy(p->version, ver, 4);
    if (memcmp(ver, "ZSS1", 4) == 0) {
        p->q = (u128)9223372036854776261ULL;
        p->d = 16; p->weight = 4; p->rank = 2; p->salt = 4; p->eval_salt = 9; p->word_bytes = 8;
    } else if (memcmp(ver, "ZSW1", 4) == 0) {
        p->q = (u128)4 * 65559 * (((u128)1 << 61) - 1) + 1;
        p->d = 128; p->weight = 32; p->rank = 16; p->salt = 32; p->eval_salt = 97; p->word_bytes = 10;
    } else if (memcmp(ver, "ZSY1", 4) == 0) {
        p->q = (u128)4 * 79 * (((u128)1 << 89) - 1) + 1;
        p->d = 256; p->weight = 64; p->rank = 17; p->salt = 38; p->eval_salt = 42; p->word_bytes = 13;
    } else {
        return 0;
    }
    p->q_bits = bitlen_u128(p->q);
    p->iota = find_iota(p->q);
    return 1;
}

/* Compute opening F * (zw, zr) -> out[height * d] using 4-prime CRT-NTT */
static void compute_opening_ntt(
    u128 *out, const profile_t *p, const ntt_ctx_t *ntt,
    const u128 *A, const u128 *B, const u128 *A1, const u128 *G_ev, const u128 *b_star,
    int cur_m, const u128 *zw, const u128 *zr
) {
    const int d = p->d, kappa = p->rank, salt = p->salt, eval_salt = p->eval_salt;
    const int height = kappa + 8 * (kappa + 1);
    const int hiding_width = salt + 8 * eval_salt;
    memset(out, 0, (size_t)height * d * sizeof(u128));

    /* Pre-transform zw and zr to 4-prime NTT domain once */
    uint64_t *zw_ntt = (uint64_t *)malloc((size_t)cur_m * 4 * d * sizeof(uint64_t));
    uint64_t *zr_ntt = (uint64_t *)malloc((size_t)hiding_width * 4 * d * sizeof(uint64_t));
    for (int j = 0; j < cur_m; j++) poly_to_ntt(&zw_ntt[(size_t)j * 4 * d], &zw[(size_t)j * d], ntt);
    for (int j = 0; j < hiding_width; j++) poly_to_ntt(&zr_ntt[(size_t)j * 4 * d], &zr[(size_t)j * d], ntt);

    /* Top kappa rows: A * zw + B * zr_ord */
    for (int row = 0; row < kappa; row++) {
        dot_ntt_acc(&out[row * d], &A[(size_t)row * cur_m * d], zw_ntt, cur_m, ntt);
        dot_ntt_acc(&out[row * d], &B[(size_t)row * salt * d], zr_ntt, salt, ntt);
    }
    /* Pre-transform A1 and b_star once (reused across all 8 lanes) */
    uint64_t *A1_ntt = (uint64_t *)malloc((size_t)kappa * eval_salt * 4 * d * sizeof(uint64_t));
    uint64_t *bs_ntt = (uint64_t *)malloc((size_t)eval_salt * 4 * d * sizeof(uint64_t));
    for (size_t idx = 0; idx < (size_t)kappa * eval_salt; idx++)
        poly_to_ntt(&A1_ntt[idx * 4 * d], &A1[idx * d], ntt);
    for (int j = 0; j < eval_salt; j++)
        poly_to_ntt(&bs_ntt[(size_t)j * 4 * d], &b_star[(size_t)j * d], ntt);

    /* 8 evaluation lanes */
    for (int lane = 0; lane < 8; lane++) {
        const uint64_t *sl_ntt = &zr_ntt[(size_t)(salt + lane * eval_salt) * 4 * d];
        int base_row = kappa + lane * (kappa + 1);
        for (int row = 0; row < kappa; row++) {
            uint64_t acc[4 * 256];
            memset(acc, 0, (size_t)4 * d * sizeof(uint64_t));
            for (int j = 0; j < eval_salt; j++)
                ntt_mac(acc, &A1_ntt[((size_t)row * eval_salt + j) * 4 * d], &sl_ntt[(size_t)j * 4 * d], d);
            ntt_to_poly_acc(&out[(base_row + row) * d], acc, ntt);
        }
        dot_ntt_acc(&out[(base_row + kappa) * d], &G_ev[(size_t)lane * cur_m * d], zw_ntt, cur_m, ntt);
        uint64_t acc[4 * 256];
        memset(acc, 0, (size_t)4 * d * sizeof(uint64_t));
        for (int j = 0; j < eval_salt; j++)
            ntt_mac(acc, &bs_ntt[(size_t)j * 4 * d], &sl_ntt[(size_t)j * 4 * d], d);
        ntt_to_poly_acc(&out[(base_row + kappa) * d], acc, ntt);
    }
    free(A1_ntt);
    free(bs_ntt);
    free(zw_ntt);
    free(zr_ntt);
}

/* Decode root and derive operators (A, B, A1, G_ev, b_star, target) */
typedef struct {
    profile_t p;
    ntt_ctx_t ntt;
    int m, log_m, height, hiding_width;
    u128 base_bound;
    u128 *A, *B, *A1, *G_ev, *b_star, *target;
} root_state_t;

static int load_root(const uint8_t *inst, size_t inst_len, root_state_t *rs) {
    memset(rs, 0, sizeof(*rs));
    if (inst_len < 6 || !init_profile(inst, &rs->p)) return 0;
    const profile_t *p = &rs->p;
    ntt_init(&rs->ntt, p->d, p->q);
    rs->height = p->rank + 8 * (p->rank + 1);
    rs->hiding_width = p->salt + 8 * p->eval_salt;
    rs->base_bound = (u128)3 * (4 * p->weight + 2);

    reader_t rr = { inst, inst_len, 4 };
    const uint8_t *ptr;
    if (!rd_take(&rr, 2, &ptr)) return 0;
    int m = ptr[0] | (ptr[1] << 8);
    if (m < 2 || m > 4096 || (m & (m - 1))) return 0;
    rs->m = m;
    int log_m = 0; while ((1 << log_m) < m) log_m++;
    rs->log_m = log_m;
    const uint8_t *seed;
    if (!rd_take(&rr, 32, &seed)) return 0;

    u128 point[12][8];
    for (int i = 0; i < log_m; i++) {
        if (!rd_take(&rr, (size_t)8 * p->word_bytes, &ptr)) return 0;
        for (int j = 0; j < 8; j++) {
            point[i][j] = read_le(ptr + (size_t)j * p->word_bytes, p->word_bytes);
            if (point[i][j] >= p->q) return 0;
        }
    }
    rs->b_star = (u128 *)malloc((size_t)p->eval_salt * p->d * sizeof(u128));
    u128 *pub_blk = (u128 *)malloc((size_t)p->d * sizeof(u128));
    rs->target = (u128 *)malloc((size_t)rs->height * p->d * sizeof(u128));
    if (!rd_rings(&rr, rs->b_star, p->eval_salt, p) ||
        !rd_rings(&rr, pub_blk, 1, p) ||
        !rd_rings(&rr, rs->target, rs->height, p) || rr.pos != rr.len) {
        free(pub_blk); return 0;
    }
    for (int j = 0; j < p->d; j++) {
        u128 abs_c = (pub_blk[j] <= p->q / 2) ? pub_blk[j] : (p->q - pub_blk[j]);
        if (abs_c > rs->base_bound) { free(pub_blk); return 0; }
    }

    xof_t kx;
    xof_init(&kx, "public-key/", 11, seed, 32);
    rs->A  = (u128 *)malloc((size_t)p->rank * m * p->d * sizeof(u128));
    rs->B  = (u128 *)malloc((size_t)p->rank * p->salt * p->d * sizeof(u128));
    rs->A1 = (u128 *)malloc((size_t)p->rank * p->eval_salt * p->d * sizeof(u128));
    for (size_t i = 0; i < (size_t)p->rank * m * p->d; i++) rs->A[i] = xof_below(&kx, p->q, p->q_bits);
    for (size_t i = 0; i < (size_t)p->rank * p->salt * p->d; i++) rs->B[i] = xof_below(&kx, p->q, p->q_bits);
    for (size_t i = 0; i < (size_t)p->rank * p->eval_salt * p->d; i++) rs->A1[i] = xof_below(&kx, p->q, p->q_bits);

    u128 (*eqv)[8] = (u128 (*)[8])calloc((size_t)m, sizeof(u128[8]));
    eqv[0][0] = 1;
    int cur_eq = 1;
    for (int lv = 0; lv < log_m; lv++) {
        u128 one_m[8];
        one_m[0] = mod_sub(1, point[lv][0], p->q);
        for (int j = 1; j < 8; j++) one_m[j] = mod_sub(0, point[lv][j], p->q);
        for (int idx = cur_eq - 1; idx >= 0; idx--) {
            u128 tmp[8];
            memcpy(tmp, eqv[idx], sizeof(tmp));
            k_mul(eqv[2*idx], tmp, one_m, p->q, p->iota);
            k_mul(eqv[2*idx + 1], tmp, point[lv], p->q, p->iota);
        }
        cur_eq <<= 1;
    }
    rs->G_ev = (u128 *)calloc((size_t)8 * m * p->d, sizeof(u128));
    for (int lane = 0; lane < 8; lane++)
        for (int col = 0; col < m; col++)
            rs->G_ev[((size_t)lane * m + col) * p->d] = eqv[col][lane];
    free(eqv);

    /* Subtract public block (column 0) via NTT and zero column 0 */
    uint64_t pb_ntt[4 * 256];
    poly_to_ntt(pb_ntt, pub_blk, &rs->ntt);
    for (int row = 0; row < p->rank; row++) {
        u128 prod[256] = {0};
        dot_ntt_acc(prod, &rs->A[(size_t)row * m * p->d], pb_ntt, 1, &rs->ntt);
        for (int j = 0; j < p->d; j++)
            rs->target[row * p->d + j] = mod_sub(rs->target[row * p->d + j], prod[j], p->q);
        memset(&rs->A[(size_t)row * m * p->d], 0, (size_t)p->d * sizeof(u128));
    }
    for (int lane = 0; lane < 8; lane++) {
        int trow = p->rank + lane * (p->rank + 1) + p->rank;
        u128 c0 = rs->G_ev[((size_t)lane * m) * p->d];
        for (int j = 0; j < p->d; j++)
            rs->target[trow * p->d + j] = mod_sub(rs->target[trow * p->d + j], mod_mul(c0, pub_blk[j], p->q), p->q);
        rs->G_ev[((size_t)lane * m) * p->d] = 0;
    }
    free(pub_blk);
    return 1;
}

static int compute_bounds(const root_state_t *rs, int rounds, u128 *out_bound, u128 *out_shift) {
    const profile_t *p = &rs->p;
    if (rounds < 0 || rounds > rs->log_m) return 0;
    u128 bw = rs->base_bound, br = rs->base_bound;
    for (int r = 0; r < rounds; r++) {
        bw *= (1 + p->weight);
        br = (u128)p->weight * br + (u128)(1 + p->weight * p->weight) * 3;
    }
    u128 n_coords = (u128)p->d * ((rs->m >> rounds) + rs->hiding_width);
    u128 shift = (u128)p->weight * (bw > br ? bw : br);
    u128 bound = (u128)8 * n_coords * shift;
    if (bound + 2 * shift >= p->q / 2) return 0;
    *out_bound = bound;
    *out_shift = shift;
    return 1;
}

static void fold_public_inplace(root_state_t *rs, int cur_m, const sparse_t *x, const u128 *d0, const u128 *d2) {
    const profile_t *p = &rs->p;
    const int d = p->d, half = cur_m >> 1;
    for (int row = 0; row < p->rank; row++) {
        for (int j = 0; j < half; j++) {
            u128 acc[256];
            memcpy(acc, &rs->A[((size_t)row * cur_m + j) * d], (size_t)d * sizeof(u128));
            rq_mul_sparse_acc(acc, x, &rs->A[((size_t)row * cur_m + j + half) * d], d, p->q);
            memcpy(&rs->A[((size_t)row * half + j) * d], acc, (size_t)d * sizeof(u128));
        }
    }
    for (int lane = 0; lane < 8; lane++) {
        for (int j = 0; j < half; j++) {
            u128 acc[256];
            memcpy(acc, &rs->G_ev[((size_t)lane * cur_m + j) * d], (size_t)d * sizeof(u128));
            rq_mul_sparse_acc(acc, x, &rs->G_ev[((size_t)lane * cur_m + j + half) * d], d, p->q);
            memcpy(&rs->G_ev[((size_t)lane * half + j) * d], acc, (size_t)d * sizeof(u128));
        }
    }
    u128 *tmp_y = (u128 *)malloc((size_t)rs->height * d * sizeof(u128));
    for (int row = 0; row < rs->height; row++) {
        u128 inner[256];
        memcpy(inner, &rs->target[row * d], (size_t)d * sizeof(u128));
        rq_mul_sparse_acc(inner, x, &d2[row * d], d, p->q);
        memcpy(&tmp_y[row * d], &d0[row * d], (size_t)d * sizeof(u128));
        rq_mul_sparse_acc(&tmp_y[row * d], x, inner, d, p->q);
    }
    memcpy(rs->target, tmp_y, (size_t)rs->height * d * sizeof(u128));
    free(tmp_y);
}

/* ---------- VERIFY COMMAND ---------- */
static int cmd_verify(const char *root_path, const char *proof_path, int expected_rounds) {
    struct timespec t0, t1;
    clock_gettime(CLOCK_MONOTONIC, &t0);

    size_t inst_len = 0, proof_len = 0;
    uint8_t *inst = read_file(root_path, &inst_len);
    uint8_t *proof = read_file(proof_path, &proof_len);
    if (!inst || !proof || proof_len < 5) { fprintf(stderr, "rejected: file\n"); return 1; }

    root_state_t rs;
    if (!load_root(inst, inst_len, &rs)) { fprintf(stderr, "rejected: root\n"); return 1; }
    const profile_t *p = &rs.p;

    reader_t pr = { proof, proof_len, 0 };
    const uint8_t *ptr;
    if (!rd_take(&pr, 4, &ptr) || memcmp(ptr, p->version, 4) != 0) { fprintf(stderr, "rejected: version\n"); return 1; }
    if (!rd_take(&pr, 1, &ptr)) return 1;
    int rounds = ptr[0];
    u128 bound, shift;
    if (rounds != expected_rounds || !compute_bounds(&rs, rounds, &bound, &shift)) {
        fprintf(stderr, "rejected: depth/bounds\n"); return 1;
    }

    uint8_t state[32];
    sha256_ctx sc;
    sha256_init(&sc);
    sha256_update(&sc, "ZSS/terminal/v1/", 16);
    uint8_t rbyte = (uint8_t)rounds;
    sha256_update(&sc, &rbyte, 1);
    sha256_update(&sc, inst, inst_len);
    sha256_final(&sc, state);

    u128 *d0 = (u128 *)malloc((size_t)rs.height * p->d * sizeof(u128));
    u128 *d2 = (u128 *)malloc((size_t)rs.height * p->d * sizeof(u128));
    int cur_m = rs.m;
    for (int r = 0; r < rounds; r++) {
        size_t raw_pos = pr.pos;
        if (!rd_rings(&pr, d0, rs.height, p) || !rd_rings(&pr, d2, rs.height, p)) {
            fprintf(stderr, "rejected: fold decode\n"); return 1;
        }
        sha256_init(&sc);
        sha256_update(&sc, "fold/", 5);
        sha256_update(&sc, state, 32);
        sha256_update(&sc, proof + raw_pos, pr.pos - raw_pos);
        sha256_final(&sc, state);
        sparse_t x;
        challenge_sparse(state, p, &x);
        fold_public_inplace(&rs, cur_m, &x, d0, d2);
        cur_m >>= 1;
    }

    size_t mask_pos = pr.pos;
    u128 *mask_y = (u128 *)malloc((size_t)rs.height * p->d * sizeof(u128));
    if (!rd_rings(&pr, mask_y, rs.height, p)) { fprintf(stderr, "rejected: mask_y\n"); return 1; }
    sha256_init(&sc);
    sha256_update(&sc, "open/", 5);
    sha256_update(&sc, state, 32);
    sha256_update(&sc, proof + mask_pos, pr.pos - mask_pos);
    sha256_final(&sc, state);
    sparse_t c;
    challenge_sparse(state, p, &c);

    int z_blocks = cur_m + rs.hiding_width;
    int resp_w = (bitlen_u128(2 * bound) + 7) / 8;
    u128 *z = (u128 *)malloc((size_t)z_blocks * p->d * sizeof(u128));
    const uint8_t *zptr;
    if (!rd_take(&pr, (size_t)z_blocks * p->d * resp_w, &zptr) || pr.pos != pr.len) {
        fprintf(stderr, "rejected: response decode\n"); return 1;
    }
    for (size_t i = 0; i < (size_t)z_blocks * p->d; i++) {
        u128 a = read_le(zptr + i * resp_w, resp_w);
        if (a > 2 * bound) { fprintf(stderr, "rejected: response bound\n"); return 1; }
        z[i] = (a >= bound) ? (a - bound) : (p->q - (bound - a));
    }

    u128 *lhs = (u128 *)malloc((size_t)rs.height * p->d * sizeof(u128));
    u128 *rhs = (u128 *)malloc((size_t)rs.height * p->d * sizeof(u128));
    compute_opening_ntt(lhs, p, &rs.ntt, rs.A, rs.B, rs.A1, rs.G_ev, rs.b_star,
                        cur_m, z, &z[(size_t)cur_m * p->d]);
    memcpy(rhs, mask_y, (size_t)rs.height * p->d * sizeof(u128));
    for (int row = 0; row < rs.height; row++)
        rq_mul_sparse_acc(&rhs[row * p->d], &c, &rs.target[row * p->d], p->d, p->q);
    if (memcmp(lhs, rhs, (size_t)rs.height * p->d * sizeof(u128)) != 0) {
        fprintf(stderr, "rejected: terminal equation\n"); return 1;
    }

    clock_gettime(CLOCK_MONOTONIC, &t1);
    double ms = (t1.tv_sec - t0.tv_sec) * 1000.0 + (t1.tv_nsec - t0.tv_nsec) / 1e6;
    printf("verified profile=%s blocks=%d rounds=%d bytes=%zu elapsed_ms=%.3f\n",
           p->version, rs.m, rounds, proof_len, ms);
    return 0;
}

/* ---------- PROVE COMMAND ---------- */
static void sample_short(xof_t *rng, u128 *dst, int blocks, int d, u128 bound, u128 q) {
    u128 span = 2 * bound + 1;
    int bits = bitlen_u128(span);
    for (size_t i = 0; i < (size_t)blocks * d; i++) {
        u128 v = xof_below(rng, span, bits);
        dst[i] = (v >= bound) ? (v - bound) : (q - (bound - v));
    }
}

static int os_random_bytes(uint8_t *buf, size_t len) {
    FILE *f = fopen("/dev/urandom", "rb");
    if (!f) return 0;
    size_t got = fread(buf, 1, len, f);
    fclose(f);
    return got == len;
}

static int cmd_prove(const char *root_path, const char *wit_path, const char *proof_path, int rounds, int use_test_seed, uint64_t seed_u64) {
    struct timespec t0, t1;
    clock_gettime(CLOCK_MONOTONIC, &t0);

    size_t inst_len = 0, wit_len = 0;
    uint8_t *inst = read_file(root_path, &inst_len);
    uint8_t *wit_raw = read_file(wit_path, &wit_len);
    if (!inst || !wit_raw) { fprintf(stderr, "error: read input\n"); return 1; }

    root_state_t rs;
    if (!load_root(inst, inst_len, &rs)) { fprintf(stderr, "error: root\n"); return 1; }
    const profile_t *p = &rs.p;
    const int d = p->d;
    u128 bound, shift;
    if (!compute_bounds(&rs, rounds, &bound, &shift)) { fprintf(stderr, "error: bounds\n"); return 1; }

    /* Decode witness file: packed w (m rings) || r (hiding_width rings) */
    reader_t wr = { wit_raw, wit_len, 0 };
    u128 *w = (u128 *)malloc((size_t)rs.m * d * sizeof(u128));
    u128 *r = (u128 *)malloc((size_t)rs.hiding_width * d * sizeof(u128));
    if (!rd_rings(&wr, w, rs.m, p) || !rd_rings(&wr, r, rs.hiding_width, p) || wr.pos != wr.len) {
        fprintf(stderr, "error: witness decode\n"); return 1;
    }

    /* Verify initial opening & norm bound (matching terminal.py prove timing boundary) */
    u128 *chk = (u128 *)malloc((size_t)rs.height * d * sizeof(u128));
    compute_opening_ntt(chk, p, &rs.ntt, rs.A, rs.B, rs.A1, rs.G_ev, rs.b_star, rs.m, w, r);
    if (memcmp(chk, rs.target, (size_t)rs.height * d * sizeof(u128)) != 0) {
        fprintf(stderr, "error: initial opening mismatch\n"); return 1;
    }
    free(chk);

    xof_t rng;
    if (use_test_seed) {
        uint8_t seed_bytes[8];
        for (int i = 0; i < 8; i++) seed_bytes[i] = (uint8_t)(seed_u64 >> (8 * i));
        xof_init(&rng, "native-test/", 12, seed_bytes, 8);
    } else {
        uint8_t entropy[32];
        if (!os_random_bytes(entropy, sizeof(entropy))) {
            fprintf(stderr, "error: /dev/urandom\n"); return 1;
        }
        xof_init(&rng, "native-csprng/", 14, entropy, sizeof(entropy));
    }

    uint8_t state[32];
    sha256_ctx sc;
    sha256_init(&sc);
    sha256_update(&sc, "ZSS/terminal/v1/", 16);
    uint8_t rbyte = (uint8_t)rounds;
    sha256_update(&sc, &rbyte, 1);
    sha256_update(&sc, inst, inst_len);
    sha256_final(&sc, state);

    int resp_w = (bitlen_u128(2 * bound) + 7) / 8;
    size_t ring_bytes = (size_t)d * p->word_bytes;
    size_t proof_size = 5 + (size_t)(2 * rounds + 1) * rs.height * ring_bytes +
                        (size_t)((rs.m >> rounds) + rs.hiding_width) * d * resp_w;
    uint8_t *out = (uint8_t *)malloc(proof_size);
    size_t opos = 0;
    memcpy(out, p->version, 4); out[4] = (uint8_t)rounds; opos = 5;

    int cur_m = rs.m;
    u128 *u0 = (u128 *)malloc((size_t)rs.hiding_width * d * sizeof(u128));
    u128 *u2 = (u128 *)malloc((size_t)rs.hiding_width * d * sizeof(u128));
    u128 *d0 = (u128 *)malloc((size_t)rs.height * d * sizeof(u128));
    u128 *d2 = (u128 *)malloc((size_t)rs.height * d * sizeof(u128));

    for (int rd = 0; rd < rounds; rd++) {
        int half = cur_m >> 1;
        sample_short(&rng, u0, rs.hiding_width, d, 3, p->q);
        sample_short(&rng, u2, rs.hiding_width, d, 3, p->q);

        /* Split A and G_ev into left/right halves of width half */
        u128 *AL = (u128 *)malloc((size_t)p->rank * half * d * sizeof(u128));
        u128 *AR = (u128 *)malloc((size_t)p->rank * half * d * sizeof(u128));
        u128 *GL = (u128 *)malloc((size_t)8 * half * d * sizeof(u128));
        u128 *GR = (u128 *)malloc((size_t)8 * half * d * sizeof(u128));
        for (int row = 0; row < p->rank; row++) {
            memcpy(&AL[(size_t)row * half * d], &rs.A[(size_t)row * cur_m * d], (size_t)half * d * sizeof(u128));
            memcpy(&AR[(size_t)row * half * d], &rs.A[((size_t)row * cur_m + half) * d], (size_t)half * d * sizeof(u128));
        }
        for (int lane = 0; lane < 8; lane++) {
            memcpy(&GL[(size_t)lane * half * d], &rs.G_ev[(size_t)lane * cur_m * d], (size_t)half * d * sizeof(u128));
            memcpy(&GR[(size_t)lane * half * d], &rs.G_ev[((size_t)lane * cur_m + half) * d], (size_t)half * d * sizeof(u128));
        }

        compute_opening_ntt(d0, p, &rs.ntt, AL, rs.B, rs.A1, GL, rs.b_star, half, &w[(size_t)half * d], u0);
        compute_opening_ntt(d2, p, &rs.ntt, AR, rs.B, rs.A1, GR, rs.b_star, half, w, u2);
        free(AL); free(AR); free(GL); free(GR);

        size_t raw_pos = opos;
        pack_rings(out + opos, d0, rs.height, p); opos += (size_t)rs.height * ring_bytes;
        pack_rings(out + opos, d2, rs.height, p); opos += (size_t)rs.height * ring_bytes;

        sha256_init(&sc);
        sha256_update(&sc, "fold/", 5);
        sha256_update(&sc, state, 32);
        sha256_update(&sc, out + raw_pos, opos - raw_pos);
        sha256_final(&sc, state);
        sparse_t x;
        challenge_sparse(state, p, &x);

        fold_public_inplace(&rs, cur_m, &x, d0, d2);
        /* Fold witness w' = x*w_left + w_right and r' = u0 + x*(r + x*u2) */
        u128 *nw = (u128 *)malloc((size_t)half * d * sizeof(u128));
        for (int j = 0; j < half; j++) {
            memcpy(&nw[(size_t)j * d], &w[(size_t)(j + half) * d], (size_t)d * sizeof(u128));
            rq_mul_sparse_acc(&nw[(size_t)j * d], &x, &w[(size_t)j * d], d, p->q);
        }
        memcpy(w, nw, (size_t)half * d * sizeof(u128));
        free(nw);

        u128 *nr = (u128 *)malloc((size_t)rs.hiding_width * d * sizeof(u128));
        for (int j = 0; j < rs.hiding_width; j++) {
            u128 inner[256];
            memcpy(inner, &r[(size_t)j * d], (size_t)d * sizeof(u128));
            rq_mul_sparse_acc(inner, &x, &u2[(size_t)j * d], d, p->q);
            memcpy(&nr[(size_t)j * d], &u0[(size_t)j * d], (size_t)d * sizeof(u128));
            rq_mul_sparse_acc(&nr[(size_t)j * d], &x, inner, d, p->q);
        }
        memcpy(r, nr, (size_t)rs.hiding_width * d * sizeof(u128));
        free(nr);
        cur_m = half;
    }

    /* Final rejection-sampling loop */
    int z_blocks = cur_m + rs.hiding_width;
    u128 *mask = (u128 *)malloc((size_t)z_blocks * d * sizeof(u128));
    u128 *mask_y = (u128 *)malloc((size_t)rs.height * d * sizeof(u128));
    u128 *z = (u128 *)malloc((size_t)z_blocks * d * sizeof(u128));
    int attempts = 0;
    for (;;) {
        attempts++;
        sample_short(&rng, mask, z_blocks, d, bound + shift, p->q);
        compute_opening_ntt(mask_y, p, &rs.ntt, rs.A, rs.B, rs.A1, rs.G_ev, rs.b_star,
                            cur_m, mask, &mask[(size_t)cur_m * d]);
        pack_rings(out + opos, mask_y, rs.height, p);
        uint8_t cstate[32];
        sha256_init(&sc);
        sha256_update(&sc, "open/", 5);
        sha256_update(&sc, state, 32);
        sha256_update(&sc, out + opos, (size_t)rs.height * ring_bytes);
        sha256_final(&sc, cstate);
        sparse_t c;
        challenge_sparse(cstate, p, &c);

        memcpy(z, mask, (size_t)z_blocks * d * sizeof(u128));
        for (int j = 0; j < cur_m; j++)
            rq_mul_sparse_acc(&z[(size_t)j * d], &c, &w[(size_t)j * d], d, p->q);
        for (int j = 0; j < rs.hiding_width; j++)
            rq_mul_sparse_acc(&z[(size_t)(cur_m + j) * d], &c, &r[(size_t)j * d], d, p->q);

        int ok = 1;
        for (size_t i = 0; i < (size_t)z_blocks * d; i++) {
            u128 abs_c = (z[i] <= p->q / 2) ? z[i] : (p->q - z[i]);
            if (abs_c > bound) { ok = 0; break; }
        }
        if (ok) {
            opos += (size_t)rs.height * ring_bytes;
            for (size_t i = 0; i < (size_t)z_blocks * d; i++) {
                u128 enc = (z[i] <= p->q / 2) ? (z[i] + bound) : (bound - (p->q - z[i]));
                write_le(out + opos, enc, resp_w);
                opos += resp_w;
            }
            break;
        }
    }
    if (opos != proof_size) { fprintf(stderr, "error: size mismatch\n"); return 1; }

    FILE *f = fopen(proof_path, "wb");
    if (!f || fwrite(out, 1, proof_size, f) != proof_size) { fprintf(stderr, "error: write\n"); return 1; }
    fclose(f);

    clock_gettime(CLOCK_MONOTONIC, &t1);
    double ms = (t1.tv_sec - t0.tv_sec) * 1000.0 + (t1.tv_nsec - t0.tv_nsec) / 1e6;
    printf("proved profile=%s blocks=%d rounds=%d bytes=%zu attempts=%d elapsed_ms=%.3f\n",
           p->version, rs.m, rounds, proof_size, attempts, ms);
    return 0;
}

int main(int argc, char **argv) {
    if (argc == 5 && strcmp(argv[1], "verify") == 0)
        return cmd_verify(argv[2], argv[3], atoi(argv[4]));
    if (argc == 6 && strcmp(argv[1], "prove") == 0)
        return cmd_prove(argv[2], argv[3], argv[4], atoi(argv[5]), 0, 0);
    if (argc == 8 && strcmp(argv[1], "prove") == 0 && strcmp(argv[6], "--test-seed") == 0)
        return cmd_prove(argv[2], argv[3], argv[4], atoi(argv[5]), 1, (uint64_t)strtoull(argv[7], NULL, 10));
    fprintf(stderr, "Usage:\n  %s verify <root> <proof> <rounds>\n  %s prove <root> <wit> <proof> <rounds> [--test-seed <u64>]\n",
            argv[0], argv[0]);
    return 2;
}
