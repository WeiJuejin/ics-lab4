/*
 * solver.c - Starter for Cache Lab Bonus.
 * solve() is called once per mystery cache. See solver.h and README.md.
 */
#include <stdio.h>
#include "solver.h"

/* Block-number stride that always lands in set 0: a set index is the block
   number mod 2^s with s <= 9, and 512 = 2^9 is a multiple of every 2^s. */
#define STRIDE 512u

void solve(void)
{
    int b, s, e, cap, k, i, j, hits, wa, policy, trials, misses;

    /* Block size: offsets 1, 2, 4, ... stay inside block 0 until the offset
       reaches 2^b, so the first power-of-two offset that misses is b. */
    cache_flush();
    cache_load(0);
    b = 0;
    while (b < 31 && cache_load(1u << b))
        b++;

    /*
     * Associativity. Blocks whose numbers are multiples of 512 = 2^9 all
     * land in set 0, because a set index is the block number mod 2^s with
     * s <= 9. Fill set 0 with cap of them, then reload them all and count
     * the hits. For cap <= E nothing is evicted, no reload allocates and
     * every reload hits. For cap > E only E of the cap blocks are ever
     * resident, so hits == cap is impossible: all cap reloads hitting would
     * take cap simultaneously resident blocks. Hence hits < cap holds
     * exactly when cap > E, for every replacement policy, and the first
     * cap that fails is E + 1.
     */
    e = 16;
    for (cap = 1; cap <= 17; cap++) {
        cache_flush();
        for (i = 0; i < cap; i++)
            cache_load(i * STRIDE << b);
        hits = 0;
        for (i = 0; i < cap; i++)
            hits += cache_load(i * STRIDE << b);
        if (hits < cap) {
            e = cap - 1;
            break;
        }
    }

    /*
     * Set index bits. Block 2^k maps to set 2^k mod 2^s, which is set 0
     * exactly when k >= s. Fill set 0 with e blocks, load block 2^k once,
     * then reload it and the e fill blocks: with no collision all e+1
     * blocks are resident and all e+1 reloads hit; with a collision they
     * share e lines and hits <= e. The first colliding k is s.
     */
    s = 9;
    for (k = 1; k <= 9; k++) {
        cache_flush();
        for (i = 0; i < e; i++)
            cache_load(i * STRIDE << b);
        cache_load(1u << (b + k));
        hits = cache_load(1u << (b + k));
        for (i = 0; i < e; i++)
            hits += cache_load(i * STRIDE << b);
        if (hits <= e) {
            s = k;
            break;
        }
    }

    /* Write allocate: after a store miss, the same address loads and hits
       exactly when the store brought the block in. */
    cache_flush();
    cache_store(0);
    wa = cache_load(0);

    /*
     * Replacement policy, e > 1 only. Fill the set, hit block 0 (this
     * refreshes the LRU order but leaves FIFO untouched), then insert one
     * more block. LRU evicts block STRIDE, the least recently used line;
     * FIFO evicts block 0, the line loaded first. A random policy evicts
     * block STRIDE with probability 1/e, so over many trials the miss rate
     * of block STRIDE separates the three policies. The cuts sit three
     * standard deviations from the random mean on either side.
     */
    policy = POLICY_LRU;
    if (e > 1) {
        trials = 128 * e;
        misses = 0;
        for (i = 0; i < trials; i++) {
            cache_flush();
            for (j = 0; j < e; j++)
                cache_load(j * STRIDE << b);
            cache_load(0);                          /* refresh block 0 */
            cache_load((uint32_t)e * STRIDE << b);  /* insert, evicting one line */
            if (!cache_load(STRIDE << b))           /* LRU: gone, FIFO: kept */
                misses++;
        }
        if (misses <= trials / (4 * e))
            policy = POLICY_FIFO;
        else if (misses >= trials - trials / (4 * e))
            policy = POLICY_LRU;
        else
            policy = POLICY_RANDOM;
    }

    printf("solve: b=%d s=%d E=%d policy=%s write_allocate=%d\n",
           b, s, e,
           policy == POLICY_LRU ? "LRU" :
           policy == POLICY_FIFO ? "FIFO" : "RANDOM", wa);
    report(b, s, e, policy, wa);
}
