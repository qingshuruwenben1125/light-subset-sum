/* Plane k stores the kth bit of the exact subset count for each target sum.
   Descending word order lets each item contribute once, including weight zero. */
static void dp_count(void) {
    for (int i = 1; i < WORDS; ++i) {
        if (T.w[i]) {
            fprintf(stderr, "target too large for exact bitset counting DP\n");
            exit(2);
        }
    }
    uint64_t target = T.w[0];
    if (target > UINT64_MAX - 64 || (target / 64 + 1) > SIZE_MAX / sizeof(uint64_t)) {
        fprintf(stderr, "target too large for exact bitset counting DP\n");
        exit(2);
    }
    size_t words = (size_t)(target / 64 + 1);
    unsigned last_bit = target & 63;
    uint64_t last_mask = UINT64_MAX >> (63 - last_bit);
    uint64_t *plane[65] = {checked_alloc(words, sizeof(uint64_t), 1)};
    plane[0][0] = 1;
    unsigned digits = 1;
    uint64_t upper = 0;

    for (int i = 0; i < n; ++i) {
        if (big_cmp(&A[i], &T) > 0) continue;
        uint64_t weight = A[i].w[0];
        size_t word_shift = (size_t)(weight / 64);
        unsigned bit_shift = weight & 63;
        unsigned active = digits;
        upper += weight < target - upper ? weight : target - upper;
        size_t top = (size_t)(upper / 64);
        nodes += top + 1 - word_shift;

        for (size_t cursor = top + 1; cursor > word_shift;) {
            size_t dst = --cursor, src = dst - word_shift;
            uint64_t carry = 0;
            for (unsigned k = 0; k < active; ++k) {
                uint64_t prior = plane[k][dst], shifted = plane[k][src] << bit_shift;
                if (bit_shift && src) shifted |= plane[k][src - 1] >> (64 - bit_shift);
                uint64_t either = prior ^ shifted;
                plane[k][dst] = either ^ carry;
                carry = (prior & shifted) | (either & carry);
            }
            if (dst == words - 1) carry &= last_mask;
            if (carry) {
                if (digits == active) plane[digits++] = checked_alloc(words, sizeof(uint64_t), 1);
                plane[active][dst] = carry;
            }
        }
    }
    table_bytes = words * sizeof(uint64_t) * digits;
    uint64_t flag = UINT64_C(1) << last_bit;
    for (unsigned k = 0; k < digits; ++k) {
        if (!(plane[k][words - 1] & flag)) continue;
        if (k == 64) {
            fprintf(stderr, "solution count exceeds uint64_t\n");
            exit(3);
        }
        n_solutions |= UINT64_C(1) << k;
    }
    for (unsigned k = 0; k < digits; ++k) free(plane[k]);
}
