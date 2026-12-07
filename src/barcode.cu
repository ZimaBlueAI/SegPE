extern "C" __global__ void resolve(const unsigned long long *reads, unsigned *out,
    const unsigned long long *codes, const unsigned *labels, unsigned n,
    unsigned count, unsigned radius, unsigned unknown) {
    unsigned i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) return;
    unsigned best = radius + 1, label = unknown, tie = 0;
    for (unsigned j = 0; j < count; ++j) {
        unsigned long long x = reads[i] ^ codes[j];
        unsigned d = __popcll((x | (x >> 1)) & 0x5555555555555555ULL);
        if (d > radius || d > best) continue;
        if (d < best) { best = d; label = labels[j]; tie = 0; }
        else if (labels[j] != label) { label = min(label, labels[j]); tie = 1; }
    }
    out[i] = label | (tie << 16);
}
