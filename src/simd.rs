//! Vectorised sequence primitives with runtime dispatch.
//!
//! The previous `simd_ops` module was a placeholder: `reverse_complement_avx2`
//! and `sequence_search_avx2` were declared `unsafe` and gated behind
//! `is_x86_feature_detected!`, but both simply called the scalar path, so the
//! advertised AVX2/NEON acceleration did not exist. These are the real kernels.
//!
//! Every entry point writes into a caller-owned buffer so the hot loop in
//! `merge_pe` allocates nothing, and each has a scalar fallback that the tests
//! check the vector paths against.

/// Complement a single base. Anything outside `ACGT` becomes `N`, matching the
/// long-standing scalar behaviour (lowercase included — it is not preserved).
#[inline]
pub fn complement_base(base: u8) -> u8 {
    match base {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        _ => b'N',
    }
}

fn reverse_complement_scalar(src: &[u8], dst: &mut [u8]) {
    let n = src.len();
    for (i, &b) in src.iter().enumerate() {
        dst[n - 1 - i] = complement_base(b);
    }
}

fn reverse_scalar(src: &[u8], dst: &mut [u8]) {
    let n = src.len();
    for (i, &b) in src.iter().enumerate() {
        dst[n - 1 - i] = b;
    }
}

// ---------------------------------------------------------------------------
// x86_64 / AVX2
// ---------------------------------------------------------------------------

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn reverse_complement_avx2(src: &[u8], dst: &mut [u8]) {
    use std::arch::x86_64::*;

    let n = src.len();
    // Reverses the bytes of each 128-bit lane; combined with a lane swap this
    // reverses the full 32-byte vector.
    let rev = _mm256_setr_epi8(
        15, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1, 0, 15, 14, 13, 12, 11, 10, 9, 8, 7, 6,
        5, 4, 3, 2, 1, 0,
    );
    let va = _mm256_set1_epi8(b'A' as i8);
    let vc = _mm256_set1_epi8(b'C' as i8);
    let vg = _mm256_set1_epi8(b'G' as i8);
    let vt = _mm256_set1_epi8(b'T' as i8);
    let vn = _mm256_set1_epi8(b'N' as i8);

    let mut i = 0usize;
    while i + 32 <= n {
        let v = _mm256_loadu_si256(src.as_ptr().add(i) as *const __m256i);

        // Exact byte comparisons rather than a nibble table, so stray bytes that
        // happen to share a low nibble with a base still fall through to N.
        let mut out = vn;
        out = _mm256_blendv_epi8(out, vt, _mm256_cmpeq_epi8(v, va));
        out = _mm256_blendv_epi8(out, vg, _mm256_cmpeq_epi8(v, vc));
        out = _mm256_blendv_epi8(out, vc, _mm256_cmpeq_epi8(v, vg));
        out = _mm256_blendv_epi8(out, va, _mm256_cmpeq_epi8(v, vt));

        let shuffled = _mm256_shuffle_epi8(out, rev);
        let reversed = _mm256_permute2x128_si256(shuffled, shuffled, 0x01);

        _mm256_storeu_si256(dst.as_mut_ptr().add(n - i - 32) as *mut __m256i, reversed);
        i += 32;
    }

    while i < n {
        dst[n - 1 - i] = complement_base(src[i]);
        i += 1;
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn reverse_avx2(src: &[u8], dst: &mut [u8]) {
    use std::arch::x86_64::*;

    let n = src.len();
    let rev = _mm256_setr_epi8(
        15, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1, 0, 15, 14, 13, 12, 11, 10, 9, 8, 7, 6,
        5, 4, 3, 2, 1, 0,
    );
    let mut i = 0usize;
    while i + 32 <= n {
        let v = _mm256_loadu_si256(src.as_ptr().add(i) as *const __m256i);
        let shuffled = _mm256_shuffle_epi8(v, rev);
        let reversed = _mm256_permute2x128_si256(shuffled, shuffled, 0x01);
        _mm256_storeu_si256(dst.as_mut_ptr().add(n - i - 32) as *mut __m256i, reversed);
        i += 32;
    }
    while i < n {
        dst[n - 1 - i] = src[i];
        i += 1;
    }
}

// ---------------------------------------------------------------------------
// aarch64 / NEON  (Apple M-series, Grace, and other ARMv8 cores)
//
// NEON is part of the ARMv8-A baseline, so these need no runtime probe.
// ---------------------------------------------------------------------------

#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn reverse_complement_neon(src: &[u8], dst: &mut [u8]) {
    use std::arch::aarch64::*;

    let n = src.len();
    let va = vdupq_n_u8(b'A');
    let vc = vdupq_n_u8(b'C');
    let vg = vdupq_n_u8(b'G');
    let vt = vdupq_n_u8(b'T');
    let vn = vdupq_n_u8(b'N');

    let mut i = 0usize;
    while i + 16 <= n {
        let v = vld1q_u8(src.as_ptr().add(i));

        let mut out = vn;
        out = vbslq_u8(vceqq_u8(v, va), vt, out);
        out = vbslq_u8(vceqq_u8(v, vc), vg, out);
        out = vbslq_u8(vceqq_u8(v, vg), vc, out);
        out = vbslq_u8(vceqq_u8(v, vt), va, out);

        // vrev64q reverses within each 64-bit half; swapping the halves via
        // vextq then completes the 16-byte reversal.
        let r = vrev64q_u8(out);
        let reversed = vextq_u8(r, r, 8);

        vst1q_u8(dst.as_mut_ptr().add(n - i - 16), reversed);
        i += 16;
    }

    while i < n {
        dst[n - 1 - i] = complement_base(src[i]);
        i += 1;
    }
}

#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn reverse_neon(src: &[u8], dst: &mut [u8]) {
    use std::arch::aarch64::*;

    let n = src.len();
    let mut i = 0usize;
    while i + 16 <= n {
        let v = vld1q_u8(src.as_ptr().add(i));
        let r = vrev64q_u8(v);
        let reversed = vextq_u8(r, r, 8);
        vst1q_u8(dst.as_mut_ptr().add(n - i - 16), reversed);
        i += 16;
    }
    while i < n {
        dst[n - 1 - i] = src[i];
        i += 1;
    }
}

// ---------------------------------------------------------------------------
// Dispatch
// ---------------------------------------------------------------------------

fn fill_reverse_complement(src: &[u8], dst: &mut [u8]) {
    debug_assert_eq!(src.len(), dst.len());
    #[cfg(target_arch = "x86_64")]
    {
        if is_x86_feature_detected!("avx2") {
            unsafe { reverse_complement_avx2(src, dst) };
            return;
        }
    }
    #[cfg(target_arch = "aarch64")]
    {
        unsafe { reverse_complement_neon(src, dst) };
        return;
    }
    #[allow(unreachable_code)]
    reverse_complement_scalar(src, dst)
}

fn fill_reverse(src: &[u8], dst: &mut [u8]) {
    debug_assert_eq!(src.len(), dst.len());
    #[cfg(target_arch = "x86_64")]
    {
        if is_x86_feature_detected!("avx2") {
            unsafe { reverse_avx2(src, dst) };
            return;
        }
    }
    #[cfg(target_arch = "aarch64")]
    {
        unsafe { reverse_neon(src, dst) };
        return;
    }
    #[allow(unreachable_code)]
    reverse_scalar(src, dst)
}

/// Reverse-complement `src` into `dst`, reusing `dst`'s allocation.
pub fn reverse_complement_into(src: &[u8], dst: &mut Vec<u8>) {
    dst.clear();
    dst.resize(src.len(), 0);
    fill_reverse_complement(src, dst.as_mut_slice());
}

/// Reverse `src` into `dst`, reusing `dst`'s allocation.
pub fn reverse_into(src: &[u8], dst: &mut Vec<u8>) {
    dst.clear();
    dst.resize(src.len(), 0);
    fill_reverse(src, dst.as_mut_slice());
}

/// Which kernel the current CPU will use, for logging.
pub fn active_backend() -> &'static str {
    #[cfg(target_arch = "x86_64")]
    {
        if is_x86_feature_detected!("avx2") {
            return "AVX2";
        }
        return "scalar (x86_64, no AVX2)";
    }
    #[cfg(target_arch = "aarch64")]
    {
        return "NEON";
    }
    #[allow(unreachable_code)]
    "scalar"
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rc_ref(s: &[u8]) -> Vec<u8> {
        let mut v: Vec<u8> = s.iter().rev().map(|&b| complement_base(b)).collect();
        v.shrink_to_fit();
        v
    }

    #[test]
    fn reverse_complement_matches_scalar_across_lengths() {
        // Cover sub-vector, exact-vector and ragged-tail lengths for both the
        // 32-byte AVX2 stride and the 16-byte NEON stride.
        let alphabet = b"ACGTNacgtX";
        let mut seed: u64 = 0x9E3779B97F4A7C15;
        let mut rnd = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };
        let mut buf = Vec::new();
        for len in 0..200usize {
            let s: Vec<u8> = (0..len)
                .map(|_| alphabet[(rnd() % alphabet.len() as u64) as usize])
                .collect();
            reverse_complement_into(&s, &mut buf);
            assert_eq!(buf, rc_ref(&s), "len={} src={:?}", len, s);
        }
    }

    #[test]
    fn reverse_matches_scalar_across_lengths() {
        let mut seed: u64 = 0x1234_5678_9ABC_DEF0;
        let mut rnd = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };
        let mut buf = Vec::new();
        for len in 0..200usize {
            let s: Vec<u8> = (0..len).map(|_| (rnd() % 256) as u8).collect();
            reverse_into(&s, &mut buf);
            let expect: Vec<u8> = s.iter().rev().copied().collect();
            assert_eq!(buf, expect, "len={}", len);
        }
    }

    #[test]
    fn non_acgt_becomes_n() {
        let mut buf = Vec::new();
        // 'Q' is 0x51 and shares its low nibble with 'A' (0x41): a nibble-table
        // implementation would mistranslate it.
        reverse_complement_into(b"QQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQQ", &mut buf);
        assert!(buf.iter().all(|&b| b == b'N'), "got {:?}", buf);

        reverse_complement_into(b"acgt", &mut buf);
        assert_eq!(&buf, b"NNNN");
    }

    #[test]
    fn reverse_complement_is_an_involution_on_acgt() {
        let s = b"ACGTACGTTTTTGGGGCCCCAAAATCGATCGATCGATCGAAACCCGGGTTT";
        let mut once = Vec::new();
        let mut twice = Vec::new();
        reverse_complement_into(s, &mut once);
        reverse_complement_into(&once, &mut twice);
        assert_eq!(&twice[..], &s[..]);
    }
}
