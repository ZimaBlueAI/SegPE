#[path = "../src/readthrough.rs"]
mod readthrough;
fn main() {
    let ad = b"AGATCGGAAGAGCTAGGCTA";
    let lib = [Some(ad.to_vec())];
    let mut state = 218u32;
    let mut base = || {
        state = state.wrapping_mul(1664525).wrapping_add(1013904223);
        b"ACGT"[(state >> 30) as usize]
    };
    for mode in ["asymmetric", "mate_sub", "tail_sub", "repeat", "unrelated"] {
        let mut counts = [0; 4];
        for k in 0..600 {
            let n = [24, 40, 64][k % 3];
            let mut a = (0..n).map(|_| base()).collect::<Vec<_>>();
            if mode == "repeat" {
                for (j, x) in a.iter_mut().enumerate() {
                    *x = b"AC"[j % 2];
                }
            } else {
                a[6..14].copy_from_slice(&ad[..8]);
            }
            let mut b = a
                .iter()
                .rev()
                .map(|x| match x {
                    b'A' => b'T',
                    b'C' => b'G',
                    b'G' => b'C',
                    _ => b'A',
                })
                .collect::<Vec<_>>();
            if mode == "unrelated" {
                for x in &mut b {
                    *x = base();
                }
            }
            if mode == "mate_sub" {
                b[10] = if b[10] == b'A' { b'C' } else { b'A' };
            }
            let (left, right) = [(1, 6), (6, 2), (14, 1)][k % 3];
            a.extend_from_slice(&ad[..left]);
            b.extend_from_slice(&ad[..right]);
            if mode == "tail_sub" {
                a[n] = b'C';
            }
            let idx = match readthrough::boundary(&a, &b, ad.len(), &lib) {
                Some(p) if p == n => 0,
                Some(p) if p < n => 1,
                Some(_) => 2,
                None => 3,
            };
            counts[idx] += 1;
        }
        println!(
            "{mode} boundary_at_n={} earlier={} later={} abstain={}",
            counts[0], counts[1], counts[2], counts[3]
        );
    }
}
