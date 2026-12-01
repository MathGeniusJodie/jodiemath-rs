// Explicit-SIMD prototypes of sin_wide: what register permutes buy over the
// select tree that scalar source has to use. LLVM never emits vpermd for the
// select tree, and indexing a const array becomes gathers (13x slower), so
// these need intrinsics and a vector or slice API, which the crate doesn't have.
//
// x16 (AVX-512) is a different reducer (graveyard: "reduce_pi_wide:
// byte-granular windows and a 64-bit integer product"), within 1 ulp of
// sin_wide. x8 (AVX2) is lib.rs's reducer with vpermd for the select tree and
// is bit-identical to sin_wide.
//
// i5-1145G7, cycles per element, no 4K aliasing (sin_wide autovectorized ->
// prototype): AVX-512 1.63 -> 1.35, AVX2 (x86-64-v3) 4.9 -> 3.75.
//
//   cargo run --release --example wide_simd_proto -- check16|check8
//   cargo run --release --example wide_simd_proto -- bench16|bench8 <passes>
//
// bench* uses trig_bench's throughput input mix, for `perf stat -e cycles:u`. For honest
// AVX2 numbers build with RUSTFLAGS="-C target-cpu=x86-64-v3" (and a separate
// CARGO_TARGET_DIR): under target-cpu=native the x8 version gets AVX-512VL.
use std::arch::x86_64::*;
use std::hint::black_box;

const K: [u32; 7] = [0x00000051, 0x7cc1b727, 0x220a94fe, 0x13abe8fa, 0x9a6ee06d, 0xb14acc9e, 0x21c820ff];
const PI_UNIT: f32 = std::f32::consts::PI * (1.0 / 2147483648.0);
const PI_UNIT_LO: f32 = -8.742278e-8 * (1.0 / 2147483648.0);
const SIN: [f32; 4] = [-0.1666666, 0.008333069, -0.00019809659, 2.6054365e-6];

#[repr(C, align(64))]
struct Aligned<T>(T);

/// `n <= 64` bits of the window string from bit `start`, zero past its end.
const fn window(start: usize, n: usize) -> u64 {
    let mut v = 0;
    let mut i = start;
    while i < start + n {
        let bit = if i < 224 { (K[i / 32] >> (31 - i % 32)) & 1 } else { 0 };
        v = v << 1 | bit as u64;
        i += 1;
    }
    v
}
/// Byte-granular windows: for `t = 8c + k`, the 32-bit words at bits `8c` and
/// `8c + 32`, and what follows as a float, scaled to radians per unit of
/// `m << k`.
static W0: Aligned<[u32; 16]> = byte_windows(0);
static W1: Aligned<[u32; 16]> = byte_windows(32);
const fn byte_windows(offset: usize) -> Aligned<[u32; 16]> {
    let mut w = [0; 16];
    let mut c = 0;
    while c < 16 {
        w[c] = window(8 * c + offset, 32) as u32;
        c += 1;
    }
    Aligned(w)
}
static F2: Aligned<[f32; 16]> = {
    let mut f = [0.0; 16];
    let mut c = 0;
    while c < 16 {
        let tail = window(8 * c + 64, 64) as f64 * (1.0 / 18446744073709551616.0);
        // Units of W1's low bit, 2^-32 of h's unit, 2^-31 half-turns.
        f[c] = (tail * std::f64::consts::PI / 9223372036854775808.0) as f32;
        c += 1;
    }
    Aligned(f)
};

#[target_feature(enable = "avx512f,avx512vbmi2,avx512bw")]
unsafe fn sin_wide_x16(x: __m512) -> __m512 {
    let b = _mm512_castps_si512(x);
    let set1 = |v: u32| _mm512_set1_epi32(v as i32);
    let set1f = _mm512_set1_ps;
    let u = _mm512_sub_epi32(b, set1(127 << 23));
    // vpermd reads index bits 0..3, which is c; the rest is ignored.
    let idx = _mm512_srli_epi32::<26>(u);
    let w0 = _mm512_permutexvar_epi32(idx, _mm512_load_si512(W0.0.as_ptr() as *const _));
    let w1 = _mm512_permutexvar_epi32(idx, _mm512_load_si512(W1.0.as_ptr() as *const _));
    let f2 = _mm512_permutexvar_ps(idx, _mm512_load_ps(F2.0.as_ptr()));
    // M = m << k, as a float (k goes in the exponent) and from it an integer.
    let mf = _mm512_add_epi32(_mm512_and_si512(u, set1(0x03ff_ffff)), set1(150 << 23));
    let mf = _mm512_castsi512_ps(mf);
    let m = _mm512_cvttps_epi32(mf);
    // M * W1 exactly: 64-bit products of the even and odd lanes.
    let even = _mm512_mul_epu32(m, w1);
    let odd = _mm512_mul_epu32(_mm512_shuffle_epi32::<0xF5>(m), _mm512_shuffle_epi32::<0xF5>(w1));
    let high = _mm512_mask_shuffle_epi32::<0xF5>(odd, 0x5555, even);
    let low = _mm512_mask_shuffle_epi32::<0xA0>(even, 0xAAAA, odd);
    // h = (|x|/pi + 1/2) * 2^31 + 64 (mod 2^32), floored.
    let h = _mm512_add_epi32(_mm512_mullo_epi32(m, w0), high);
    let h = _mm512_add_epi32(h, set1((1 << 30) + 64));
    // (h & 0x7f) - 64 and the 25 bits below it, as one signed word.
    let lo = _mm512_shldi_epi32::<25>(_mm512_xor_si512(h, set1(64)), low);
    let lo = _mm512_cvtepi32_ps(lo);
    let hi = _mm512_sub_epi32(_mm512_and_si512(h, set1(0x7fff_ff80)), set1(1 << 30));
    let f = _mm512_cvtepi32_ps(hi);
    let tail = _mm512_fmadd_ps(mf, f2, _mm512_mul_ps(f, set1f(PI_UNIT_LO)));
    let d = _mm512_fmadd_ps(lo, set1f(PI_UNIT * (1.0 / 33554432.0)), tail);
    let r = _mm512_fmadd_ps(f, set1f(PI_UNIT), d);
    // r ^ parity ^ sign(x); off-window lanes (|x| < 1, inf, NaN) take fma(x, 0, x).
    let sgn = _mm512_ternarylogic_epi32::<0x28>(h, b, set1(0x8000_0000)); // (h ^ b) & SIGN
    let windowed = _mm512_testn_epi32_mask(u, set1(128 << 23));
    let xo = _mm512_castps_si512(_mm512_fmadd_ps(x, _mm512_setzero_ps(), x));
    let r = _mm512_castsi512_ps(_mm512_mask_xor_epi32(xo, windowed, _mm512_castps_si512(r), sgn));
    let y = _mm512_mul_ps(r, r);
    let p = _mm512_fmadd_ps(set1f(SIN[3]), y, set1f(SIN[2]));
    let p = _mm512_fmadd_ps(p, y, set1f(SIN[1]));
    let p = _mm512_fmadd_ps(p, y, set1f(SIN[0]));
    _mm512_fmadd_ps(p, _mm512_fmadd_ps(y, r, _mm512_setzero_ps()), r)
}

static T8: [Aligned<[u32; 8]>; 4] = [t8(0), t8(1), t8(2), t8(3)];
const fn t8(j: usize) -> Aligned<[u32; 8]> {
    let mut t = [0; 8];
    let mut i = 0;
    while i < 8 {
        t[i] = K[(i & 3) + j];
        i += 1;
    }
    Aligned(t)
}

#[target_feature(enable = "avx2,fma")]
unsafe fn sin_wide_x8(x: __m256) -> __m256 {
    const KB_EXP: u32 = (1 << 30) >> 24; // sin grid
    const SIGMA: f32 = f32::from_bits((KB_EXP - 24) << 23);
    let b = _mm256_castps_si256(x);
    let set1 = |v: u32| _mm256_set1_epi32(v as i32);
    let set1f = _mm256_set1_ps;
    let u = _mm256_sub_epi32(b, set1(127 << 23));
    let s = _mm256_and_si256(_mm256_srli_epi32::<23>(u), set1(31));
    // vpermd reads index bits 0..2: q is bits 0..1, bit 2 picks a copy.
    let idx = _mm256_srli_epi32::<28>(u);
    let tab = |j: usize| _mm256_load_si256(T8[j].0.as_ptr() as *const _);
    let w0 = _mm256_permutevar8x32_epi32(tab(0), idx);
    let w1 = _mm256_permutevar8x32_epi32(tab(1), idx);
    let w2 = _mm256_permutevar8x32_epi32(tab(2), idx);
    let w3 = _mm256_permutevar8x32_epi32(tab(3), idx);
    // vpsrlvd gives 0 for a count of 32, so s = 0 needs no special case.
    let rs = _mm256_sub_epi32(set1(32), s);
    let funnel = |hi, lo| _mm256_or_si256(_mm256_sllv_epi32(hi, s), _mm256_srlv_epi32(lo, rs));
    let (x0, x1, x2) = (funnel(w0, w1), funnel(w1, w2), funnel(w2, w3));
    let n1 = _mm256_cvtepi32_ps(_mm256_srli_epi32::<8>(x1));
    let n2 = _mm256_or_si256(
        _mm256_and_si256(_mm256_slli_epi32::<23>(x1), set1(0x7f80_0000)),
        _mm256_srli_epi32::<9>(x2),
    );
    let n2 = _mm256_cvtepi32_ps(n2);
    let e = KB_EXP;
    let mant = _mm256_and_si256(b, set1(0x007f_ffff));
    let mf = _mm256_castsi256_ps(_mm256_or_si256(mant, set1((e - 25) << 23)));
    let m = _mm256_or_si256(mant, set1(0x0080_0000));
    let kb = _mm256_fmadd_ps(mf, n1, _mm256_castsi256_ps(set1((e << 23) | 32)));
    let kbi = _mm256_castps_si256(kb);
    let h = _mm256_add_epi32(_mm256_mullo_epi32(m, x0), _mm256_add_epi32(kbi, kbi));
    let c = _mm256_castsi256_ps(set1((e - 1) << 23));
    let l = _mm256_castsi256_ps(_mm256_or_si256(_mm256_and_si256(h, set1(0x7f)), set1((e - 1) << 23)));
    let lo = _mm256_fmadd_ps(mf, n1, _mm256_sub_ps(l, _mm256_sub_ps(kb, c)));
    let tail_unit = PI_UNIT * (1.0 / 2147483648.0) / SIGMA;
    let tail = _mm256_mul_ps(n2, _mm256_mul_ps(mf, set1f(tail_unit)));
    let hi = _mm256_sub_epi32(_mm256_and_si256(h, set1(0x7fff_ff80)), set1(1 << 30));
    let f = _mm256_cvtepi32_ps(hi);
    let d = _mm256_fmadd_ps(lo, set1f(PI_UNIT / SIGMA), _mm256_fmadd_ps(f, set1f(PI_UNIT_LO), tail));
    let r = _mm256_fmadd_ps(f, set1f(PI_UNIT), d);
    let sgn = _mm256_and_si256(_mm256_xor_si256(h, b), set1(0x8000_0000));
    let r = _mm256_castsi256_ps(_mm256_xor_si256(_mm256_castps_si256(r), sgn));
    // off-window lanes: bit 30 of u, moved to the sign bit for blendv.
    let xo = _mm256_fmadd_ps(x, _mm256_setzero_ps(), x);
    let r = _mm256_blendv_ps(r, xo, _mm256_castsi256_ps(_mm256_add_epi32(u, u)));
    let y = _mm256_mul_ps(r, r);
    let p = _mm256_fmadd_ps(set1f(SIN[3]), y, set1f(SIN[2]));
    let p = _mm256_fmadd_ps(p, y, set1f(SIN[1]));
    let p = _mm256_fmadd_ps(p, y, set1f(SIN[0]));
    _mm256_fmadd_ps(p, _mm256_fmadd_ps(y, r, _mm256_setzero_ps()), r)
}

// Not inlined: under the `passes` loop LLVM rotates 33-40 zmm registers per
// iteration.
#[inline(never)]
fn run16(i: &[f32], o: &mut [f32]) {
    for (ic, oc) in i.chunks_exact(16).zip(o.chunks_exact_mut(16)) {
        unsafe { _mm512_storeu_ps(oc.as_mut_ptr(), sin_wide_x16(_mm512_loadu_ps(ic.as_ptr()))) }
    }
}

#[inline(never)]
fn run8(i: &[f32], o: &mut [f32]) {
    for (ic, oc) in i.chunks_exact(8).zip(o.chunks_exact_mut(8)) {
        unsafe { _mm256_storeu_ps(oc.as_mut_ptr(), sin_wide_x8(_mm256_loadu_ps(ic.as_ptr()))) }
    }
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let mode = a.get(1).map_or("check8", |s| s.as_str());
    let wide = mode.ends_with("16");
    let ok = if wide {
        is_x86_feature_detected!("avx512f") && is_x86_feature_detected!("avx512vbmi2") && is_x86_feature_detected!("avx512bw")
    } else {
        is_x86_feature_detected!("avx2") && is_x86_feature_detected!("fma")
    };
    assert!(ok, "{mode}: this CPU lacks the needed target features");
    let run = if wide { run16 } else { run8 };
    if mode.starts_with("bench") {
        let passes: usize = a.get(2).map_or(10000, |s| s.parse().unwrap());
        let mut s = 99u64;
        // One 64-byte-aligned allocation with out = in + 4096 + GAP floats. A gap of
        // 4..64 floats makes loads 4K-alias stores still in flight, which costs the
        // wide trig up to 13%; the default 256 avoids it.
        let gap: usize = std::env::var("GAP").map_or(256, |g| g.parse().unwrap());
        let mut buf = vec![0f32; 8192 + gap + 16];
        let a0 = (16 - (buf.as_ptr() as usize / 4) % 16) % 16;
        let (input, rest) = buf[a0..].split_at_mut(4096);
        let out = &mut rest[gap..gap + 4096];
        for v in input.iter_mut() {
            s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            let e = 123 + ((s >> 40) as u32) % (255 - 123);
            *v = f32::from_bits(((s >> 32) as u32 & 0x807f_ffff) | (e << 23));
        }
        let input: &[f32] = black_box(input);
        for _ in 0..passes {
            run(input, out);
            black_box(&mut *out);
        }
    } else {
        // Results are never -0 vs +0 apart, so same-sign bit distance is ulps.
        let max_ulp = if wide { 1 } else { 0 };
        let (mut ndiff, mut worst) = (0u64, 0u32);
        let mut inb = vec![0f32; 1 << 16];
        let mut outb = vec![0f32; 1 << 16];
        for blk in 0..(1u64 << 16) {
            for (k, v) in inb.iter_mut().enumerate() {
                *v = f32::from_bits(((blk << 16) | k as u64) as u32);
            }
            run(&inb, &mut outb);
            for (&x, &y) in inb.iter().zip(outb.iter()) {
                let r = jodiemath_rs::sin_wide(x);
                if r.to_bits() != y.to_bits() && !(r.is_nan() && y.is_nan()) {
                    ndiff += 1;
                    let d = r.to_bits().abs_diff(y.to_bits());
                    worst = worst.max(d);
                    if d > max_ulp {
                        println!("x={:#010x} got={:#010x} want={:#010x}", x.to_bits(), y.to_bits(), r.to_bits());
                    }
                }
            }
        }
        println!("{mode}: {ndiff} differences from sin_wide over all 2^32 inputs, at most {worst} ulp");
        assert!(worst <= max_ulp);
    }
}
