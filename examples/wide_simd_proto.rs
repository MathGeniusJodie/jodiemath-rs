// Explicit-SIMD prototypes of sin_wide that pick reduce_pi_wide's four window
// words with vpermd instead of the select tree (graveyard: "reduce_pi_wide:
// pick the window words with vpermd"). Same arithmetic as lib.rs's
// reduce_pi_wide::<0> and sin_wide otherwise, so both are bit-identical to
// sin_wide over all 2^32 inputs. LLVM never emits vpermd for the scalar
// select tree, and indexing a const array becomes gathers (13x slower), so
// this needs intrinsics and a vector or slice API.
//
// i5-1145G7, cycles per element, no 4K aliasing: AVX2 (x86-64-v3) 5.43 -> 4.15
// (-23.5%); AVX-512 1.890 -> 1.875 (-0.8%), where the loop is port-0-bound and
// the select tree's port-5 work was free.
//
//   cargo run --release --example wide_simd_proto -- check16|check16x2|check8
//   cargo run --release --example wide_simd_proto -- bench16|bench16x2|bench8 <passes>
//
// bench* uses trig_bench's throughput input mix, for `perf stat -e cycles:u`. For honest
// AVX2 numbers build with RUSTFLAGS="-C target-cpu=x86-64-v3" (and a separate
// CARGO_TARGET_DIR): under target-cpu=native the x8 version gets AVX-512VL.
use std::arch::x86_64::*;
use std::hint::black_box;

const K: [u32; 7] = [0x00000051, 0x7cc1b727, 0x220a94fe, 0x13abe8fa, 0x9a6ee06d, 0xb14acc9e, 0x21c820ff];
const PI_UNIT: f32 = std::f32::consts::PI * (1.0 / 2147483648.0);
const PI_UNIT_LO: f32 = -8.742278e-8 * (1.0 / 2147483648.0);
const KB_EXP: u32 = (1 << 30) >> 24; // sin grid
const SIGMA: f32 = f32::from_bits((KB_EXP - 24) << 23);

#[repr(C, align(64))]
struct Tables16([[u32; 16]; 4]);
static T16: Tables16 = {
    let mut t = [[0; 16]; 4];
    let mut j = 0;
    while j < 4 {
        let mut i = 0;
        while i < 16 {
            t[j][i] = K[(i & 3) + j];
            i += 1;
        }
        j += 1;
    }
    Tables16(t)
};

#[target_feature(enable = "avx512f,avx512vbmi2,avx512bw")]
unsafe fn sin_wide_x16(x: __m512) -> __m512 {
    let b = _mm512_castps_si512(x);
    let set1 = |v: u32| _mm512_set1_epi32(v as i32);
    let set1f = _mm512_set1_ps;
    let u = _mm512_sub_epi32(b, set1(127 << 23));
    // vpshldvd reads the count mod 32, so no `& 31`. Byte 3 of 2u is t; moving
    // it to byte 0 with vpshufb keeps this shift off port 0.
    let cnt = _mm512_shuffle_epi8(
        _mm512_add_epi32(u, u),
        // vpshufb indexes within 128-bit lanes: byte 3 of each dword.
        _mm512_set4_epi32(0x0f0f_0f0f, 0x0b0b_0b0b, 0x0707_0707, 0x0303_0303),
    );
    // vpermd reads index bits 0..3: q is bits 0..1, the rest picks a copy.
    let idx = _mm512_srli_epi32::<28>(u);
    let tab = |j: usize| _mm512_load_si512(T16.0[j].as_ptr() as *const _);
    let w0 = _mm512_permutexvar_epi32(idx, tab(0));
    let w1 = _mm512_permutexvar_epi32(idx, tab(1));
    let w2 = _mm512_permutexvar_epi32(idx, tab(2));
    let w3 = _mm512_permutexvar_epi32(idx, tab(3));
    let x0 = _mm512_shldv_epi32(w0, w1, cnt);
    let x1 = _mm512_shldv_epi32(w1, w2, cnt);
    let x2 = _mm512_shldv_epi32(w2, w3, cnt);
    let n1 = _mm512_cvtepu32_ps(_mm512_and_si512(x1, set1(!0xff)));
    let n2 = _mm512_cvtepu32_ps(_mm512_and_si512(
        _mm512_shldi_epi32::<24>(x1, x2),
        set1(!0xff),
    ));
    let e = KB_EXP;
    let mant = _mm512_and_si512(b, set1(0x007f_ffff));
    let mf = _mm512_castsi512_ps(_mm512_or_si512(mant, set1((e - 25 - 8) << 23)));
    let m = _mm512_or_si512(mant, set1(0x0080_0000));
    let kb = _mm512_fmadd_ps(mf, n1, _mm512_castsi512_ps(set1((e << 23) | 32)));
    let kbi = _mm512_castps_si512(kb);
    let h = _mm512_add_epi32(_mm512_mullo_epi32(m, x0), _mm512_add_epi32(kbi, kbi));
    let c = _mm512_castsi512_ps(set1((e - 1) << 23));
    let l = _mm512_castsi512_ps(_mm512_or_si512(
        _mm512_and_si512(h, set1(0x7f)),
        set1((e - 1) << 23),
    ));
    let lo = _mm512_fmadd_ps(mf, n1, _mm512_sub_ps(l, _mm512_sub_ps(kb, c)));
    let tail_unit = PI_UNIT * (1.0 / 16777216.0) / SIGMA;
    let tail = _mm512_mul_ps(n2, _mm512_mul_ps(mf, set1f(tail_unit)));
    let hi = _mm512_sub_epi32(_mm512_and_si512(h, set1(0x7fff_ff80)), set1(1 << 30));
    let f = _mm512_cvtepi32_ps(hi);
    let d = _mm512_fmadd_ps(lo, set1f(PI_UNIT / SIGMA), _mm512_fmadd_ps(f, set1f(PI_UNIT_LO), tail));
    let r = _mm512_fmadd_ps(f, set1f(PI_UNIT), d);
    // r ^ parity ^ sign(x); off-window lanes (|x| < 1, inf, NaN) take fma(x, 0, x).
    let sgn = _mm512_ternarylogic_epi32::<0x28>(h, b, set1(0x8000_0000)); // (h ^ b) & SIGN
    let off = _mm512_test_epi32_mask(u, set1(128 << 23));
    let xo = _mm512_fmadd_ps(x, _mm512_setzero_ps(), x);
    let r = _mm512_mask_blend_ps(off, _mm512_castsi512_ps(_mm512_xor_si512(_mm512_castps_si512(r), sgn)), xo);
    // sinf_poly
    let (c0, c1, c2, c3) = (-0.166_666_6_f32, 8.3330662e-3f32, -1.9809603e-4f32, 2.6057806e-6f32);
    let y = _mm512_mul_ps(r, r);
    let y2 = _mm512_mul_ps(y, y);
    let x3 = _mm512_fmadd_ps(y, r, _mm512_setzero_ps());
    let a = _mm512_fmadd_ps(set1f(c1), y, set1f(c0));
    let bb = _mm512_fmadd_ps(set1f(c3), y, set1f(c2));
    let p = _mm512_fmadd_ps(bb, y2, a);
    let s = _mm512_fmadd_ps(p, x3, r);
    // clamp_unit: max(-1, s) then min(1, s), NaN passes (operand order as maxps/minps).
    let s = _mm512_max_ps(set1f(-1.0), s);
    _mm512_min_ps(set1f(1.0), s)
}

#[repr(C, align(32))]
struct Tables8([[u32; 8]; 4]);
static T8: Tables8 = {
    let mut t = [[0; 8]; 4];
    let mut j = 0;
    while j < 4 {
        let mut i = 0;
        while i < 8 {
            t[j][i] = K[(i & 3) + j];
            i += 1;
        }
        j += 1;
    }
    Tables8(t)
};

#[target_feature(enable = "avx2,fma")]
unsafe fn sin_wide_x8(x: __m256) -> __m256 {
    let b = _mm256_castps_si256(x);
    let set1 = |v: u32| _mm256_set1_epi32(v as i32);
    let set1f = _mm256_set1_ps;
    let u = _mm256_sub_epi32(b, set1(127 << 23));
    let s = _mm256_and_si256(_mm256_srli_epi32::<23>(u), set1(31));
    // vpermd reads index bits 0..2: q is bits 0..1, bit 2 picks a copy.
    let idx = _mm256_srli_epi32::<28>(u);
    let tab = |j: usize| _mm256_load_si256(T8.0[j].as_ptr() as *const _);
    let w0 = _mm256_permutevar8x32_epi32(tab(0), idx);
    let w1 = _mm256_permutevar8x32_epi32(tab(1), idx);
    let w2 = _mm256_permutevar8x32_epi32(tab(2), idx);
    let w3 = _mm256_permutevar8x32_epi32(tab(3), idx);
    // vpsrlvd gives 0 for a count of 32, so s = 0 needs no special case.
    let rs = _mm256_sub_epi32(set1(32), s);
    let funnel = |hi, lo| _mm256_or_si256(_mm256_sllv_epi32(hi, s), _mm256_srlv_epi32(lo, rs));
    let (x0, x1, x2) = (funnel(w0, w1), funnel(w1, w2), funnel(w2, w3));
    let n1 = _mm256_cvtepi32_ps(_mm256_srli_epi32::<8>(x1));
    let n2 = _mm256_cvtepi32_ps(_mm256_or_si256(
        _mm256_and_si256(_mm256_slli_epi32::<16>(x1), set1(0x00ff_0000)),
        _mm256_srli_epi32::<16>(x2),
    ));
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
    let tail_unit = PI_UNIT * (1.0 / 16777216.0) / SIGMA;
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
    let (c0, c1, c2, c3) = (-0.166_666_6_f32, 8.3330662e-3f32, -1.9809603e-4f32, 2.6057806e-6f32);
    let y = _mm256_mul_ps(r, r);
    let y2 = _mm256_mul_ps(y, y);
    let x3 = _mm256_fmadd_ps(y, r, _mm256_setzero_ps());
    let a = _mm256_fmadd_ps(set1f(c1), y, set1f(c0));
    let bb = _mm256_fmadd_ps(set1f(c3), y, set1f(c2));
    let p = _mm256_fmadd_ps(bb, y2, a);
    let s = _mm256_fmadd_ps(p, x3, r);
    let s = _mm256_max_ps(set1f(-1.0), s);
    _mm256_min_ps(set1f(1.0), s)
}

fn run16(i: &[f32], o: &mut [f32]) {
    for (ic, oc) in i.chunks_exact(16).zip(o.chunks_exact_mut(16)) {
        unsafe { _mm512_storeu_ps(oc.as_mut_ptr(), sin_wide_x16(_mm512_loadu_ps(ic.as_ptr()))) }
    }
}

/// run16 with two independent vectors per iteration. Only helped while the
/// buffers 4K-aliased; without aliasing it measures the same as run16.
fn run16x2(i: &[f32], o: &mut [f32]) {
    for (ic, oc) in i.chunks_exact(32).zip(o.chunks_exact_mut(32)) {
        unsafe {
            let a = sin_wide_x16(_mm512_loadu_ps(ic.as_ptr()));
            let b = sin_wide_x16(_mm512_loadu_ps(ic.as_ptr().add(16)));
            _mm512_storeu_ps(oc.as_mut_ptr(), a);
            _mm512_storeu_ps(oc.as_mut_ptr().add(16), b);
        }
    }
}

fn run8(i: &[f32], o: &mut [f32]) {
    for (ic, oc) in i.chunks_exact(8).zip(o.chunks_exact_mut(8)) {
        unsafe { _mm256_storeu_ps(oc.as_mut_ptr(), sin_wide_x8(_mm256_loadu_ps(ic.as_ptr()))) }
    }
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let mode = a.get(1).map_or("check8", |s| s.as_str());
    let wide = mode.ends_with("16") || mode.ends_with("16x2");
    let ok = if wide {
        is_x86_feature_detected!("avx512f") && is_x86_feature_detected!("avx512vbmi2") && is_x86_feature_detected!("avx512bw")
    } else {
        is_x86_feature_detected!("avx2") && is_x86_feature_detected!("fma")
    };
    assert!(ok, "{mode}: this CPU lacks the needed target features");
    let run = if mode.ends_with("16x2") { run16x2 } else if wide { run16 } else { run8 };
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
        let mut ndiff = 0u64;
        let mut inb = vec![0f32; 1 << 16];
        let mut outb = vec![0f32; 1 << 16];
        for blk in 0..(1u64 << 16) {
            for (k, v) in inb.iter_mut().enumerate() {
                *v = f32::from_bits(((blk << 16) | k as u64) as u32);
            }
            run(&inb, &mut outb);
            for (&x, &y) in inb.iter().zip(outb.iter()) {
                let r = jodiemath_rs::sin_wide(x);
                if r.to_bits() != y.to_bits() {
                    ndiff += 1;
                    if ndiff <= 8 {
                        println!("x={:#010x} got={:#010x} want={:#010x}", x.to_bits(), y.to_bits(), r.to_bits());
                    }
                }
            }
        }
        println!("{mode}: {ndiff} differences from sin_wide over all 2^32 inputs");
        assert_eq!(ndiff, 0);
    }
}
