# faster? f32 math functions
Attempting to provide faster implementations of common f32 math functions with a similar level of accuracy to the standard library.
There are also perfectly rounded variants and faster-but-sloppier variants.

All functions auto-vectorize, it's a hard requirement.

# precision

Every number below is generated: `tools/readme_stats.sh` re-runs all of it and rewrites the tables in
place (`--tables` just re-renders the last run). ulp distance against an f64 reference rounded to f32
(`examples/accuracy.rs`). 1-arg rows are exhaustive over their domain (`accuracy thorough`: every f32 bit
pattern the row's filter admits, `2^32` = all of them); 2-arg rows are fuzzed, see `inputs`. A row's
domain is its `measure!` filter in `examples/accuracy.rs`. `(+)` = measured on the function's documented
precondition domain. `std` is Rust's std over the same domain, where it has the function.

<!-- BEGIN generated:accuracy -->
| function                      | avg ulp | max ulp | std avg | std max |   inputs |                                                    worst x |
|:------------------------------|--------:|--------:|--------:|--------:|---------:|-----------------------------------------------------------:|
| `cbrt`                        |  0.2813 |       3 |  0.0000 |       0 |     2^32 |                                                2.04189e-40 |
| `cbrt_accurate`               |  0.0000 |       1 |  0.0000 |       0 |     2^32 |                                              2.4120957e-38 |
| `cbrt_fast (+)`               | 57.3676 |     554 |  0.0000 |       0 | 2.13e+09 |                                               4.2535296e37 |
| `cbrt_unchecked (+)`          |  0.2824 |       3 |  0.0000 |       0 | 4.26e+09 |                                               1.303716e-38 |
| `cbrt_accurate_unchecked (+)` |  0.0000 |       1 |  0.0000 |       0 | 3.07e+09 |                                                1.42385e-17 |
| `rcbrt`                       |  0.1174 |       1 |       - |       - |     2^32 |                                                      7e-45 |
| `pow_3_2`                     |  0.1692 |       1 |       - |       - | 2.14e+09 |                                              1.6408968e-30 |
| `pow_2_3`                     |  0.1032 |       1 |       - |       - |     2^32 |                                                      4e-45 |
| `log_2`                       |  0.0028 |       1 |  0.0001 |       1 |     2^32 |                                                   1.12e-42 |
| `log_2_unchecked (+)`         |  0.0057 |       1 |  0.0001 |       1 | 2.13e+09 |                                              1.1807558e-38 |
| `exp2`                        |  0.0264 |       1 |  0.0001 |       1 | 2.25e+09 |                                               8.5991324e-8 |
| `exp2_checked`                |  0.0138 |       1 |  0.0001 |       1 |     2^32 |                                               8.5991324e-8 |
| `exp10`                       |  0.0307 |       2 |       - |       - | 2.22e+09 |                                               -3.7629665e1 |
| `exp10_checked`               |  0.0082 |       1 |       - |       - | 2.22e+09 |                                               2.5885969e-8 |
| `sin (\|x\|<2^24*pi)`         |  0.0457 |       2 |  0.0028 |       1 | 2.56e+09 |                                                1.3414527e0 |
| `cos (\|x\|<2^22*pi)`         |  0.0833 |       2 |  0.0022 |       1 | 2.53e+09 |                                               1.7422438e-4 |
| `sin_wide (all f32)`          |  0.1269 |       2 |  0.0068 |       1 |     2^32 |                                                1.3414527e0 |
| `cos_wide (all f32)`          |  0.1270 |       2 |  0.0066 |       1 |     2^32 |                                                 2.835277e0 |
| `sinpi (all f32)`             |  0.1969 |       2 |       - |       - |     2^32 |                                                9.947858e-3 |
| `cospi (all f32)`             |  0.0578 |       2 |       - |       - |     2^32 |                                               5.5447224e-5 |
| `tanpi (all f32)`             |  0.0327 |       2 |       - |       - |     2^32 |                                               3.2719934e-1 |
| `sinc_unnormalized (\|x\|<1e6)` |  0.0716 |       2 |       - |       - | 2.46e+09 |                                                 6.25657e-2 |
| `ln`                          |  0.0036 |       1 |  0.0001 |       1 |     2^32 |                                                   9.14e-43 |
| `ln_unchecked (+)`            |  0.0073 |       1 |  0.0001 |       1 | 2.13e+09 |                                              1.1772184e-38 |
| `log10`                       |  0.0034 |       1 |  0.0000 |       1 |     2^32 |                                                   5.93e-43 |
| `log10_unchecked (+)`         |  0.0069 |       1 |  0.0000 |       1 | 2.13e+09 |                                              1.1778674e-38 |
| `log1p`                       |  0.0249 |       2 |  0.0000 |       1 |     2^32 |                                               1.3032487e-1 |
| `log1pmx`                     |  0.0632 |       3 |       - |       - |     2^32 |                                                3.722855e-1 |
| `log2p1`                      |  0.0324 |       2 |       - |       - |     2^32 |                                                7.450616e-8 |
| `log10p1`                     |  0.0387 |       2 |       - |       - |     2^32 |                                                6.306496e-2 |
| `exp`                         |  0.0707 |       3 |  0.0001 |       1 | 2.24e+09 |                                                1.5595897e1 |
| `exp_narrow`                  |  0.0707 |       3 |  0.0001 |       1 | 2.24e+09 |                                                1.5595897e1 |
| `expm1`                       |  0.0081 |       2 |  0.0000 |       0 | 2.24e+09 |                                                3.621128e-1 |
| `expm1_narrow`                |  0.0081 |       2 |  0.0000 |       0 | 2.24e+09 |                                                3.621128e-1 |
| `expm1_checked`               |  0.0042 |       2 |  0.0000 |       0 |     2^32 |                                                3.621128e-1 |
| `exp_checked`                 |  0.0042 |       1 |  0.0001 |       1 |     2^32 |                                               5.9604645e-8 |
| `exp_m1_over_x_narrow`        |  0.0170 |       2 |       - |       - | 2.24e+09 |                                               3.5792866e-1 |
| `exp2m1`                      |  0.0400 |       2 |       - |       - |     2^32 |                                                5.000016e-1 |
| `exp10m1`                     |  0.0946 |       3 |       - |       - |     2^32 |                                               1.5052298e-1 |
| `sinh`                        |  0.0608 |       3 |  0.0000 |       1 | 2.24e+09 |                                               2.0394178e-1 |
| `cosh`                        |  0.0244 |       2 |  0.0000 |       0 | 2.24e+09 |                                               3.4671992e-1 |
| `sinh_throughput`             |  0.0795 |       4 |  0.0000 |       1 | 2.24e+09 |                                                7.560597e-1 |
| `cosh_throughput`             |  0.0487 |       3 |  0.0000 |       0 | 2.24e+09 |                                               9.6372455e-1 |
| `sinh_narrow`                 |  0.0608 |       3 |  0.0000 |       1 | 2.24e+09 |                                               2.0394178e-1 |
| `cosh_narrow`                 |  0.0244 |       2 |  0.0000 |       0 | 2.24e+09 |                                               3.4671992e-1 |
| `sinh_checked`                |  0.0317 |       3 |  0.0000 |       1 |     2^32 |                                               2.0394178e-1 |
| `cosh_checked`                |  0.0128 |       2 |  0.0000 |       0 |     2^32 |                                               3.4671992e-1 |
| `coshm1`                      |  0.0220 |       3 |       - |       - |     2^32 |                                                 2.085061e0 |
| `tanh`                        |  0.0440 |       2 |  0.0000 |       0 | 2.22e+09 |                                               6.2427483e-2 |
| `tanh_grad`                   |  0.1318 |       4 |       - |       - | 2.22e+09 |                                               8.9032984e-1 |
| `sigmoid`                     |  0.0909 |       3 |       - |       - | 2.24e+09 |                                              -5.0497115e-2 |
| `sigmoid_grad`                |  0.1308 |       4 |       - |       - | 2.24e+09 |                                                1.7806597e0 |
| `logsigmoid (\|x\|<80)`       |  0.0752 |       3 |       - |       - | 2.24e+09 |                                               4.3275338e-1 |
| `logsigmoid_checked`          |  0.0394 |       3 |       - |       - | 4.28e+09 |                                               4.3275338e-1 |
| `gelu (\|x\|<=10*sqrt2)`      |  0.1309 |       6 |       - |       - | 2.19e+09 |                                                -1.321733e0 |
| `gelu (all finite f32)`       |  0.0671 |       6 |       - |       - | 4.28e+09 |                                                -1.321733e0 |
| `silu`                        |  0.1082 |       4 |       - |       - | 2.24e+09 |                                              -2.6796955e-1 |
| `silu_checked`                |  0.0453 |       5 |       - |       - | 4.28e+09 |                                               -3.2044985e0 |
| `softsign`                    |  0.0412 |       1 |       - |       - | 4.28e+09 |                                                4.214685e-8 |
| `asinh`                       |  0.0069 |       1 |  0.0000 |       1 |     2^32 |                                                4.429333e-4 |
| `acosh`                       |  0.0030 |       1 |  0.0000 |       1 |     2^32 |                                                1.0000006e0 |
| `atanh`                       |  0.0037 |       2 |  0.0369 |  363409 |     2^32 |                                               2.5002798e-1 |
| `asin`                        |  0.0158 |       2 |  0.0000 |       0 |     2^32 |                                                6.062731e-2 |
| `asind`                       |  0.0195 |       4 |       - |       - |     2^32 |                                               5.0003934e-1 |
| `asinpi`                      |  0.0057 |       2 |       - |       - |     2^32 |                                                5.000009e-1 |
| `acos`                        |  0.0022 |       2 |  0.0000 |       1 |     2^32 |                                               5.4030454e-1 |
| `acosd`                       |  0.0641 |       4 |       - |       - |     2^32 |                                                8.481021e-1 |
| `acospi`                      |  0.0438 |       3 |       - |       - |     2^32 |                                                8.796542e-3 |
| `atan`                        |  0.0627 |       3 |  0.0000 |       1 |     2^32 |                                                9.360248e-1 |
| `atan_latency`                |  0.0516 |       3 |  0.0000 |       1 |     2^32 |                                                1.0077639e0 |
| `atan_bounded`                |  0.0431 |       3 |  0.0000 |       1 | 2.13e+09 |                                                9.360248e-1 |
| `atand`                       |  0.0582 |       3 |       - |       - |     2^32 |                                               1.0878966e-3 |
| `tan (\|x\|<2^22*pi)`         |  0.0942 |       4 |  0.0000 |       0 | 2.53e+09 |                                                 6.110602e5 |
| `tan_wide`                    |  0.2307 |       3 |       - |       - |     2^32 |                                               9.9448454e-1 |
| `erf`                         |  0.0270 |       3 |       - |       - |     2^32 |                                               2.1674643e-1 |
| `erfc (\|x\|<=10)`            |  0.1217 |       6 |       - |       - | 2.19e+09 |                                                1.7139885e0 |
| `erfinv`                      |  0.0472 |       3 |       - |       - | 2.13e+09 |                                                 7.95631e-1 |
| `erfc_inv`                    |  0.3801 |       4 |       - |       - | 1.07e+09 |                                               1.5448519e-8 |
| `logit`                       |  0.0504 |       3 |       - |       - | 1.07e+09 |                                                3.456839e-1 |
| `srgb_to_linear`              |  0.0823 |       7 |       - |       - | 1.07e+09 |                                                8.461098e-2 |
| `linear_to_srgb`              |  0.1209 |       8 |       - |       - | 1.07e+09 |                                               3.4453226e-3 |
| `atan2`                       |  0.0661 |       3 |  0.0000 |       0 | 1.00e+07 |                                               3.373309e-19 |
| `atan2_latency`               |  0.0622 |       3 |  0.0000 |       0 | 1.00e+07 |                                                5.711285e18 |
| `atan2_unchecked (+)`         |  0.0660 |       3 |  0.0000 |       0 | 1.00e+07 |                                             -1.2636623e-33 |
| `atan2_pos`                   |  0.0621 |       3 |  0.0000 |       0 | 1.00e+07 |                                               2.0524904e-8 |
| `xlogy`                       |  0.1293 |       2 |       - |       - | 1.00e+07 |                                                5.118248e36 |
| `xlog1py`                     |  0.0975 |       3 |       - |       - | 1.00e+07 |                                             -4.2693671e-16 |
| `rsqrt`                       |  0.2599 |       1 |       - |       - | 2.14e+09 |                                                      4e-45 |
| `sqrt1pm1`                    |  0.2053 |       2 |       - |       - | 3.20e+09 |                                               4.1295314e-7 |
| `hypot3`                      |  0.0038 |       1 |       - |       - | 1.00e+07 |                x=1.3378555e14,y=2.4303084e-2,z=1.373468e12 |
| `rnorm3`                      |  0.0072 |       2 |       - |       - | 1.00e+07 |                 x=3.885292e6,y=6.9928085e6,z=-1.9862841e10 |
| `hypot4`                      |  0.0021 |       1 |       - |       - | 1.00e+07 | w=-5.155415e10,x=5.3304037e10,y=-9.05402e-5,z=-9.706332e13 |
| `rnorm4`                      |  0.0039 |       2 |       - |       - | 1.00e+07 |  w=-9.738718e12,x=6.147192e10,y=-3.520599e13,z=2.3639505e2 |
| `diff_of_products`            |  0.0240 |       1 |       - |       - | 6.49e+07 |                                             -1.3023296e-34 |
| `cross2`                      |  0.0241 |       1 |       - |       - | 6.49e+07 |                                                 4.53504e24 |
| `ldexp`                       |  0.0000 |       0 |       - |       - | 2.00e+07 |                                                  x=0e0,n=0 |
| `powf`                        |  0.0033 |       1 |  0.0000 |       1 | 4.99e+06 |                                               3.8115063e28 |
| `powf_pos`                    |  0.0065 |       1 |  0.0000 |       1 | 2.50e+06 |                                               1.0624464e38 |
| `powf_unchecked (+)`          |  0.0065 |       1 |  0.0000 |       1 | 2.49e+06 |                                               6.6717234e-6 |
| `fmod`                        |  0.0000 |       0 |       - |       - | 8.84e+05 |                                                        0e0 |
| `fmod_unchecked (+)`          |  0.0000 |       0 |       - |       - | 8.83e+05 |                                                        0e0 |
| `fmod_checked`                |  0.0000 |       0 |       - |       - | 5.34e+06 |                                                        0e0 |
<!-- END generated:accuracy -->

- Every `_unchecked` function is bit-identical to its checked sibling on its own domain, and `powf_pos`
  to `powf` for x > 0 (see their doc comments; `examples/unchecked_parity.rs`).
- `silu_checked` trades max for avg against `silu` -- see its doc comment.
- `erfinv`: almost all of the average is one number, the effective leading coefficient `1+c0` of the
  central poly, which is what every `|x|` under ~0.06 computes.
- `erfc_inv`: 81% of the domain's bit patterns take the far-tail branch, so its poly sets this row.
- `fmod`: `|x/y| < 1000` with near-integer quotients excluded; matches Rust's `%`.

Sub-domain bands and naive baselines (the narrow `sin`/`cos` rows past their domain are garbage by
contract; the `_wide` tier is what covers all of f32):

<!-- BEGIN generated:accuracy-bands -->
| row                      |         avg ulp |    max ulp |   inputs |
|:-------------------------|----------------:|-----------:|---------:|
| `sin \|x\|<=pi/4`        |          0.0010 |          1 | 2.12e+09 |
| `sin \|x\|<=10`          |          0.0077 |          2 | 2.19e+09 |
| `sin \|x\|<=1000`        |          0.0198 |          2 | 2.30e+09 |
| `sin \|x\|<=1e6`         |          0.0357 |          2 | 2.46e+09 |
| `sin [1e3,1e5)`          |          0.2527 |          2 | 1.10e+08 |
| `sin_wide [1e3,1e5)`     |          0.2523 |          2 | 1.10e+08 |
| `sin [1e5,1.3e7)`        |          0.2809 |          2 | 1.18e+08 |
| `sin_wide [1e5,1.3e7)`   |          0.2522 |          2 | 1.18e+08 |
| `sin [1.3e7,1e8)`        |  337896086.8740 | 2194039715 | 4.93e+07 |
| `sin_wide [1.3e7,1e8)`   |          0.2522 |          2 | 4.93e+07 |
| `sin [1e8,1e10)`         | 1277967960.5234 | 2671421137 | 1.12e+08 |
| `sin_wide [1e8,1e10)`    |          0.2522 |          2 | 1.12e+08 |
| `sin [1e10,1e13)`        | 1828371281.3905 | 3204448256 | 1.67e+08 |
| `sin_wide [1e10,1e13)`   |          0.2522 |          2 | 1.67e+08 |
| `sin [1e13,1e15)`        | 2132492643.6429 | 3204448256 | 1.11e+08 |
| `sin_wide [1e13,1e15)`   |          0.2522 |          2 | 1.11e+08 |
| `sin [1e15,3.4e38)`      | 2138952448.2860 | 3204448256 | 1.31e+09 |
| `sin_wide [1e15,3.4e38)` |          0.2522 |          2 | 1.31e+09 |
| `cos \|x\|<=pi/4`        |          0.0494 |          2 | 2.12e+09 |
| `cos \|x\|<=10`          |          0.0555 |          2 | 2.19e+09 |
| `cos \|x\|<=1000`        |          0.0650 |          2 | 2.30e+09 |
| `cos \|x\|<=1e6`         |          0.0779 |          2 | 2.46e+09 |
| `cos [1e3,1e5)`          |          0.2524 |          2 | 1.10e+08 |
| `cos_wide [1e3,1e5)`     |          0.2520 |          2 | 1.10e+08 |
| `cos [1e5,1.3e7)`        |          0.2809 |          2 | 1.18e+08 |
| `cos_wide [1e5,1.3e7)`   |          0.2522 |          2 | 1.18e+08 |
| `cos [1.3e7,1e8)`        | 1015144977.4156 | 2214573574 | 4.93e+07 |
| `cos_wide [1.3e7,1e8)`   |          0.2522 |          2 | 4.93e+07 |
| `cos [1e8,1e10)`         | 1291443513.8390 | 2711729072 | 1.12e+08 |
| `cos_wide [1e8,1e10)`    |          0.2523 |          2 | 1.12e+08 |
| `cos [1e10,1e13)`        | 1886395367.2903 | 3204448256 | 1.67e+08 |
| `cos_wide [1e10,1e13)`   |          0.2523 |          2 | 1.67e+08 |
| `cos [1e13,1e15)`        | 2137113767.9392 | 3204448256 | 1.11e+08 |
| `cos_wide [1e13,1e15)`   |          0.2522 |          2 | 1.11e+08 |
| `cos [1e15,3.4e38)`      | 2139094843.7518 | 3204448256 | 1.31e+09 |
| `cos_wide [1e15,3.4e38)` |          0.2522 |          2 | 1.31e+09 |
| `asin(x)/PI (naive)`     |          0.2402 |          4 |     2^32 |
| `acos(x)/PI (naive)`     |          0.0486 |          3 |     2^32 |
<!-- END generated:accuracy-bands -->

Non-ulp checks, identities, and the adversarial searches (`powfsearch`, `clogsearch`):

<!-- BEGIN generated:accuracy-other -->
```
normalize2               max |magnitude-1| 1.192093e-7
normalize3               max |magnitude-1| 1.788139e-7
normalize4               max |magnitude-1| 1.788139e-7
cexp                     max ulp re          4 im          4  worst (re,im)=-5.239318e1,6.117658e3 (5000000 samples)
clog                     max ulp re          2 im          3  worst (re,im)=1.3339183e-20,7.955754e-1 (5000000 samples)
clog(cexp(.))            max |re-back|  4.7684e-7 max |im-back|  3.0215e-7 (5000000 samples)
frexp                    bad reconstructions          0 / 20000000
ok   sin_wide^2+cos_wide^2=1            max |residual|    2.5059e-7 worst x=2.8352924e7 (n=19922075)
ok   tanh(x)=sinh(x)/cosh(x)            max |residual|    2.4976e-7 worst x=-4.222106e0 (n=10409293)
ok   exp(ln(x))=x                       max |residual|    7.4334e-6 worst x=1.88514e-40 (n=9962400)
ok   ln(exp(x))=x                       max |residual|    2.3842e-7 worst x=2.6388688e0 (n=10410597)
ok   sigmoid(x)+sigmoid(-x)=1           max |residual|    1.4901e-7 worst x=2.741174e-1 (n=19921952)
ok   erf(x)+erfc(x)=1                   max |residual|    3.0256e-7 worst x=-1.6626171e-3 (n=19921998)
ok   erf(-x)=-erf(x)                    max |residual|     0.0000e0 worst x=0e0 (n=19921996)
ok   atan2(sin(x),cos(x))=x [|x|<pi]    max |residual|    2.3842e-7 worst x=2.0715063e0 (n=10039744)
ok   log1p(x)=ln(1+x)                   max |residual|    5.9605e-8 worst x=7.9167265e-1 (n=10698265)

powfsearch: worst over all sweeps:  powf 1  powf_unchecked 1
clogsearch: worst 2 ulp at re=1.608668e-4 im=9.9999994e-1  (|v| = 9.333116015492823e-8)
clogsearch: PASS (budget 4)
```
<!-- END generated:accuracy-other -->

# benchmarks

<!-- BEGIN generated:machine -->
```
11th Gen Intel(R) Core(TM) i5-1145G7 @ 2.60GHz, 8 threads
rustc 1.98.0-nightly (f46ec5218 2026-06-30)
llvm-mca 22.1.8, -mcpu=tigerlake
RUSTFLAGS from .cargo/config.toml: ["-C", "target-cpu=native", "-C", "llvm-args=-force-vector-width=16"]
commit b944d37 + uncommitted src changes, 2026-10-19
```
<!-- END generated:machine -->

The rows of the `powf` family, `asinh` and `acosh` were re-measured on 2026-11-29 after their rewrites, with the same
method, machine and rustc, but `asinh` and `acosh` with llvm-mca 23.1.3.

Serial latency: dependency chain, output feeds the next input (`examples/quickbench.rs`, min of 7; lower
is better; `nop` is the chain's own overhead).

<!-- BEGIN generated:bench-latency -->
| function                  | jodie ns | std ns | speedup |
|:--------------------------|---------:|-------:|--------:|
| `nop`                     |     0.00 |      - |       - |
| `cbrt`                    |    12.74 |  21.19 |    1.7x |
| `cbrt_unchecked`          |    10.31 |  21.19 |    2.1x |
| `cbrt_accurate`           |    16.89 |  21.19 |    1.3x |
| `cbrt_accurate_unchecked` |    15.56 |  21.19 |    1.4x |
| `cbrt_fast`               |     6.83 |  21.19 |    3.1x |
| `rcbrt`                   |    13.13 |      - |       - |
| `pow_3_2`                 |     5.02 |      - |       - |
| `pow_2_3`                 |    13.54 |      - |       - |
| `smoothstep`              |     5.05 |      - |       - |
| `smootherstep`            |     6.09 |      - |       - |
| `exp2`                    |     8.29 |   9.47 |    1.1x |
| `exp2_kf`                 |     5.48 |      - |       - |
| `exp2_checked`            |    11.03 |   9.47 |    0.9x |
| `exp10`                   |    12.16 |      - |       - |
| `exp10_checked`           |    12.78 |      - |       - |
| `log_2`                   |    10.16 |  10.18 |    1.0x |
| `log_2_unchecked`         |     9.43 |  10.18 |    1.1x |
| `sin`                     |    14.70 |  12.79 |    0.9x |
| `cos`                     |    14.14 |  13.39 |    0.9x |
| `sin_wide`                |    19.13 |  16.24 |    0.8x |
| `cos_wide`                |    19.47 |  15.06 |    0.8x |
| `tan_wide`                |    23.07 |  23.82 |    1.0x |
| `sinpi`                   |    10.32 |      - |       - |
| `cospi`                   |    11.07 |      - |       - |
| `tanpi`                   |    12.27 |      - |       - |
| `sinc_unnormalized`       |    21.76 |      - |       - |
| `ln`                      |    10.23 |  10.31 |    1.0x |
| `ln_unchecked`            |     9.34 |  10.31 |    1.1x |
| `log10`                   |    10.46 |  12.23 |    1.2x |
| `log10_unchecked`         |     9.44 |  12.23 |    1.3x |
| `log1p`                   |    13.37 |  15.38 |    1.2x |
| `log1pmx`                 |    15.15 |      - |       - |
| `log2p1`                  |    13.00 |      - |       - |
| `exp`                     |     9.87 |   9.61 |    1.0x |
| `exp_scaled`              |    10.26 |      - |       - |
| `exp_narrow`              |     9.18 |   9.61 |    1.0x |
| `exp_checked`             |    12.50 |   9.61 |    0.8x |
| `expm1`                   |    10.95 |  13.25 |    1.2x |
| `expm1_narrow`            |    10.09 |  13.25 |    1.3x |
| `exp_m1_over_x_narrow`    |    12.81 |      - |       - |
| `exp2m1`                  |    11.63 |      - |       - |
| `sinh`                    |    12.97 |  14.24 |    1.1x |
| `sinh_narrow`             |    12.32 |  14.24 |    1.2x |
| `cosh`                    |    12.52 |  14.30 |    1.1x |
| `cosh_narrow`             |    11.99 |  14.30 |    1.2x |
| `sinh_throughput`         |    14.59 |  14.24 |    1.0x |
| `cosh_throughput`         |    14.17 |  14.30 |    1.0x |
| `sinh_checked`            |    14.78 |  14.24 |    1.0x |
| `cosh_checked`            |    14.29 |  14.30 |    1.0x |
| `coshm1`                  |    16.15 |      - |       - |
| `tanh`                    |    14.40 |  15.99 |    1.1x |
| `tanh_grad`               |    17.87 |      - |       - |
| `sigmoid`                 |    14.18 |      - |       - |
| `sigmoid_fast`            |     7.75 |      - |       - |
| `sigmoid_grad`            |    17.14 |      - |       - |
| `logsigmoid`              |    16.94 |      - |       - |
| `asinh`                   |    19.30 |  20.73 |    1.1x |
| `acosh`                   |    17.79 |  19.09 |    1.1x |
| `atanh`                   |    18.26 |  20.08 |    1.1x |
| `asin`                    |     9.07 |  14.02 |    1.5x |
| `asind`                   |    10.75 |      - |       - |
| `asinpi`                  |     8.75 |      - |       - |
| `acos`                    |    10.25 |  15.38 |    1.5x |
| `acosd`                   |    11.18 |      - |       - |
| `acospi`                  |    10.76 |      - |       - |
| `atan`                    |    13.80 |  19.63 |    1.4x |
| `atan_latency`            |    14.69 |  19.63 |    1.3x |
| `atan_bounded`            |     7.99 |  19.63 |    2.5x |
| `atand`                   |    15.99 |      - |       - |
| `atan2`                   |    18.20 |  24.10 |    1.3x |
| `atan2_latency`           |    18.68 |  24.10 |    1.3x |
| `atan2_unchecked`         |    17.64 |  24.10 |    1.4x |
| `atan2_pos`               |    19.58 |  24.10 |    1.2x |
| `tan`                     |    17.56 |  19.57 |    1.1x |
| `erf`                     |    14.62 |      - |       - |
| `erfc`                    |    15.94 |      - |       - |
| `logit`                   |    14.12 |      - |       - |
| `xlogy`                   |     2.43 |      - |       - |
| `xlog1py`                 |     2.39 |      - |       - |
| `ldexp`                   |     0.00 |      - |       - |
| `frexp`                   |     7.89 |      - |       - |
| `erfinv`                  |    16.46 |      - |       - |
| `erfc_inv`                |    23.91 |      - |       - |
| `cabs`                    |    15.70 |      - |       - |
| `carg`                    |    19.09 |      - |       - |
| `cexp`                    |    12.43 |      - |       - |
| `clog`                    |    26.19 |      - |       - |
| `normalize2`              |     9.89 |      - |       - |
| `hypot3`                  |     5.11 |      - |       - |
| `rnorm3`                  |     7.64 |      - |       - |
| `normalize3`              |    10.59 |      - |       - |
| `hypot4`                  |     5.11 |      - |       - |
| `rnorm4`                  |     7.63 |      - |       - |
| `normalize4`              |    11.36 |      - |       - |
| `rsqrt`                   |     6.61 |      - |       - |
| `powf`                    |    25.98 |  16.84 |    0.6x |
| `srgb_to_linear`          |    23.45 |      - |       - |
| `linear_to_srgb`          |    21.74 |      - |       - |
| `powf_unchecked`          |    25.33 |  16.84 |    0.7x |
| `fmod`                    |     7.96 |      - |       - |
| `fmod_unchecked`          |     6.61 |      - |       - |
<!-- END generated:bench-latency -->

Throughput: independent evals over `[f32; 4096]` (`examples/quickbench.rs`, min of 7, ns/element; lower
is better).

<!-- BEGIN generated:bench-throughput -->
| function                  | jodie ns | std ns | speedup |
|:--------------------------|---------:|-------:|--------:|
| `nop`                     |    0.018 |      - |       - |
| `cbrt`                    |    0.278 |  3.943 |   14.2x |
| `cbrt_unchecked`          |    0.205 |  3.943 |   19.2x |
| `cbrt_accurate`           |    0.466 |  3.943 |    8.5x |
| `cbrt_accurate_unchecked` |    0.365 |  3.943 |   10.8x |
| `cbrt_fast`               |    0.189 |  3.943 |   20.9x |
| `rcbrt`                   |    0.249 |      - |       - |
| `pow_3_2`                 |    0.175 |      - |       - |
| `pow_2_3`                 |    0.312 |      - |       - |
| `smoothstep`              |    0.075 |      - |       - |
| `smootherstep`            |    0.104 |      - |       - |
| `exp2`                    |    0.189 |  2.367 |   12.5x |
| `exp2_kf`                 |    0.119 |      - |       - |
| `exp2_checked`            |    0.292 |  2.367 |    8.1x |
| `exp10`                   |    0.249 |      - |       - |
| `exp10_checked`           |    0.321 |      - |       - |
| `log_2`                   |    0.278 |  2.847 |   10.2x |
| `log_2_unchecked`         |    0.233 |  2.847 |   12.2x |
| `sin`                     |    0.277 |  3.113 |   11.2x |
| `cos`                     |    0.248 |  3.160 |   12.7x |
| `sin_wide`                |    0.457 |  5.381 |   11.8x |
| `cos_wide`                |    0.519 |  5.342 |   10.3x |
| `tan_wide`                |    0.618 | 10.405 |   16.8x |
| `sinpi`                   |    0.254 |      - |       - |
| `cospi`                   |    0.262 |      - |       - |
| `tanpi`                   |    0.457 |      - |       - |
| `sinc_unnormalized`       |    0.546 |      - |       - |
| `ln`                      |    0.280 |  2.811 |   10.0x |
| `ln_unchecked`            |    0.233 |  2.811 |   12.1x |
| `log10`                   |    0.287 |  3.867 |   13.5x |
| `log10_unchecked`         |    0.233 |  3.867 |   16.6x |
| `log1p`                   |    0.363 |  4.703 |   13.0x |
| `log1pmx`                 |    0.481 |      - |       - |
| `log2p1`                  |    0.393 |      - |       - |
| `exp`                     |    0.262 |  2.377 |    9.1x |
| `exp_scaled`              |    0.277 |      - |       - |
| `exp_narrow`              |    0.189 |  2.377 |   12.6x |
| `exp_checked`             |    0.292 |  2.377 |    8.1x |
| `expm1`                   |    0.219 |  4.908 |   22.4x |
| `expm1_narrow`            |    0.204 |  4.908 |   24.1x |
| `exp_m1_over_x_narrow`    |    0.276 |      - |       - |
| `exp2m1`                  |    0.248 |      - |       - |
| `sinh`                    |    0.394 |  5.587 |   14.2x |
| `sinh_narrow`             |    0.306 |  5.587 |   18.3x |
| `cosh`                    |    0.335 |  5.536 |   16.5x |
| `cosh_narrow`             |    0.248 |  5.536 |   22.3x |
| `sinh_throughput`         |    0.408 |  5.587 |   13.7x |
| `cosh_throughput`         |    0.350 |  5.536 |   15.8x |
| `sinh_checked`            |    0.423 |  5.587 |   13.2x |
| `cosh_checked`            |    0.365 |  5.536 |   15.2x |
| `coshm1`                  |    0.496 |      - |       - |
| `tanh`                    |    0.366 |  4.911 |   13.4x |
| `tanh_grad`               |    0.409 |      - |       - |
| `sigmoid`                 |    0.292 |      - |       - |
| `sigmoid_fast`            |    0.104 |      - |       - |
| `sigmoid_grad`            |    0.379 |      - |       - |
| `logsigmoid`              |    0.411 |      - |       - |
| `asinh`                   |    0.400 |  6.001 |   15.0x |
| `acosh`                   |    0.402 |  5.304 |   13.2x |
| `atanh`                   |    0.543 |  6.060 |   11.2x |
| `asin`                    |    0.254 |  5.607 |   22.1x |
| `asind`                   |    0.283 |      - |       - |
| `asinpi`                  |    0.277 |      - |       - |
| `acos`                    |    0.220 |  5.629 |   25.6x |
| `acosd`                   |    0.232 |      - |       - |
| `acospi`                  |    0.201 |      - |       - |
| `atan`                    |    0.313 |  5.989 |   19.1x |
| `atan_latency`            |    0.272 |  5.989 |   22.0x |
| `atan_bounded`            |    0.171 |  5.989 |   35.0x |
| `atand`                   |    0.337 |      - |       - |
| `atan2`                   |    0.471 |  9.606 |   20.4x |
| `atan2_latency`           |    0.390 |  9.606 |   24.6x |
| `atan2_unchecked`         |    0.474 |  9.606 |   20.3x |
| `atan2_pos`               |    0.481 |  9.606 |   20.0x |
| `tan`                     |    0.396 |  6.164 |   15.6x |
| `erf`                     |    0.474 |      - |       - |
| `erfc`                    |    0.658 |      - |       - |
| `logit`                   |    0.780 |      - |       - |
| `xlogy`                   |    0.039 |      - |       - |
| `xlog1py`                 |    0.037 |      - |       - |
| `ldexp`                   |    0.262 |      - |       - |
| `frexp`                   |    0.101 |      - |       - |
| `erfinv`                  |    0.787 |      - |       - |
| `erfc_inv`                |    1.126 |      - |       - |
| `cabs`                    |    0.231 |      - |       - |
| `carg`                    |    0.501 |      - |       - |
| `cexp`                    |    0.306 |      - |       - |
| `clog`                    |    3.145 |      - |       - |
| `normalize2`              |    0.327 |      - |       - |
| `hypot3`                  |    0.175 |      - |       - |
| `rnorm3`                  |    0.321 |      - |       - |
| `normalize3`              |    0.342 |      - |       - |
| `hypot4`                  |    0.175 |      - |       - |
| `rnorm4`                  |    0.321 |      - |       - |
| `normalize4`              |    0.349 |      - |       - |
| `rsqrt`                   |    0.321 |      - |       - |
| `powf`                    |    0.793 |  5.683 |    7.2x |
| `srgb_to_linear`          |    0.616 |      - |       - |
| `linear_to_srgb`          |    0.585 |      - |       - |
| `powf_unchecked`          |    0.714 |  5.683 |    8.0x |
| `fmod`                    |    0.160 |      - |       - |
| `fmod_unchecked`          |    0.146 |      - |       - |
<!-- END generated:bench-throughput -->

Theoretical cost from llvm-mca (`examples/mca.rs`, 100 iterations). Latency: branchless core, 64-deep
serial chain, cycles/call. Throughput: the real public function over a 16-element auto-vectorized block,
cycles/element; `?` = no throughput region (branchy, see `examples/mca_target.rs`).

<!-- BEGIN generated:mca -->
| function                  | latency (cyc) | throughput (cyc/elem) |
|:--------------------------|--------------:|----------------------:|
| `nop`                     |          0.85 |                 0.069 |
| `fast_round_int`          |         14.00 |                 0.168 |
| `std_round`               |         18.00 |                 0.204 |
| `cbrt`                    |         35.06 |                 1.216 |
| `cbrt_wrapped`            |         49.05 |                     ? |
| `cbrt_unchecked`          |         35.06 |                 0.776 |
| `cbrt_accurate`           |         63.00 |                 2.388 |
| `cbrt_accurate_unchecked` |         63.00 |                 1.414 |
| `cbrt_fast`               |         28.05 |                 0.682 |
| `rcbrt`                   |         60.95 |                 1.171 |
| `pow_3_2`                 |         21.00 |                 0.763 |
| `pow_2_3`                 |         55.13 |                 1.299 |
| `smoothstep`              |         36.00 |                 0.772 |
| `smootherstep`            |         40.00 |                 0.796 |
| `exp2`                    |         35.00 |                 0.854 |
| `exp2_kf`                 |         22.00 |                 0.515 |
| `exp2_checked`            |         47.00 |                 1.026 |
| `exp10`                   |         52.00 |                 1.217 |
| `exp10_checked`           |         55.00 |                 1.281 |
| `log2`                    |         38.06 |                 1.201 |
| `log2_unchecked`          |         38.06 |                 0.963 |
| `sin`                     |         63.00 |                 1.281 |
| `sin_wide`                |         60.38 |                 1.734 |
| `cos_wide`                |         59.75 |                 1.948 |
| `cos`                     |         60.00 |                 1.160 |
| `sinpi`                   |         42.02 |                 0.849 |
| `cospi`                   |         47.00 |                 0.931 |
| `tanpi`                   |         77.05 |                 1.727 |
| `sinc_unnormalized`       |         71.39 |                 2.080 |
| `ln`                      |         49.13 |                 1.221 |
| `ln_unchecked`            |         38.06 |                 0.963 |
| `log10`                   |         48.16 |                 1.219 |
| `log10_unchecked`         |         38.06 |                 0.961 |
| `log1p`                   |         51.25 |                 1.655 |
| `log1pmx`                 |         58.08 |                 2.025 |
| `log2p1`                  |         52.00 |                 1.684 |
| `log10p1`                 |         52.02 |                 1.718 |
| `exp`                     |         42.00 |                 1.145 |
| `exp_scaled`              |         43.00 |                 1.219 |
| `exp_narrow`              |         38.00 |                 0.835 |
| `exp_checked`             |         54.00 |                 1.162 |
| `expm1`                   |         47.00 |                 0.994 |
| `expm1_narrow`            |         43.00 |                 0.900 |
| `expm1_checked`           |         55.00 |                 0.973 |
| `exp_m1_over_x_narrow`    |         61.03 |                 1.123 |
| `exp2m1`                  |         52.00 |                 0.983 |
| `exp10m1`                 |         55.00 |                 1.038 |
| `sinh`                    |         54.00 |                 1.715 |
| `sinh_narrow`             |         50.00 |                 1.339 |
| `cosh`                    |         53.00 |                 1.512 |
| `cosh_narrow`             |         49.00 |                 1.117 |
| `sinh_throughput_fn`      |         62.00 |                 1.684 |
| `cosh_throughput_fn`      |         61.00 |                 1.407 |
| `sinh_checked`            |         62.00 |                 1.750 |
| `cosh_checked`            |         61.00 |                 1.516 |
| `coshm1`                  |         68.00 |                 2.046 |
| `tanh`                    |         63.00 |                 1.349 |
| `tanh_grad`               |         77.09 |                 1.679 |
| `sigmoid`                 |         61.00 |                 1.038 |
| `sigmoid_fast`            |         33.00 |                 0.518 |
| `sigmoid_grad`            |         74.08 |                 1.421 |
| `logsigmoid`              |         75.11 |                 1.814 |
| `logsigmoid_checked`      |         75.56 |                 1.852 |
| `gelu`                    |         71.88 |                 2.856 |
| `silu`                    |         65.02 |                 1.102 |
| `silu_checked`            |         60.97 |                 1.177 |
| `softsign`                |         21.02 |                 0.639 |
| `sqrt1pm1`                |         36.02 |                 1.431 |
| `asinh`                   |         76.00 |                 1.796 |
| `acosh`                   |         74.99 |                 1.855 |
| `atanh`                   |        100.83 |                 2.382 |
| `asin`                    |         60.91 |                 1.022 |
| `asind`                   |         72.61 |                 1.149 |
| `asinpi`                  |         64.84 |                 1.085 |
| `acos`                    |         44.02 |                 0.838 |
| `acosd`                   |         49.02 |                 0.902 |
| `acospi`                  |         39.99 |                 0.773 |
| `atan`                    |         58.27 |                 1.477 |
| `atan_latency`            |         61.99 |                 1.276 |
| `atan_bounded`            |         34.00 |                 0.651 |
| `atand`                   |         68.08 |                 1.381 |
| `atan2`                   |         64.19 |                 1.399 |
| `atan2_unchecked`         |         64.08 |                 1.397 |
| `atan2_latency`           |         66.09 |                 1.312 |
| `atan2_pos`               |         69.19 |                 1.480 |
| `tan`                     |         75.00 |                 1.739 |
| `tan_wide`                |         66.44 |                 2.406 |
| `erf`                     |         87.00 |                 1.730 |
| `erfc`                    |         63.03 |                 2.654 |
| `logit`                   |         63.94 |                 3.029 |
| `xlogy`                   |         59.88 |                 1.392 |
| `xlog1py`                 |         55.03 |                 1.688 |
| `erfinv`                  |         48.40 |                 3.236 |
| `erfc_inv`                |        111.86 |                 4.511 |
| `clog_re`                 |        295.41 |                11.280 |
| `cabs`                    |         57.19 |                 0.910 |
| `carg`                    |         72.98 |                 2.158 |
| `normalize2`              |         41.02 |                 1.396 |
| `hypot3`                  |         21.11 |                 0.766 |
| `rnorm3`                  |         32.02 |                 1.389 |
| `normalize3`              |         45.00 |                 1.479 |
| `hypot4`                  |         21.11 |                 0.766 |
| `rnorm4`                  |         32.02 |                 1.389 |
| `normalize4`              |         49.00 |                 1.523 |
| `diff_of_products`        |         13.00 |                 0.204 |
| `cross2`                  |         13.00 |                 0.204 |
| `rsqrt`                   |         28.00 |                 1.381 |
| `powf`                    |        120.92 |                 4.360 |
| `powf_pos`                |        101.24 |                 3.732 |
| `srgb_to_linear`          |        104.30 |                 2.606 |
| `linear_to_srgb`          |         87.67 |                 2.706 |
| `signed_pow`              |        101.14 |                 3.799 |
| `powf_unchecked`          |        110.00 |                 3.424 |
| `fmod`                    |         35.13 |                     ? |
| `fmod_checked`            |         35.17 |                     ? |
| `fmod_unchecked`          |         28.00 |                 0.643 |
| `rem_euclid`              |         40.08 |                     ? |
| `div_euclid`              |         32.03 |                     ? |
<!-- END generated:mca -->

# tools
- `cargo run --release --example accuracy [thorough] [filter]` - avg/max ulp against an f64
  reference. Requires nightly: the reference is computed via the `sleef` crate's SIMD functions (cheapest
  ULP bucket available per function, u35 where it exists -- still ~1e8x tighter than f32 needs), which
  depends on the unstable `portable_simd` feature -- this also means `cargo test`/
  `cargo build --tests` now need nightly, since Cargo builds all dev-dependencies together regardless of
  which target you're building. Default mode fuzzes 100M random f32 bit patterns per function (a few
  seconds); `thorough` exhaustively sweeps all 2^32 bit patterns instead (every denormal, every NaN
  payload, both signs -- a few minutes). Runs on half the machine's cores at low OS scheduling priority
  (`nice`) so it doesn't compete with foreground work while iterating; refuses to run in a debug build.
- `cargo run --release --example quickbench [filter]` - latency (serial dependency chain) + throughput, min of 7 reps
- `cargo run --release --example edgecheck` - bit-exact checks of edge cases (0, -0, denormals, inf, nan, domain boundaries); exits nonzero if any pin fails
- `cargo run --release --example tune` - coordinate-descent ulp tuning of polynomial coefficients
- `cargo run --release --example mca` - theoretical latency/throughput straight from llvm-mca's scheduler
  model for the host CPU (requires `llvm-mca` on PATH). No wall-clock timing, so no thermal-throttling
  noise, and much faster to iterate on than quickbench; see examples/mca_target.rs for the marker
  functions it analyzes and why each region is built the way it is (llvm-mca has no branch predictor,
  so branchy edge-case handling has to be routed around, not just measured through).

Standing gates. Each exits nonzero on failure, so they can be run as a suite -- the whole set is about 20
seconds (measured: edgecheck 0.1s, worst_corpus 0.2s, special_matrix 0.4s, special_matrix2 0.4s,
saturation_pins 0.3s, eft_contract_check 2.9s, denormal_audit 3.5s, approx_bounds 12.6s). They cover
contracts the ulp sweeps above structurally cannot -- special values, clamp boundaries, denormal handling,
and documented-bound drift.

- `cargo run --release --example worst_corpus` - every public 1-arg function (90, shared list in `examples/support/unary_fns.rs`) x 90 historically-hard inputs
  (special values, every branch seam, every clamp boundary, recorded worst-x values) checked bit-identical
  against a blessed golden file, in ~0.06s. The fast counterpart to the hours-long exhaustive sweeps.
  `-- --bless` regenerates; an intentional accuracy change is *expected* to fail this, and the diff is
  meant to be eyeballed. Note a pass is not "nothing changed": see the file header for two measured cases
  that slip through (a 1-ulp coefficient nudge, and a seam move where both branches agree at the corpus point).
- `cargo run --release --example powfsearch` - adversarial worst case for `powf`/`powf_checked`, where a
  blind 2-arg fuzz is structurally weak: their error is `ln2 * |y*log2(x)| * relerr(log2)`, maximised only
  where both factors are extreme at once, so this derives `y` from `x` to pin the first and sweeps the
  octave that maximises the second exhaustively instead of sampling. Finds twice the max ulp the fuzz does.
- `cargo run --release --example clogsearch` - the same idea for `clog`'s real part, where the blind 2-arg
  fuzz is weak in *both* halves. `Re clog = ln|z|` is a near-total cancellation on the unit circle, which
  independent uniform `re`/`im` never reach -- and `accuracy.rs`'s own reference there is
  `(re*re + im*im).sqrt().ln()`, whose relative error is `2^-53/|re^2+im^2-1|`, i.e. already ~2 f32 ulp at `|v| ~ 1e-9`
  and unbounded below that, so it could not score the region even if it sampled it. This walks the manifold
  and builds `re^2+im^2` exactly in f64 instead. Found **4096 ulp** where the standing row read 3. Exits
  nonzero above a 4 ulp budget.
- `cargo run --release --example special_matrix` - +-0/+-inf/NaN in/out matrix over every public 1-arg
  function, asserting NaN propagation and quietness (the `_unchecked`/`_approx` tiers that promise nothing
  off-domain are exempted by name, so a *new* function inheriting garbage NaN behaviour still fails).
  Found the `wrap_pi(-0.0)` sign bug.
- `cargo run --release --example special_matrix2` - the same for 2-arg functions, over the full 9x9
  +-0/+-inf/NaN cross product, comparing bitwise against f64 std where a counterpart exists.
- `cargo run --release --example saturation_pins` - every input clamp and overflow threshold swept +-64 ulp
  against an f64 reference, plus far-outside pins asserting `f(+-1e30)` equals the mathematical limit.
  Generalizes the exp10_checked overflow-at-the-boundary bug.
- `cargo run --release --example denormal_audit` - which functions carry denormal outputs correctly vs
  flush early, split into normal-input-denormal-output and denormal-in-denormal-out. Reports how *early*
  each flush begins relative to the true zero, which is the metric that matters. Both of its lists are
  hand-maintained, and both were incomplete: `logsigmoid`/`silu` flush their *entire* denormal
  range (16.97 and 20.28 premature in `x`, all worse than the `sigmoid` case that prompted this
  example) and neither of them was listed. Adding a function here is not optional bookkeeping -- nothing else
  in the suite reports this. Both now have a `_checked` sibling that carries the band ("never" flushes,
  0 ulp at every integer `x` through it); the defaults keep their throughput.
- `cargo run --release --example approx_bounds` - asserts the `_approx` tier's doc-comment error bounds
  (relative/absolute, not ulp -- that tier is deliberately outside the 0.5/2 budget).
- `cargo run --release --example eft_contract_check` - the public EFT toolkit's exactness contracts against
  an f64 reference, including exhaustive `mulsign` over 8 y-values x all 2^32 x.
- `cargo run --release --example nan_payload` - record rather than a gate: whether each function preserves an
  input NaN's payload and sign, canonicalizes it, or (for the off-domain tiers) returns no NaN at all. IEEE754
  permits either of the first two; `special_matrix` asserts the part that *is* required.
- `cargo run --release --example error_profile` - diagnostic rather than a gate: per-function ulp histogram
  and per-magnitude-band avg/max, annotated by which side of the seam each band falls on. Distinguishes
  refit / seam-move / new-sub-branch, which an avg+max pair cannot.
- `cargo run --release --example codegen_check` - greps each `*_throughput` asm region for the specific
  de-vectorization signatures this crate has actually been bitten by (scalar `call`, scalar float->int
  converts, scalar divide/sqrt), and that at least one packed SIMD arithmetic instruction is present so an
  optimized-away region can't pass vacuously.

# todo:
- do principled and thourough analysis of dependency chains and rounding errors to find optimizations
- perfectly rounded versions
