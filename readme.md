# faster? f32 math functions
Attempting to provide faster implementations of common f32 math functions with a similar level of accuracy to the standard library.
There are also perfectly rounded variants and faster-but-sloppier variants.

All functions auto-vectorize, it's a hard requirement.

# accuracy and speed

<!-- BEGIN generated:functions -->
| function                        | max error (ulp) | latency speedup | throughput speedup |
|:--------------------------------|----------------:|----------------:|-------------------:|
| `cbrt`                          |               3 |            1.7x |              14.6x |
| `cbrt_accurate`                 |               1 |            1.3x |               8.4x |
| `cbrt_fast (+)`                 |             554 |            3.1x |              20.9x |
| `cbrt_unchecked (+)`            |               3 |            2.1x |              19.3x |
| `cbrt_accurate_unchecked (+)`   |               1 |            1.4x |              10.8x |
| `rcbrt`                         |               1 |               - |                  - |
| `pow_3_2`                       |               1 |               - |                  - |
| `pow_2_3`                       |               1 |               - |                  - |
| `log_2`                         |               1 |            1.0x |              10.1x |
| `log_2_unchecked (+)`           |               1 |            1.1x |              12.1x |
| `exp2`                          |               1 |            1.1x |              12.6x |
| `exp2_checked`                  |               1 |            0.9x |               8.1x |
| `exp10`                         |               2 |               - |                  - |
| `exp10_checked`                 |               1 |               - |                  - |
| `sin (\|x\|<2^24*pi)`           |               2 |            0.9x |              11.2x |
| `cos (\|x\|<2^22*pi)`           |               2 |            0.9x |              12.7x |
| `sin_wide (all f32)`            |               2 |            0.9x |              11.8x |
| `cos_wide (all f32)`            |               2 |            0.8x |              10.2x |
| `sinpi (all f32)`               |               2 |               - |                  - |
| `cospi (all f32)`               |               2 |               - |                  - |
| `tanpi (all f32)`               |               2 |               - |                  - |
| `sinc_unnormalized (\|x\|<1e6)` |               2 |               - |                  - |
| `ln`                            |               1 |            1.0x |              10.0x |
| `ln_unchecked (+)`              |               1 |            1.1x |              12.1x |
| `log10`                         |               1 |            1.2x |              13.9x |
| `log10_unchecked (+)`           |               1 |            1.3x |              16.7x |
| `log1p`                         |               2 |            1.2x |              13.1x |
| `log1pmx`                       |               3 |               - |                  - |
| `log2p1`                        |               2 |               - |                  - |
| `log10p1`                       |               2 |               - |                  - |
| `exp`                           |               3 |            1.0x |               9.0x |
| `exp_narrow`                    |               3 |            1.0x |              12.5x |
| `expm1`                         |               2 |            1.2x |              22.4x |
| `expm1_narrow`                  |               2 |            1.3x |              24.1x |
| `expm1_checked`                 |               2 |               - |                  - |
| `exp_checked`                   |               1 |            0.8x |               8.1x |
| `exp_m1_over_x_narrow`          |               2 |               - |                  - |
| `exp2m1`                        |               2 |               - |                  - |
| `exp10m1`                       |               3 |               - |                  - |
| `sinh`                          |               3 |            1.1x |              14.0x |
| `cosh`                          |               2 |            1.1x |              16.5x |
| `sinh_throughput`               |               4 |            1.0x |              13.6x |
| `cosh_throughput`               |               3 |            1.0x |              15.8x |
| `sinh_narrow`                   |               3 |            1.2x |              18.1x |
| `cosh_narrow`                   |               2 |            1.2x |              22.3x |
| `sinh_checked`                  |               3 |            1.0x |              13.1x |
| `cosh_checked`                  |               2 |            1.0x |              15.2x |
| `coshm1`                        |               3 |               - |                  - |
| `tanh`                          |               2 |            1.1x |              13.4x |
| `tanh_grad`                     |               4 |               - |                  - |
| `sigmoid`                       |               3 |               - |                  - |
| `sigmoid_grad`                  |               4 |               - |                  - |
| `logsigmoid (\|x\|<80)`         |               3 |               - |                  - |
| `logsigmoid_checked`            |               3 |               - |                  - |
| `gelu (\|x\|<=10*sqrt2)`        |               6 |               - |                  - |
| `gelu (all finite f32)`         |               6 |               - |                  - |
| `silu`                          |               4 |               - |                  - |
| `silu_checked`                  |               5 |               - |                  - |
| `softsign`                      |               1 |               - |                  - |
| `asinh`                         |               1 |            1.1x |              14.5x |
| `acosh`                         |               1 |            1.1x |              13.4x |
| `atanh`                         |               2 |            1.1x |              11.2x |
| `asin`                          |               2 |            1.5x |              21.5x |
| `asind`                         |               4 |               - |                  - |
| `asinpi`                        |               2 |               - |                  - |
| `acos`                          |               2 |            1.5x |              25.5x |
| `acosd`                         |               4 |               - |                  - |
| `acospi`                        |               3 |               - |                  - |
| `atan`                          |               3 |            1.4x |              19.0x |
| `atan_latency`                  |               3 |            1.3x |              21.9x |
| `atan_bounded`                  |               3 |            2.4x |              34.8x |
| `atand`                         |               3 |               - |                  - |
| `tan (\|x\|<2^22*pi)`           |               4 |            1.1x |              15.6x |
| `tan_wide`                      |               3 |            1.0x |              16.7x |
| `erf`                           |               3 |               - |                  - |
| `erfc (\|x\|<=10)`              |               6 |               - |                  - |
| `erfinv`                        |               3 |               - |                  - |
| `erfc_inv`                      |               4 |               - |                  - |
| `logit`                         |               3 |               - |                  - |
| `srgb_to_linear`                |               7 |               - |                  - |
| `linear_to_srgb`                |               8 |               - |                  - |
| `atan2`                         |               3 |            1.3x |              20.1x |
| `atan2_latency`                 |               3 |            1.3x |              24.3x |
| `atan2_unchecked (+)`           |               3 |            1.4x |              20.0x |
| `atan2_pos`                     |               3 |            1.2x |              19.7x |
| `xlogy`                         |               2 |               - |                  - |
| `xlog1py`                       |               3 |               - |                  - |
| `rsqrt`                         |               1 |               - |                  - |
| `sqrt1pm1`                      |               2 |               - |                  - |
| `hypot3`                        |               1 |               - |                  - |
| `rnorm3`                        |               2 |               - |                  - |
| `hypot4`                        |               1 |               - |                  - |
| `rnorm4`                        |               2 |               - |                  - |
| `diff_of_products`              |               1 |               - |                  - |
| `cross2`                        |               1 |               - |                  - |
| `ldexp`                         |               0 |               - |                  - |
| `powf`                          |               1 |            0.7x |               7.1x |
| `powf_pos`                      |               1 |               - |                  - |
| `powf_unchecked (+)`            |               1 |            0.7x |               8.0x |
| `fmod`                          |               0 |               - |                  - |
| `fmod_unchecked (+)`            |               0 |               - |                  - |
| `fmod_checked`                  |               0 |               - |                  - |
<!-- END generated:functions -->

- **max error** is the ulp distance to an f64 reference rounded to f32 (`examples/accuracy.rs`). 1-arg functions
  are swept exhaustively over their domain, every f32 bit pattern unless the row says otherwise; 2-arg functions
  are fuzzed. A row's exact domain is its `measure!` filter in `examples/accuracy.rs`. `(+)` = measured on the
  function's documented precondition domain.
- **latency speedup** is std's time over ours in a serial dependency chain, output feeding the next input.
- **throughput speedup** is the same for independent evals over `[f32; 4096]`.
- `-` = std has no such function, or it isn't benched. Both speedups are from `examples/quickbench.rs`, min of 7.

The numbers are generated: `tools/readme_stats.sh` re-runs all of them and rewrites the sections in place
(`--tables` just re-renders the last run). It leaves average errors, absolute times and sub-domain rows in
`target/readme-stats`.

<!-- BEGIN generated:machine -->
```
11th Gen Intel(R) Core(TM) i5-1145G7 @ 2.60GHz, 8 threads
rustc 1.98.0-nightly (f46ec5218 2026-06-30)
RUSTFLAGS from .cargo/config.toml: ["-C", "target-cpu=native", "-C", "llvm-args=-force-vector-width=16"]
commit c70b6b5, 2026-11-29
```
<!-- END generated:machine -->

- Every `_unchecked` function is bit-identical to its checked sibling on its own domain, and `powf_pos`
  to `powf` for x > 0 (see their doc comments; `examples/unchecked_parity.rs`).
- `silu_checked` trades max for avg against `silu` -- see its doc comment.
- `erfc_inv`: 81% of the domain's bit patterns take the far-tail branch, so its poly sets this row.
- `fmod`: `|x/y| < 1000` with near-integer quotients excluded; matches Rust's `%`.
- The narrow `sin`/`cos`/`tan` rows past their domain are garbage by contract; the `_wide` tier is what covers
  all of f32.

Non-ulp checks, identities, and the adversarial searches (`powfsearch`, `clogsearch`):

<!-- BEGIN generated:accuracy-other -->
```
normalize2               max |magnitude-1| 1.192093e-7
normalize3               max |magnitude-1| 1.788139e-7
normalize4               max |magnitude-1| 1.788139e-7
cexp                     max ulp re          4 im          4  worst (re,im)=-1.0994198e0,-4.4109416e0 (5000000 samples)
clog                     max ulp re          3 im          3  worst (re,im)=2.6914877e-1,-1.5868813e0 (5000000 samples)
clog(cexp(.))            max |re-back|  4.7684e-7 max |im-back|  3.3390e-7 (5000000 samples)
frexp                    bad reconstructions          0 / 20000000
ok   sin_wide^2+cos_wide^2=1            max |residual|    2.4543e-7 worst x=-3.5116637e18 (n=19921795)
ok   tanh(x)=sinh(x)/cosh(x)            max |residual|    2.5064e-7 worst x=-2.811498e0 (n=10414716)
FLAG exp(ln(x))=x                       max |residual|          inf worst x=3.4028168e38 (n=9962162)
ok   ln(exp(x))=x                       max |residual|    2.3842e-7 worst x=-2.3742206e0 (n=10410636)
ok   sigmoid(x)+sigmoid(-x)=1           max |residual|    1.4901e-7 worst x=2.981141e-1 (n=19922204)
ok   erf(x)+erfc(x)=1                   max |residual|    3.0210e-7 worst x=-1.6075748e-3 (n=19921562)
ok   erf(-x)=-erf(x)                    max |residual|     0.0000e0 worst x=0e0 (n=19921802)
ok   atan2(sin(x),cos(x))=x [|x|<pi]    max |residual|    2.3842e-7 worst x=-2.419667e0 (n=10040185)
ok   log1p(x)=ln(1+x)                   max |residual|    5.9605e-8 worst x=1.3045439e0 (n=10697311)

powfsearch: worst over all sweeps:  powf 1  powf_unchecked 1
clogsearch: worst 2 ulp at re=1.608668e-4 im=9.9999994e-1  (|v| = 9.333116015492823e-8)
clogsearch: PASS (budget 4)
```
<!-- END generated:accuracy-other -->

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
