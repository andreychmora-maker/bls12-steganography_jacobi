# Optimizing Elligator Squared for BLS Curves via Jacobi Quartics

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23537348.svg)](https://doi.org/10.5281/zenodo.23537348)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

This repository contains the Magma Computer Algebra System verification and benchmarking suite for the steganographic obfuscation of BLS12-family G<sub>1</sub> public keys.

Specifically, it implements and benchmarks a fused Elligator Squared pipeline for the **BLS12-479+** (~160-bit) and **BLS12-539+** (~192-bit) curves. By exploiting their rational 2-torsion subgroups over <i>E</i><sub>isog</sub>: <i>y</i><sup>2</sup> = <i>x</i><sup>3</sup> − 15<i>x</i> + 22, the pipeline establishes a strict birational equivalence to the homogeneous ℙ<sup>2</sup> **Extended Jacobi Quartic** model (<i>Y</i><sup>2</sup><i>Z</i><sup>2</sup> = 3<i>X</i><sup>4</sup> − 3<i>X</i><sup>2</sup><i>Z</i><sup>2</sup> + <i>Z</i><sup>4</sup>, with <i>d</i> = 3 and <i>a</i><sub>2</sub> = 2<i>a</i><sub>1</sub> = −3), drastically accelerating cofactor blinding and Fast Cofactor Clearing (FCC).

## Mathematical & Architectural Highlights

1. **Inversion-Free Homogeneous ℙ<sup>2</sup> Arithmetic**: By fusing explicit 2-isogeny Vélu maps with Billet–Joye birational morphisms in Hişil's homogeneous projective coordinates (<i>X</i> : <i>Y</i> : <i>Z</i>) (<i>x</i><sub>J</sub> = <i>X</i>/<i>Z</i>, <i>y</i><sub>J</sub> = <i>Y</i>/<i>Z</i>), intermediate field inversions are eliminated throughout the arithmetic core and deferred to the pipeline boundaries.
2. **Exact <i>d</i> = 3, <i>a</i><sub>2</sub> = −3 Jacobi Quartic Primitives**:
   - **Dedicated Doubling** (`DedicatedDblJq_Prj`): 3<b>M</b> + 4<b>S</b> + 1<b>C</b> + 3<b>add</b> (independent of <i>d</i>).
   - **Dedicated Mixed Addition** (`DedicatedAddJq_Prj`, <i>Z</i><sub>2</sub> = 1): 8<b>M</b> + 5<b>S</b> + 2<b>C</b> + 10<b>add</b> (Karatsuba trick with exact <i>d</i> = 3 term).
   - **Unified Addition** (`UnifiedAddJq_Prj`): 9<b>M</b> + 7<b>S</b> + 3<b>C</b> + 15<b>add</b>.
3. **Dual Operational Profiles**:
   - **High-Throughput Mode (Asymmetric <i>w</i>NAF with Batch-Normalized Tables)**: Uses <i>w</i> = 5 for cofactor blinding ([<i>q</i>]R) and <i>w</i> = 2 for clearing ([|1 − <i>z</i>|]P). Lookup tables are normalized to <i>Z</i> = 1 via Montgomery Batch Inversion (a single batch inversion for the <i>w</i> = 2 table {<i>P</i>, 3<i>P</i>}), enabling exclusive use of `DedicatedAddJq_Prj` with zero inversions in the main scalar-multiplication loop and zero inversions in the final sender addition.
   - **SPA-Resistant Constant-Time Mode (Branchless Montgomery Ladder)**: Evaluates exactly one `UnifiedAddJq_Prj` and one `DedicatedDblJq_Prj` (12<b>M</b> + 11<b>S</b> + 4<b>C</b> + 18<b>add</b>) plus branchless conditional swaps per scalar bit with zero inversions, guaranteeing strict linear scaling independent of scalar Hamming weight.
4. **Exact Cryptographic Scalars & Fast Cofactor Clearing**: Benchmarks evaluate optimal cofactor blinding with the prime subgroup order <i>q</i> (**321-bit** on BLS12-479+, **361-bit** on BLS12-539+) and exact Fast Cofactor Clearing with |1 − <i>z</i>| (**81-bit** and **91-bit**, respectively).
5. **Hardware Parallelization Readiness**: Structural decoupling between SSWU point liftings (P<sub><i>u</i></sub>, P<sub><i>v</i></sub>), integer <i>w</i>NAF recoding, lookup-table precomputation, and independent 2-isogeny coordinate fractions exposes both Thread-Level and Instruction-Level Parallelism for compiled C/Rust and FPGA targets.

## Empirical Performance (Magma V2.29-6)

All benchmarks were executed in **Magma V2.29-6** on a MacBook Pro (`MacBookPro13,3`, 2.7 GHz Quad-Core Intel Core i7, 8 MB L3 cache, 16 GB RAM). Native Weierstrass rows (100,000 iterations) measure the full end-to-end pipeline using Magma's pre-compiled C intrinsic (`k*P`). Interpreted Jacobi rows (**1,000,000 iterations** via `bls12_jacobi_benchmark.m`) isolate the core projective blinding ([<i>q</i>]R + P<sub>base</sub>) and clearing ([|1 − <i>z</i>|](P<sub><i>u</i></sub> + P<sub><i>v</i></sub>)) arithmetic on verified curve points with exact domain scalars (<i>d</i> = 3, <i>a</i><sub>2</sub> = −3).

| Curve Variant | Isogeny / Security | Mode / Profile | Obfuscation (Cycles) | Deobfuscation (Cycles) |
| :--- | :---: | :--- | ---: | ---: |
| **BLS12-381** (Native) | 11-isog / ~128-bit | Full Pipeline (`k*P` C Intrinsic) | 26,432,936 | 2,666,708 |
| **BLS12-479+** (Native) | 2-isog / ~160-bit | Full Pipeline (`k*P` C Intrinsic) | 19,952,000 (1.32×) | 1,842,000 (1.45×) |
| **BLS12-539+** (Native) | 2-isog / ~192-bit | Full Pipeline (`k*P` C Intrinsic) | 25,244,000 (1.05×) | 2,318,000 (1.15×) |
| **BLS12-479+** (Interpreted) | 2-isog / ~160-bit | **High-Throughput (<i>w</i>NAF, 321b / 81b)** | **9,591,175** | **2,354,087** |
| **BLS12-539+** (Interpreted) | 2-isog / ~192-bit | **High-Throughput (<i>w</i>NAF, 361b / 91b)** | **11,275,405** | **2,710,034** |
| **BLS12-479+** (Interpreted) | 2-isog / ~160-bit | **SPA-Resistant (Montgomery Ladder)** | 29,643,914 | 7,459,742 |
| **BLS12-539+** (Interpreted) | 2-isog / ~192-bit | **SPA-Resistant (Montgomery Ladder)** | 36,150,246 | 9,104,521 |

**Key Observations:**
- **High-Throughput Gains**: Even as interpreted Magma scripts, the Jacobi blinding kernels reduce cycle counts by **2.76×** (BLS12-479+, ~3.55 ms @ 2.7 GHz) and **2.34×** (BLS12-539+, ~4.18 ms) relative to the C-compiled BLS12-381 baseline, while interpreted BLS12-479+ deobfuscation (~0.87 ms) beats C-compiled BLS12-381 by **11.7%** and 192-bit BLS12-539+ (~1.00 ms) reaches virtual parity (+1.6%). At full 479-bit field width on BLS12-479+, the <i>w</i>NAF and Montgomery ladder reference kernels run in **14,627,247** and **44,810,631** cycles, respectively.
- **Strict Constant-Time Linearity**: In the branchless Montgomery ladder, empirical obfuscation-to-deobfuscation ratios (**3.974** on BLS12-479+ at ~92.2k cycles/bit; **3.971** on BLS12-539+ at ~100.1k cycles/bit) match exact scalar bit-length ratios (**321/81 = 3.963** and **361/91 = 3.967**) within **0.3%**.
- **Single-Scalar Microbenchmark (`microbenchmark.m`)**: In an apples-to-apples 100,000-iteration full-scalar multiplication test on BLS12-479+, interpreted Jacobi <i>w</i>NAF (15.26 × 10<sup>6</sup> cycles) achieves a latency ratio of **133.1%** against Magma's pre-compiled C Weierstrass intrinsic (11.46 × 10<sup>6</sup> cycles), demonstrating strong headroom for compiled C/Rust deployments.

## Repository Structure

- `bls12_jacobi_benchmark.m`: **Primary unified verification & benchmark suite** for both BLS12-479+ and BLS12-539+. Runs end-to-end 2-isogeny + homogeneous ℙ<sup>2</sup> Jacobi round-trip assertions (`[PASS]`) for both asymmetric <i>w</i>NAF and branchless Montgomery ladder modes on real curve points (<i>d</i> = 3, <i>a</i><sub>2</sub> = −3), followed by cycle-accurate core benchmarks with exact domain scalars (<i>q</i> and |1 − <i>z</i>|).
- `bls12_479_g1_jacobi.m`: End-to-end obfuscation and deobfuscation pipeline verification script for BLS12-479+.
- `bls12_539_g1_jacobi.m`: End-to-end obfuscation and deobfuscation pipeline verification script for BLS12-539+.
- `microbenchmark.m`: Targeted 100,000-iteration microbenchmark comparing a single full-scalar interpreted Jacobi <i>w</i>NAF multiplication directly against Magma's native C-compiled `EllipticCurve` `k*P` intrinsic.
- `benchmarks++.m` / `montgomery_ladder.m`: Earlier standalone prototype benchmark scripts (superseded by `bls12_jacobi_benchmark.m`).

## Usage

Run the unified verification and benchmark suite locally with Magma:

```bash
# Run primary unified verification & benchmarks (BLS12-479+ and BLS12-539+)
magma bls12_jacobi_benchmark.m

# Run the single-scalar native-vs-interpreted microbenchmark
magma microbenchmark.m

# Run individual end-to-end pipeline checks
magma bls12_479_g1_jacobi.m
magma bls12_539_g1_jacobi.m
```

> **Quick / Online Calculator Run:** With `ITERATIONS := 1000;` (and `RUN_FULL_WIDTH := true;`), `bls12_jacobi_benchmark.m` completes in ~94 seconds—comfortably within the 5-minute / 1 GiB sandbox limit of the [Magma Online Calculator](http://magma.maths.usyd.edu.au/calc/). For full 1,000,000-iteration publication-grade averaging on local hardware, set `ITERATIONS := 1000000;` (and optionally `RUN_FULL_WIDTH := false;` to skip the full field-width reference block).

### 📚 Academic Citation

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23536593.svg)](https://doi.org/10.5281/zenodo.23536593)

If you utilize these scripts or the BLS12-479+ curve parameters in your research,
please cite the associated archive:

```bibtex
@misc{chmora2026bls12jacobisteganography,
  author       = {Andrey Chmora},
  title        = {Optimizing Elligator Squared for BLS Curves: A Jacobi Quartic Approach},
  month        = {Oct},
  year         = {2026},
  publisher    = {Zenodo},
  doi          = {10.5281/zenodo.23536593},
  url          = {https://doi.org/10.5281/zenodo.23536593}
}
```
