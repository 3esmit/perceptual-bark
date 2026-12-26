# perceptual-bark

Haitsma–Kalker audio fingerprints in Rust using the libpHash Bark band mapping.

## Usage

Add the library to a Rust project with Cargo.

```sh
cargo add --git https://github.com/3esmit/perceptual-bark.git perceptual-bark
```

```rust
let silence = vec![0u8; 8000 * 4 * 8];
let signature = perceptual_bark::hash(&silence).unwrap();
```

Pass nonempty, headerless mono PCM at 8000 Hz as finite little-endian `f32` samples. The byte count must be a multiple of four.

The `Vec<u32>` contains one word per complete 2048-sample frame. Shorter inputs yield an empty vector. Compare aligned sequences by averaging the Hamming distance between corresponding words.

Frames advance by 256 samples, or 32 ms. Each bit records whether the difference between two adjacent Bark bands increased from the previous frame. The lowest pair occupies the most significant bit.

## Numerical compatibility

The implementation is single-threaded Rust. On x86-64, `multiversion` selects an AVX2 build at runtime when supported. Other processors use the portable path. Both read the original PCM byte slice directly and share the same arithmetic.

The 2,048-point radix-2 FFT combines two consecutive stages per pass, preserving the arithmetic order and positive phase used by libpHash's `ph_fft.cpp`. The first 513 magnitudes contribute to the 33 bands. A compensated hypotenuse calculation preserves the small residual that matters when a direct square root of the sum of squares rounds differently. Only the window, FFT plan and Bark weights are reused between calls.

The comparison is strict even when adjacent frames have equal theoretical energy. In particular, a time reversal with a sign inversion can turn small differences in the floating-point math library into different bits. The tests include reference words from libpHash on Linux x86-64 for two such signals.

## Implementation notes

libpHash scans 1,024 magnitudes for each band, with zero weights above bin 512. Rust groups the 33 weights for each active bin together, so one pass updates all bands while preserving the order of additions within each band. It compares the current and previous band differences directly, keeping libpHash’s strict rule that a tie clears the bit.

## Performance and resource use

The v7 run checked all 4 cases below against freshly executed references and the v6 outputs. The v6 column gives the earlier Rust median for the same input. The two runs were independent, so changes between releases also reflect machine load.

Tests used Rust 1.90.0 in release mode on Linux x86-64 with an Intel Xeon Platinum 8370C. Each process ran on one logical CPU. Different cases could run concurrently. Times are per call. The inputs are mono PCM at 8 kHz in float32.

CPU is mean process time per call. Peak RSS includes the input, libraries and runtime. PSS counts a proportional share of resident pages. VM includes virtual reservations. Rust used one thread.

### `hash` and libpHash e5bdad184

All 4 outputs matched. Rust had a lower median in 4 of 4 cases. Each row uses 51 warm Rust calls and 21 reference calls. A ratio above 1 favors Rust.

| Input | v6 µs | v7 µs | v7 p95 µs | Ref µs | Ref p95 µs | Ref / Rust | Calls/s |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 s noise | 1285.4 | 2242.4 | 3309.9 | 70,676 | 174,384 | 31.518× | 446.0 |
| 8 s filtered noise | 2644.1 | 4967.6 | 8328.0 | 87,524 | 152,729 | 17.619× | 201.3 |
| 8 s gated noise | 2701.6 | 4787.8 | 6582.9 | 73,423 | 130,196 | 15.335× | 208.9 |
| 16 s mixed noise | 5438.9 | 10,246 | 14,891 | 225,254 | 426,180 | 21.985× | 97.60 |

| Input | CPU µs | Ref CPU µs | Peak RSS MiB | Ref RSS MiB | End PSS MiB | Peak VM MiB |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 s noise | 2395.8 | 87,178 | 2.41 | 2.27 | 1.65 | 7.46 |
| 8 s filtered noise | 4890.9 | 99,562 | 2.41 | 2.40 | 1.65 | 7.59 |
| 8 s gated noise | 5488.8 | 86,171 | 2.35 | 2.40 | 1.59 | 7.59 |
| 16 s mixed noise | 10,528 | 247,182 | 2.72 | 2.64 | 1.96 | 7.84 |

<details>
<summary>Rust allocations, throughput and operating system counters</summary>

Each heap column is in bytes. The allocation counts separate new allocations and reallocations. Growth sums requests plus positive resize increments. Output is live heap held by the returned value.

| Input | Input B | First peak | Warm peak | Alloc / realloc | Growth | Output |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 s noise | 128,000 | 189,152 | 472 | 1 / 0 | 472 | 472 |
| 8 s filtered noise | 256,000 | 189,652 | 972 | 1 / 0 | 972 | 972 |
| 8 s gated noise | 256,000 | 189,652 | 972 | 1 / 0 | 972 | 972 |
| 16 s mixed noise | 512,000 | 190,652 | 1,972 | 1 / 0 | 1,972 | 1,972 |

The first call includes lazy initialization. The last two columns count minor page faults and involuntary context switches across the CPU batch. The rate uses the supplied input bytes.

| Input | First µs | MiB/s | User µs | System µs | CPU use | Batch calls | Faults | Switches |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 s noise | 3267.8 | 54.44 | 2395.6 | 0.136 | 100.01% | 22 | 0 | 0 |
| 8 s filtered noise | 5219.1 | 49.15 | 4890.9 | 0 | 99.58% | 10 | 0 | 1 |
| 8 s gated noise | 5323.9 | 50.99 | 5487.8 | 1.00 | 100.01% | 10 | 0 | 0 |
| 16 s mixed noise | 16,398 | 47.66 | 10,528 | 0 | 100.01% | 7 | 0 | 0 |

Initial RSS includes the input. Private memory and the mapped stack are end-of-batch values. Retained bytes count live heap after dropping the first result, including any lazy tables.

| Input | Initial RSS MiB | End RSS MiB | Private MiB | Mapped stack KiB | Retained B |
| --- | ---: | ---: | ---: | ---: | ---: |
| 4 s noise | 2.05 | 2.41 | 1.59 | 132 | 188,680 |
| 8 s filtered noise | 2.11 | 2.41 | 1.59 | 132 | 188,680 |
| 8 s gated noise | 2.04 | 2.35 | 1.53 | 132 | 188,680 |
| 16 s mixed noise | 2.36 | 2.72 | 1.90 | 132 | 188,680 |

Disk traffic, block I/O operations and scheduling counters below cover the full CPU batch. Swap is measured at the end.

| Input | Read B | Write B | Blocks in / out | Major faults | Voluntary switches | Swap KiB |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 s noise | 0 | 0 | 0 / 0 | 0 | 0 | 0 |
| 8 s filtered noise | 0 | 0 | 0 / 0 | 0 | 0 | 0 |
| 8 s gated noise | 0 | 0 | 0 / 0 | 0 | 0 | 0 |
| 16 s mixed noise | 0 | 0 | 0 / 0 | 0 | 0 | 0 |

</details>

<details>
<summary>Measurement method</summary>

The Rust timer covers the public call on in-memory input after five warm-ups. It excludes startup, input loading, result checks and destruction. First call reports one cold measurement. A separate CPU batch includes result destruction. Calls/s is the reciprocal of the median. The p95 column uses nearest rank.

A separate Rust executable records live heap bytes above the pre-call baseline. The input, stack space and allocator overhead are excluded. All 11 warm allocation checks agreed. Exact agreement applies to the cases and reference versions shown.

</details>

<details>
<summary>Other implementations in the earlier benchmark</summary>

The following timings come from the previous comparison on its standard input. They are kept separate because the measurement sessions and some output formats differ.

| Earlier input | Implementation | Median µs | p95 µs | Output or scope |
| --- | --- | ---: | ---: | ---: |
| Filtered noise (8s, 8000 Hz) | pHash 0.9.6 (C++ and C) | 110,752 | 153,468 | 469 vs 243 words |

</details>

## Development

Run `cargo test --all-features` with Rust 1.90 or later.

## References

- <https://github.com/aetilius/pHash/tree/e5bdad184f88c6d0e43f188c634b5e2e10ab7779/src>

## Origin and license

Original Rust implementation at revision `cf2593cf24a7f5633393ce2afda87690086749eb`. See [AGPL-3.0-or-later](https://github.com/3esmit/perceptual-bark/blob/0b0b0992253c7d880aac6aa4da38dc662365e302/LICENSE).
