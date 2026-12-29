# bark

Version 0.1.0

Haitsma–Kalker audio fingerprints in Rust using the libpHash Bark band mapping.

| Reference | Median time saved | Speedup range | Rust faster | Exact matches |
| --- | ---: | ---: | ---: | ---: |
| libpHash | **94.89%** | 15.34×–31.52× | 4/4 | 4/4 |

Each case counts equally in the median. [See per-input timings and resource use](#performance).

## Usage

Add the library to a Rust project with Cargo.

```sh
cargo add --git https://github.com/3esmit/rust-bark.git --branch main bark
```

```rust
let silence = vec![0u8; 8000 * 4 * 8];
let signature = bark::hash(&silence).unwrap();
```

Pass nonempty, headerless mono PCM at 8000 Hz as finite little-endian `f32` samples. The byte count must be a multiple of four.

The `Vec<u32>` contains one word per complete 2048-sample frame. Shorter inputs yield an empty vector. Compare aligned sequences by averaging the Hamming distance between corresponding words.

Frames advance by 256 samples, or 32 ms. Each bit records whether the difference between two adjacent Bark bands increases from one frame to the next. The lowest pair occupies the most significant bit.

## Numerical compatibility

The implementation is single-threaded Rust. On x86-64, `multiversion` selects an AVX2 build at runtime when supported. Other processors use the portable path. Both read the original PCM byte slice directly and share the same arithmetic.

The 2,048-point radix-2 FFT combines two consecutive stages per pass, preserving the arithmetic order and positive phase used by libpHash's `ph_fft.cpp`. The first 513 magnitudes contribute to the 33 bands. A compensated hypotenuse calculation preserves the small residual that matters when a direct square root of the sum of squares rounds differently. The FFT plan is reused between calls.

The comparison is strict even when adjacent frames have equal theoretical energy. In particular, a time reversal with a sign inversion can turn small differences in the floating-point math library into different bits. To keep these comparisons consistent across platforms, every build uses the same [window, FFT and Bark coefficients](src/coefficients.bin). The [generator](tools/generate_coefficients.py) documents the formulas and verifies the table on the reference Linux system.

## Release builds

The [release workflow](.github/workflows/release.yml) builds and tests this package with Rust 1.90.0 on Linux and macOS (x86-64 and ARM64) and Windows (x86-64 MSVC). Pull requests and manual runs produce one archive per target in GitHub Actions.

Every target uses the same generated `Cargo.lock` for a given run. Each archive contains the source tree and lockfile in `source/`, the library and its Rust dependencies in `lib/`, and the compiler details in `rustc.txt`. Prebuilt `.rlib` files require the matching target and Rust toolchain. To rebuild from source, run `cargo build --release --locked --all-features` in `source/`.

Pushing a new tag matching the package version (for example, `v1.2.3` for version `1.2.3`) creates a draft GitHub release with all five archives and `SHA256SUMS` after all builds pass. Review the draft before publishing.

## Performance

Times are medians per call. Time saved is the difference between the reference and Rust times divided by the reference time. Speedup is the reference time divided by the Rust time. Values above 1× favor Rust.

### `hash` vs. libpHash

| Input | Time vs. reference | Speedup | Rust (µs) | Reference (µs) |
| --- | ---: | ---: | ---: | ---: |
| 4 s noise | **96.83% less** | 31.52× | 2,242.365 | 70,675.613 |
| 8 s filtered noise | **94.32% less** | 17.62× | 4,967.628 | 87,524.196 |
| 8 s gated noise | **93.48% less** | 15.34× | 4,787.845 | 73,422.694 |
| 16 s mixed noise | **95.45% less** | 21.98× | 10,246.011 | 225,254.207 |

<details>
<summary>hash — latency, throughput, CPU, memory, allocations and I/O</summary>

Each row uses 51 warm Rust calls and 21 reference calls. CPU is mean process time per call. Peak RSS includes the input, libraries and runtime. PSS counts a proportional share of resident pages. VM includes virtual reservations.

| Input | Rust p95 µs | Ref p95 µs | Rust calls/s |
| --- | ---: | ---: | ---: |
| 4 s noise | 3309.9 | 174,384 | 446.0 |
| 8 s filtered noise | 8328.0 | 152,729 | 201.3 |
| 8 s gated noise | 6582.9 | 130,196 | 208.9 |
| 16 s mixed noise | 14,891 | 426,180 | 97.60 |

| Input | CPU µs | Ref CPU µs | Peak RSS MiB | Ref RSS MiB | End PSS MiB | Peak VM MiB |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 s noise | 2395.8 | 87,178 | 2.41 | 2.27 | 1.65 | 7.46 |
| 8 s filtered noise | 4890.9 | 99,562 | 2.41 | 2.40 | 1.65 | 7.59 |
| 8 s gated noise | 5488.8 | 86,171 | 2.35 | 2.40 | 1.59 | 7.59 |
| 16 s mixed noise | 10,528 | 247,182 | 2.72 | 2.64 | 1.96 | 7.84 |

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

Tests used Rust 1.90.0 in release mode on Linux x86-64 with an Intel Xeon Platinum 8370C. Each process used one logical CPU. Different inputs could run concurrently.

The inputs are mono PCM at 8 kHz in float32.

The Rust timer covers the public call on in-memory input after five warm-ups. It excludes startup, input loading, result checks and destruction. The CPU batch includes result destruction. Calls/s is the reciprocal of the median. The p95 column uses nearest rank.

A separate Rust executable measures live heap bytes above the pre-call baseline. Input, stack space and allocator overhead are excluded. All 11 warm allocation checks agreed. Exact agreement applies to the inputs and reference profiles shown.

</details>

## Implementation notes

libpHash scans 1,024 magnitudes for each band, with zero weights above bin 512. Rust groups the 33 weights for each active bin together, so one pass updates all bands while preserving the order of additions within each band. It compares the band differences in consecutive frames directly, keeping libpHash’s strict rule that a tie clears the bit.

## Development

Run `cargo test --all-features` with Rust 1.90 or later.

## References

- [pHash reference source](https://github.com/aetilius/pHash/tree/e5bdad184f88c6d0e43f188c634b5e2e10ab7779/src)

## Origin and license

This Rust implementation is licensed under [AGPL-3.0-or-later](https://github.com/3esmit/rust-bark/blob/main/LICENSE).
