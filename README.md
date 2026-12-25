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

## Development

Run `cargo test --all-features` with Rust 1.90 or later. This library can be built and used independently of PhotoPrism.

## References

- <https://github.com/aetilius/pHash/tree/e5bdad184f88c6d0e43f188c634b5e2e10ab7779/src>

## Origin and license

Extracted from the Rust similarity implementation in `3esmit/photoprism` at `cf2593cf24a7f5633393ce2afda87690086749eb`. See [AGPL-3.0-or-later](LICENSE).
