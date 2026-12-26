#![doc = include_str!("../README.md")]
//! Haitsma–Kalker audio fingerprints compatible with libpHash's ph_audiohash.
#![forbid(unsafe_code)]

mod algorithm;

/// Return one word per complete 2,048-sample frame, with a hop of 256 samples.
///
/// Supply headerless mono PCM at 8,000 Hz as little-endian 32-bit floats.
/// Empty data, partial samples and non-finite values are errors.
pub fn hash(data: &[u8]) -> Result<Vec<u32>, &'static str> {
    if data.is_empty() || !data.len().is_multiple_of(2) {
        return Err("expected whole PCM samples");
    }
    let (samples, tail) = data.as_chunks::<4>();
    if !tail.is_empty() {
        return Err("expected 32-bit PCM samples");
    }
    if samples.iter().any(|&s| !f32::from_le_bytes(s).is_finite()) {
        return Err("non-finite sample");
    }
    Ok(algorithm::hash(samples))
}

#[cfg(test)]
mod tests {
    use super::hash;

    #[test]
    fn rejects_malformed_pcm() {
        assert_eq!(hash(&[]), Err("expected whole PCM samples"));
        assert_eq!(hash(&[0]), Err("expected whole PCM samples"));
        assert_eq!(hash(&[0; 2]), Err("expected 32-bit PCM samples"));
        for sample in [f32::NAN, f32::INFINITY, f32::NEG_INFINITY] {
            assert_eq!(hash(&sample.to_le_bytes()), Err("non-finite sample"));
        }
        assert_eq!(hash(&[0; 4]), Ok(Vec::new()));
    }

    #[test]
    fn validates_unaligned_input_and_samples_past_the_last_frame() {
        let mut buffer = vec![0; 1 + 4 * 2049];
        assert_eq!(hash(&buffer[1..]), Ok(vec![0]));
        buffer[1 + 4 * 2048..].copy_from_slice(&f32::INFINITY.to_le_bytes());
        assert_eq!(hash(&buffer[1..]), Err("non-finite sample"));
    }

    #[test]
    fn reads_little_endian_floats() {
        let data: Vec<_> = (0..4096)
            .flat_map(|i| (((i * i % 65537) - 32768) as f32 / 32768.0).to_le_bytes())
            .collect();
        let words = hash(&data).unwrap();
        assert_eq!(words.len(), 9);
        assert_eq!(words[0], 0x00ff83fb);
        assert_eq!(words[8], 0x2e0ffc07);
    }
}
