//! Haitsma–Kalker audio fingerprints compatible with libpHash's ph_audiohash.

use rustfft::{num_complex::Complex, FftPlanner};
use std::{f64::consts::TAU, sync::LazyLock};

const RATE: f64 = 8000.0;
const FRAME: usize = 2048; // nearest power of two to 0.37 seconds
const HOP: usize = 256; // 32 ms
const BINS: usize = FRAME / 4 + 1;
const BANDS: usize = 33;

fn bark(hz: f64) -> f64 {
    6.0 * (hz / 600.0).asinh()
}

// libpHash scales the bin index by half the FFT length and leaves all
// weights beyond bin 512 at zero. Preserve this mapping for stored hashes.
static WEIGHTS: LazyLock<Vec<[f64; BANDS]>> = LazyLock::new(|| {
    let low = bark(300.0);
    let step = (bark(2000.0) - low) / (BANDS - 1) as f64;
    (0..BINS)
        .map(|bin| {
            let position = bark(bin as f64 * RATE / (FRAME / 2) as f64);
            std::array::from_fn(|band| {
                let offset = (position - (low + band as f64 * step)) / 1.06;
                let exponent = (-2.5 * (offset - 0.5)).min(offset + 0.5).min(0.0);
                10.0_f64.powf(exponent)
            })
        })
        .collect()
});

/// Hash mono 8 kHz floating-point PCM, yielding one word per complete frame.
pub fn hash(pcm: &[f32]) -> Vec<u32> {
    if pcm.len() < FRAME {
        return Vec::new();
    }
    let fft = FftPlanner::<f64>::new().plan_fft_forward(FRAME);
    let mut scratch = vec![Complex::default(); fft.get_inplace_scratch_len()];
    let mut spectrum = [Complex::default(); FRAME];
    let window: [f64; FRAME] =
        std::array::from_fn(|i| 0.54 - 0.46 * (TAU * i as f64 / (FRAME - 1) as f64).cos());
    let mut previous = [0.0; BANDS];
    let mut words = Vec::with_capacity(1 + (pcm.len() - FRAME) / HOP);
    for frame in pcm.windows(FRAME).step_by(HOP) {
        for i in 0..FRAME {
            spectrum[i] = Complex::new(frame[i] as f64 * window[i], 0.0);
        }
        fft.process_with_scratch(&mut spectrum, &mut scratch);
        let mut current = [0.0; BANDS];
        for (bin, weights) in spectrum.iter().zip(WEIGHTS.iter()) {
            let magnitude = bin.norm();
            for band in 0..BANDS {
                current[band] += magnitude * weights[band];
            }
        }

        // The lowest adjacent band pair occupies the most significant bit.
        let mut word = 0;
        for i in 0..BANDS - 1 {
            let difference = current[i] - current[i + 1];
            let prior = previous[i] - previous[i + 1];
            word = (word << 1) | u32::from(difference > prior);
        }
        words.push(word);
        previous = current;
    }
    words
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn complete_frames_only() {
        assert!(hash(&[0.0; 2047]).is_empty());
        assert_eq!(hash(&[0.0; 2303]), [0]);
        assert_eq!(hash(&[0.0; 2304]), [0, 0]);
    }

    #[test]
    fn matches_libphash_for_swept_signal() {
        let pcm: Vec<f32> = (0..4096)
            .map(|i| ((i * i % 65537) - 32768) as f32 / 32768.0)
            .collect();
        assert_eq!(
            hash(&pcm),
            [
                0x00ff83fb, 0x8007f03f, 0xf800fe03, 0xff801fc0, 0xfff007f0, 0xdffe01fc, 0x4fff807f,
                0x6c7fe01f, 0x2e0ffc07,
            ]
        );
    }
}
