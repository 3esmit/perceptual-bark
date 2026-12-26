//! Haitsma–Kalker audio fingerprints compatible with libpHash's ph_audiohash.

use std::{f64::consts::TAU, sync::LazyLock};

const RATE: f64 = 8000.0;
const FRAME: usize = 2048; // nearest power of two to 0.37 seconds
const HOP: usize = 256; // 32 ms
const QUARTER: usize = FRAME / 4;
const BINS: usize = QUARTER + 1;
const BANDS: usize = 33;

fn bark(hz: f64) -> f64 {
    // Evaluate asinh on the positive frequency range with the same
    // cancellation-resistant identities as the reference math library.
    let x = hz / 600.0;
    let root = (1.0 + x * x).sqrt();
    if x > 2.0 {
        6.0 * (2.0 * x + 1.0 / (x + root)).ln()
    } else {
        6.0 * (x + x * x / (1.0 + root)).ln_1p()
    }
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

// Preserve the butterfly order and positive phase of libpHash's radix-2
// FFT. A different but mathematically equivalent factorization can change
// the sign of the final band difference when two frames have equal energy.
struct Plan {
    cos: Vec<f64>,
    sin: Vec<f64>,
    samples: Vec<(usize, [f64; 4])>,
}

static PLAN: LazyLock<Plan> = LazyLock::new(|| {
    // Store twiddles in stage order to keep each butterfly pass contiguous.
    let (sin, cos) = (0..FRAME.ilog2())
        .flat_map(|stage| {
            let half = 1 << stage;
            (0..half).map(move |i| (TAU * i as f64 / (2 * half) as f64).sin_cos())
        })
        .unzip();
    Plan {
        cos,
        sin,
        // Reversing the two low index bits selects the four quarters
        // in order 0, 2, 1, 3. Store one base offset per group of four.
        samples: (0..QUARTER)
            .map(|i| {
                let index = i.reverse_bits() >> (usize::BITS - QUARTER.ilog2());
                let window = [0, 2 * QUARTER, QUARTER, 3 * QUARTER]
                    .map(|d| 0.54 - 0.46 * (TAU * (index + d) as f64 / (FRAME - 1) as f64).cos());
                (index, window)
            })
            .collect(),
    }
});

#[inline(always)]
fn butterfly(er: f64, ei: f64, or: f64, oi: f64, cos: f64, sin: f64) -> (f64, f64, f64, f64) {
    let tr = or * cos - oi * sin;
    let ti = or * sin + oi * cos;
    (er + tr, ei + ti, er - tr, ei - ti)
}

// Two consecutive radix-2 stages in one pass. Keep the products and sums
// separate and reuse the intermediate values before storing back to the FFT.
#[inline(always)]
fn two_stages<const N: usize>(re: &mut [f64; FRAME], im: &mut [f64; FRAME], plan: &Plan) {
    let cos = &plan.cos[N - 1..4 * N - 1];
    let sin = &plan.sin[N - 1..4 * N - 1];
    for (r, i) in re.chunks_exact_mut(4 * N).zip(im.chunks_exact_mut(4 * N)) {
        for k in 0..N {
            let (ar, ai, br, bi) = butterfly(r[k], i[k], r[k + N], i[k + N], cos[k], sin[k]);
            let (cr, ci, dr, di) = butterfly(
                r[k + 2 * N],
                i[k + 2 * N],
                r[k + 3 * N],
                i[k + 3 * N],
                cos[k],
                sin[k],
            );
            (r[k], i[k], r[k + 2 * N], i[k + 2 * N]) =
                butterfly(ar, ai, cr, ci, cos[k + N], sin[k + N]);
            (r[k + N], i[k + N], r[k + 3 * N], i[k + 3 * N]) =
                butterfly(br, bi, dr, di, cos[k + 2 * N], sin[k + 2 * N]);
        }
    }
}

#[inline(always)]
fn spectrum(frame: &[[u8; 4]], plan: &Plan) -> [f64; BINS] {
    let mut re = [0.0; FRAME];
    let mut im = [0.0; FRAME];
    // The first two stages have real inputs. Keep cos(π/2) as
    // evaluated by libpHash instead of rounding it to zero.
    let pi_over_two_cos = plan.cos[2]; // Second stage, first nonzero frequency.
    let frame: &[[u8; 4]; FRAME] = frame.try_into().unwrap();
    for (block, &(index, [w0, w1, w2, w3])) in plan.samples.iter().enumerate() {
        assert!(index < QUARTER);
        let x0 = f32::from_le_bytes(frame[index]) as f64 * w0;
        let x1 = f32::from_le_bytes(frame[index + 2 * QUARTER]) as f64 * w1;
        let x2 = f32::from_le_bytes(frame[index + QUARTER]) as f64 * w2;
        let x3 = f32::from_le_bytes(frame[index + 3 * QUARTER]) as f64 * w3;
        let i = block * 4;
        let rot = (x2 - x3) * pi_over_two_cos;
        re[i] = (x0 + x1) + (x2 + x3);
        re[i + 1] = (x0 - x1) + rot;
        re[i + 2] = (x0 + x1) - (x2 + x3);
        re[i + 3] = (x0 - x1) - rot;
        im[i + 1] = x2 - x3;
        im[i + 3] = x3 - x2;
    }
    two_stages::<4>(&mut re, &mut im, plan);
    two_stages::<16>(&mut re, &mut im, plan);
    two_stages::<64>(&mut re, &mut im, plan);
    two_stages::<256>(&mut re, &mut im, plan);
    // Only the first 513 bins contribute to the Bark projection.
    let mut out = [0.0; BINS];
    let start = FRAME / 2 - 1;
    let cos = &plan.cos[start..start + BINS];
    let sin = &plan.sin[start..start + BINS];
    for k in 0..BINS {
        let odd = k + FRAME / 2;
        let tr = re[odd] * cos[k] - im[odd] * sin[k];
        let ti = re[odd] * sin[k] + im[odd] * cos[k];
        out[k] = magnitude(re[k] + tr, im[k] + ti);
    }
    out
}

// Borges, "An Improved Algorithm for hypot(a,b)". A plain sqrt(x²+y²)
// can round differently from the reference near spectral ties. Compute the
// residual h² - a² - b² using a pivot that makes subtraction exact, then
// apply one correction. Keeping the loop free of scalar hypot calls lets
// the compiler process several bins in parallel.
#[inline(always)]
fn magnitude(x: f64, y: f64) -> f64 {
    let a = x.abs().max(y.abs());
    let b = x.abs().min(y.abs());

    // Even the largest finite f32 inputs cannot overflow f64 when squared
    // after this 2048-point transform. Scale tiny bins by an exact power
    // of two so their squares and the residual stay in range as well.
    const SCALE: f64 = f64::from_bits((1023 + 600) << 52);
    const SMALL: f64 = f64::from_bits((1023 - 400) << 52);
    let tiny = a < SMALL;
    let scale = if tiny { SCALE } else { 1.0 };
    let a = a * scale;
    let b = b * scale;
    let h = (a * a + b * b).sqrt();

    let c = h - b;
    let d = h - a;
    let near = a * (2.0 * c - a) + (c - 2.0 * (a - b)) * c;
    let far = 2.0 * d * (a - 2.0 * b) + ((4.0 * d - b) * b + d * d);
    let residual = if h <= 2.0 * b { near } else { far };
    // At zero the residual is zero. Avoid 0/0 without a special FFT path.
    let corrected = h - residual / (2.0 * h.max(f64::MIN_POSITIVE));
    if tiny {
        corrected / SCALE
    } else {
        corrected
    }
}

/// Hash mono 8 kHz floating-point PCM, yielding one word per complete frame.
#[multiversion::multiversion(targets("x86_64+avx2"))]
pub fn hash(pcm: &[[u8; 4]]) -> Vec<u32> {
    if pcm.len() < FRAME {
        return Vec::new();
    }
    let plan = &*PLAN;
    let mut previous = [0.0; BANDS];
    let mut words = Vec::with_capacity(1 + (pcm.len() - FRAME) / HOP);
    for frame in pcm.windows(FRAME).step_by(HOP) {
        let mut current = [0.0; BANDS];
        for (magnitude, weights) in spectrum(frame, plan).into_iter().zip(WEIGHTS.iter()) {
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
    use super::{magnitude, FRAME, HOP};

    fn hash(pcm: &[f32]) -> Vec<u32> {
        let data: Vec<_> = pcm.iter().flat_map(|s| s.to_le_bytes()).collect();
        crate::hash(&data).unwrap()
    }

    #[test]
    fn magnitude_handles_zero_ties_and_extreme_scales() {
        for exponent in [-1022, -600, -401, -400, -149, 0, 128, 150] {
            let unit = f64::from_bits(((1023 + exponent) as u64) << 52);
            assert_eq!(magnitude(-3.0 * unit, 4.0 * unit), 5.0 * unit);
            assert_eq!(magnitude(0.0, -unit), unit);
            assert_eq!(magnitude(unit, unit), std::f64::consts::SQRT_2 * unit);
        }
        assert_eq!(magnitude(0.0, -0.0), 0.0);
        let smallest = f64::from_bits(1);
        assert_eq!(magnitude(smallest, smallest), smallest);
    }

    #[test]
    fn compensated_magnitude_matches_reference_rounding() {
        // The two residual formulas each have cases where sqrt(x²+y²)
        // alone is off by one unit in the last place.
        for (x, y, bits) in [
            (621_760_889.0, 534_794_718.0, 0x41c8_70ff_226c_4b7d),
            (641_903_389.0, 334_551_094.0, 0x41c5_9291_0cb4_88a0),
        ] {
            assert_eq!(magnitude(x, y).to_bits(), bits);
            assert_eq!(magnitude(-y, x).to_bits(), bits);
            assert_ne!((x * x + y * y).sqrt().to_bits(), bits);
        }
    }

    #[test]
    fn complete_frames_only() {
        assert!(hash(&[0.0; 2047]).is_empty());
        assert_eq!(hash(&[0.0; 2303]), [0]);
        assert_eq!(hash(&[0.0; 2304]), [0, 0]);
    }

    #[test]
    fn matches_libphash_on_equal_energy_frames() {
        // Consecutive windows can be time-reversed and sign-inverted.
        // These ph_audiohash words include the resulting numerical ties.
        for (period, expected) in [
            (
                &[0, 24931, 15408, -15408, -24931][..],
                [0, u32::MAX, 0x3a91bc1a, 0, u32::MAX, 0],
            ),
            (
                &[0, 22702, -22702][..],
                [0, u32::MAX, 0, 0xe8a0de84, u32::MAX, 0],
            ),
        ] {
            let samples: Vec<_> = period
                .iter()
                .cycle()
                .take(FRAME + 5 * HOP)
                .map(|&x| x as f32 / 32768.0)
                .collect();
            assert_eq!(hash(&samples), expected);
        }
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
