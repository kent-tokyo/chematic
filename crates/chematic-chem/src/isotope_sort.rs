//! Sorting isotope peaks by mass.

/// Bits sorted per pass; three passes cover the 32-bit keys.
const DIGIT_BITS: u32 = 11;
/// Below this many peaks a comparison sort is faster.
const MIN_RADIX: usize = 512;

/// Sort `(mass, intensity)` peaks by mass; equal masses keep their order.
///
/// A distribution has tens of thousands of peaks spread over a short mass
/// range, so they are first distributed by the leading 32 bits of their
/// position in it. That position never decreases with the mass; only peaks
/// that share one still have to be compared.
///
/// # Panics
///
/// If a mass is NaN.
pub(crate) fn sort_by_mass(peaks: &mut Vec<(f64, f64)>) {
    let by_mass = |a: &(f64, f64), b: &(f64, f64)| a.0.partial_cmp(&b.0).unwrap();
    let (low, high) = peaks
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(low, high), p| {
            (low.min(p.0), high.max(p.0))
        });
    let scale = f64::from(u32::MAX) / (high - low);
    let radix = peaks.len() >= MIN_RADIX
        && u32::try_from(peaks.len()).is_ok()
        && scale.is_normal()
        && peaks.iter().all(|p| p.0.is_finite());
    if !radix {
        peaks.sort_by(by_mass);
        return;
    }
    let key = |mass: f64| ((mass - low) * scale) as u32;
    // Key in the upper half, index in the lower.
    let mut order: Vec<u64> = peaks
        .iter()
        .enumerate()
        .map(|(i, p)| u64::from(key(p.0)) << 32 | i as u64)
        .collect();
    let mut buffer = vec![0u64; order.len()];
    for pass in 0..3 {
        let digit =
            |entry: u64| (entry >> (32 + pass * DIGIT_BITS)) as usize & ((1 << DIGIT_BITS) - 1);
        let mut next = [0usize; 1 << DIGIT_BITS];
        for &entry in &order {
            next[digit(entry)] += 1;
        }
        let mut start = 0;
        for slot in &mut next {
            start += std::mem::replace(slot, start);
        }
        for &entry in &order {
            let slot = &mut next[digit(entry)];
            buffer[*slot] = entry;
            *slot += 1;
        }
        std::mem::swap(&mut order, &mut buffer);
    }
    let mut sorted: Vec<(f64, f64)> = order
        .iter()
        .map(|&entry| peaks[entry as u32 as usize])
        .collect();
    let mut start = 0;
    for run in order.chunk_by(|a, b| a >> 32 == b >> 32) {
        let end = start + run.len();
        if run.len() > 1 {
            sorted[start..end].sort_by(by_mass);
        }
        start = end;
    }
    *peaks = sorted;
}

#[cfg(test)]
mod tests {
    use super::sort_by_mass;

    #[test]
    fn order_equals_a_stable_comparison_sort() {
        let mut state = 0x9e37_79b9_7f4a_7c15_u64;
        let mut next = || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state
        };
        for n in [0, 1, 2, 511, 512, 5_000] {
            // From many ties to masses that differ by the last bits only.
            for (range, step) in [(3, 1.0), (300, 0.25), (1 << 40, 1e-12), (50, 1e-13)] {
                let mut peaks: Vec<(f64, f64)> = (0..n)
                    .map(|i| (180.0 + (next() % range) as f64 * step, i as f64))
                    .collect();
                if let Some(last) = peaks.last_mut() {
                    last.0 += 1000.0;
                }
                let mut expected = peaks.clone();
                expected.sort_by(|a, b| a.0.total_cmp(&b.0));
                sort_by_mass(&mut peaks);
                assert_eq!(peaks, expected, "{n} {range}");
            }
        }
        let mut infinite: Vec<(f64, f64)> = (0..600).map(|i| (f64::from(600 - i), 1.0)).collect();
        infinite[5].0 = f64::INFINITY;
        sort_by_mass(&mut infinite);
        assert_eq!((infinite[0].0, infinite[599].0), (1.0, f64::INFINITY));
    }
}
