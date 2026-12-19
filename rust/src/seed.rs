//! Derived sub-seeds: SplitMix64 of `(seed, i)`, so index 0 is not the base seed itself and
//! neighbouring base seeds (0 and 1) share no derived seeds.

/// Sub-seed `i` of `seed`.
pub fn mix(seed: u64, i: u64) -> u64 {
    let mut z = seed.wrapping_add((i + 1).wrapping_mul(0x9E37_79B9_7F4A_7C15));
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mix_pins_known_values() {
        assert_eq!(mix(0, 0), 0xE220_A839_7B1D_CDAF);
        assert_eq!(mix(0, 1), 0x6E78_9E6A_A1B9_65F4);
        assert_eq!(mix(1, 0), 0x910A_2DEC_8902_5CC1);
    }
}
