//! Derived sub-seeds: SplitMix64 of `(seed, i)`, so index 0 is not the base seed itself and
//! neighbouring base seeds (0 and 1) share no derived seeds.

/// Value of a `--seed` argument (and of `CELLTOOLS_SEED`): an integer, or `random` for a seed
/// drawn from OS entropy. A drawn seed is always printed to stderr, otherwise the run could not be
/// replayed.
pub fn parse(s: &str) -> Result<u64, String> {
    if s == "random" {
        let seed = rand::random::<u64>();
        eprintln!("seed = {seed} (random, from OS entropy)");
        return Ok(seed);
    }
    s.parse::<u64>().map_err(|_| format!("`{s}` is not an integer or `random`"))
}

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
    fn parse_takes_integers_and_random() {
        assert_eq!(parse("7"), Ok(7));
        assert!(parse("abc").is_err() && parse("-1").is_err());
        let drawn: Vec<u64> = (0..4).map(|_| parse("random").unwrap()).collect();
        assert!(drawn.windows(2).any(|w| w[0] != w[1]));
    }

    #[test]
    fn mix_pins_known_values() {
        assert_eq!(mix(0, 0), 0xE220_A839_7B1D_CDAF);
        assert_eq!(mix(0, 1), 0x6E78_9E6A_A1B9_65F4);
        assert_eq!(mix(1, 0), 0x910A_2DEC_8902_5CC1);
    }
}
