//! 64-bit Mersenne Twister (MT19937-64, Matsumoto & Nishimura 1998), the default
//! random-number generator of Stata 14+ (`set rng mt64`).

const NN: usize = 312;
const MM: usize = 156;
const MATRIX_A: u64 = 0xB502_6F5A_A966_19E9;
const UPPER_MASK: u64 = 0xFFFF_FFFF_8000_0000;
const LOWER_MASK: u64 = 0x7FFF_FFFF;

/// Stata's default `set seed` value at launch (`c(seed)`).
pub const DEFAULT_SEED: u64 = 123_456_789;

#[derive(Clone)]
pub struct Mt64 {
    mt: [u64; NN],
    idx: usize,
}

impl Mt64 {
    pub fn new(seed: u64) -> Self {
        let mut r = Mt64 { mt: [0; NN], idx: NN };
        r.reseed(seed);
        r
    }

    /// Reference `init_genrand64`.
    pub fn reseed(&mut self, seed: u64) {
        self.mt[0] = seed;
        for i in 1..NN {
            let prev = self.mt[i - 1];
            self.mt[i] = 6_364_136_223_846_793_005u64
                .wrapping_mul(prev ^ (prev >> 62))
                .wrapping_add(i as u64);
        }
        self.idx = NN;
    }

    /// Reference `genrand64_int64`.
    pub fn next_u64(&mut self) -> u64 {
        if self.idx >= NN {
            let mag = |x: u64| if x & 1 == 0 { 0 } else { MATRIX_A };
            for i in 0..NN - MM {
                let x = (self.mt[i] & UPPER_MASK) | (self.mt[i + 1] & LOWER_MASK);
                self.mt[i] = self.mt[i + MM] ^ (x >> 1) ^ mag(x);
            }
            for i in NN - MM..NN - 1 {
                let x = (self.mt[i] & UPPER_MASK) | (self.mt[i + 1] & LOWER_MASK);
                self.mt[i] = self.mt[i + MM - NN] ^ (x >> 1) ^ mag(x);
            }
            let x = (self.mt[NN - 1] & UPPER_MASK) | (self.mt[0] & LOWER_MASK);
            self.mt[NN - 1] = self.mt[MM - 1] ^ (x >> 1) ^ mag(x);
            self.idx = 0;
        }
        let mut x = self.mt[self.idx];
        self.idx += 1;
        x ^= (x >> 29) & 0x5555_5555_5555_5555;
        x ^= (x << 17) & 0x71D6_7FFF_EDA6_0000;
        x ^= (x << 37) & 0xFFF7_EEE0_0000_0000;
        x ^= x >> 43;
        x
    }

    /// Stata 19 `runiformint(lo, hi)` using top-bits rejection sampling on MT19937-64.
    pub fn uniform_int(&mut self, lo: i64, hi: i64) -> Option<f64> {
        if hi < lo {
            return None;
        }
        let span = (hi as i128 - lo as i128 + 1) as u128;
        if span == 1 {
            return Some(lo as f64);
        }
        if span <= u64::MAX as u128 {
            let span_u64 = span as u64;
            let bits = 64 - (span_u64 - 1).leading_zeros();
            let shift = 64 - bits;
            loop {
                let x = self.next_u64() >> shift;
                if x < span_u64 {
                    return Some((lo as i128 + x as i128) as f64);
                }
            }
        }
        let u = (self.next_u64() >> 11) as f64 / ((1u64 << 53) as f64);
        let v = (lo as f64 + (u * (span as f64)).floor()).min(hi as f64);
        Some(v)
    }

    /// Serialize full MT19937-64 state for `rseed()` / `c(rngstate)`.
    pub fn to_state_string(&self) -> String {
        let mut s = format!("XMT64:{}:", self.idx);
        for word in &self.mt {
            use std::fmt::Write;
            let _ = write!(&mut s, "{word:016x}");
        }
        s
    }

    /// Restore full MT19937-64 state from a state string or integer seed.
    pub fn set_from_str(&mut self, raw: &str) -> Result<(), String> {
        let trimmed = raw.trim();
        if let Some(rest) = trimmed.strip_prefix("XMT64:") {
            if let Some((idx_str, hex)) = rest.split_once(':') {
                if let Ok(idx) = idx_str.parse::<usize>() {
                    if idx <= NN && hex.len() == NN * 16 {
                        let mut mt = [0u64; NN];
                        for (i, slot) in mt.iter_mut().enumerate() {
                            let chunk = &hex[i * 16..(i + 1) * 16];
                            *slot = u64::from_str_radix(chunk, 16)
                                .map_err(|_| "invalid rng state string".to_string())?;
                        }
                        self.mt = mt;
                        self.idx = idx;
                        return Ok(());
                    }
                }
            }
            return Err("invalid rng state string".to_string());
        }
        let seed: u64 = trimmed
            .parse::<i64>()
            .map(|v| v as u64)
            .or_else(|_| trimmed.parse::<u64>())
            .map_err(|_| format!("invalid seed '{trimmed}'"))?;
        self.reseed(seed);
        Ok(())
    }
}

impl Default for Mt64 {
    fn default() -> Self {
        Mt64::new(DEFAULT_SEED)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn matches_reference_mt19937_64_output() {
        // First outputs of the reference implementation for init_genrand64(5489)
        let mut r = Mt64::new(5489);
        assert_eq!(r.next_u64(), 14_514_284_786_278_117_030);
        assert_eq!(r.next_u64(), 4_620_546_740_167_642_908);
        assert_eq!(r.next_u64(), 13_109_570_281_517_897_720);
    }

    fn uniform(r: &mut Mt64) -> f64 {
        (r.next_u64() >> 11) as f64 / 9007199254740992.0
    }

    #[test]
    fn runiform_matches_values_printed_in_stata_manual_set_seed() {
        // [R] set seed: "launched, runiform() returns 0.348871704556195 ... 0.266885709753138"
        let mut r = Mt64::default();
        assert_eq!(format!("{:.15}", uniform(&mut r)), "0.348871704556195");
        assert_eq!(format!("{:.15}", uniform(&mut r)), "0.266885709753138");
        // [R] set seed 472195: "0.713028143573182 ... 0.920524469911484"
        let mut r = Mt64::new(472_195);
        assert_eq!(format!("{:.15}", uniform(&mut r)), "0.713028143573182");
        assert_eq!(format!("{:.15}", uniform(&mut r)), "0.920524469911484");
        // re-seeding restarts the identical stream
        r.reseed(472_195);
        assert_eq!(format!("{:.15}", uniform(&mut r)), "0.713028143573182");
    }

    #[test]
    fn stream_survives_state_regeneration_boundary() {
        // draws well past the 312-word state block stay in [0, 1) and are reproducible
        let mut a = Mt64::new(7);
        let mut b = Mt64::new(7);
        for _ in 0..2000 {
            let (x, y) = (uniform(&mut a), uniform(&mut b));
            assert_eq!(x, y);
            assert!((0.0..1.0).contains(&x));
        }
    }

    #[test]
    fn state_string_roundtrips_exactly() {
        let mut r = Mt64::new(123456);
        for _ in 0..400 {
            let _ = r.next_u64();
        }
        let saved = r.to_state_string();
        let expected: Vec<u64> = (0..10).map(|_| r.next_u64()).collect();
        let mut restored = Mt64::new(1);
        restored.set_from_str(&saved).unwrap();
        let got: Vec<u64> = (0..10).map(|_| restored.next_u64()).collect();
        assert_eq!(got, expected);
    }
}
