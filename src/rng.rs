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
}
