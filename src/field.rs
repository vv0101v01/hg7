//! Small prime fields shared by the p-adic lifting and Hankel algorithms.

/// A checked prime modulus. Trial division is bounded by √(u32::MAX) = 65536.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct PrimeField {
    modulus: u32,
}

impl PrimeField {
    pub fn new(modulus: u32) -> Option<Self> {
        if modulus < 2 {
            return None;
        }
        if modulus > 2 && modulus.is_multiple_of(2) {
            return None;
        }
        let mut d = 3;
        while d <= modulus / d {
            if modulus.is_multiple_of(d) {
                return None;
            }
            d += 2;
        }
        Some(Self { modulus })
    }

    pub const fn modulus(self) -> u32 {
        self.modulus
    }

    pub fn add(self, a: u32, b: u32) -> u32 {
        ((a as u64 + b as u64) % self.modulus as u64) as u32
    }

    pub fn sub(self, a: u32, b: u32) -> u32 {
        let p = self.modulus as u64;
        ((a as u64 + p - b as u64 % p) % p) as u32
    }

    pub fn mul(self, a: u32, b: u32) -> u32 {
        ((a as u64 * b as u64) % self.modulus as u64) as u32
    }

    /// Fermat inverse; zero has no inverse. Only valid because construction checked primality.
    pub fn inverse(self, a: u32) -> Option<u32> {
        if a.is_multiple_of(self.modulus) {
            return None;
        }
        let (mut base, mut exp, mut result) = (a % self.modulus, self.modulus - 2, 1);
        while exp > 0 {
            if exp & 1 != 0 {
                result = self.mul(result, base);
            }
            base = self.mul(base, base);
            exp >>= 1;
        }
        Some(result)
    }
}

#[cfg(test)]
mod tests {
    use super::PrimeField;

    #[test]
    fn checked_primes_and_inverses() {
        assert!(PrimeField::new(1).is_none());
        assert!(PrimeField::new(21).is_none());
        for p in [2, 3, 7, 101, 65_537] {
            let f = PrimeField::new(p).unwrap();
            for a in 1..p.min(100) {
                assert_eq!(f.mul(a, f.inverse(a).unwrap()), 1);
            }
            assert_eq!(f.inverse(0), None);
        }
    }
}
