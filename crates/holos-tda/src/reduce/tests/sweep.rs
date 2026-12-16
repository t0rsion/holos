use super::{Cochain, Rows};

#[test]
fn directed_words_match_scalar_arithmetic() {
    for p in [2u64, 3, 5, 7, 47, 32749] {
        let mut x = Cochain {
            planes: (0..(p - 1).ilog2() + 1).map(|_| Rows::new(66)).collect(),
            p,
        };
        let values: Vec<_> = if p <= 7 {
            (0..p).collect()
        } else {
            vec![0, 1, 2, p / 2, p / 2 + 1, p - 2, p - 1]
        };
        let n = values.len();
        let pair = |w: usize| (values[w / n % n], values[w % n]);
        for w in 0..64 {
            let (a, b) = pair(w);
            for (u, c) in [(64, a), (65, b)] {
                if c != 0 {
                    x.add(u, w, c);
                    assert_eq!(x.get(w, u), p - c);
                }
            }
        }
        for &c in &values {
            let mask = x.nonzero(64, 65, c, 0);
            for w in 0..64 {
                let (a, b) = pair(w);
                assert_eq!((mask >> w) & 1 != 0, (c + b) % p != a);
            }
        }
        x.add(64, 65, p - 1);
        x.add(64, 65, 1);
        assert_eq!((x.get(64, 65), x.get(65, 64)), (0, 0));
    }
}
