fn main() {
    use hypergeom::mirror::{instanton_from, mirror, p2, quintic, Ser};
    // literature K_A(q); the first six GW numbers are known integers
    let qn: [f64; 7] = [
        2875.0,
        609250.0,
        317206375.0,
        242467530000.0,
        229305888887625.0,
        248249742118022000.0,
        217976313816965225000.0,
    ];
    let n = 8;
    let mut k = vec![0.0f64; n];
    k[0] = 5.0;
    // K_A(q) = κ + Σ_d n_d d³ q^d/(1−q^d): the *correct* coefficients are
    // K_d = Σ_{m|d} m³ n_{d/m}. (An earlier hand-built table omitted the divisor
    // contributions and made the inversion look broken; n₂ = 609250 needs K₂ = 4876875.)
    for d in 1..=6usize {
        let mut m = 1usize;
        while d * m < n {
            k[d * m] += qn[d - 1] * (m as f64).powi(3);
            m += 1;
        }
    }
    let ks = Ser::new(k);
    let rec = instanton_from(&ks, 7);
    println!("quintic Möbius inversion of the literature K_A(q):");
    for (i, v) in rec.iter().enumerate() {
        println!("  d={}: {:>20.3}  (want {:>20})", i + 1, v, qn[i]);
    }
    // pullback check: yukawa_in_q on the *computed* mirror, for the record
    let (q, kz) = mirror(quintic(), 6);
    println!("mirror map q(z)   = {:?}", &q.0[..4]);
    println!("A-model K(z)      = {:?}", &kz.0[..4]);
    println!("q2 = {:.3}", q.0[2]);
    let (q3, _) = mirror(p2(), 6);
    println!("P² mirror map     = {:?}", &q3.0[..3]);
}
