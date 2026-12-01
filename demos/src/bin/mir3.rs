fn main() {
    use hypergeom::mirror::{
        instanton_from_exact, lambert_coefficients_exact, mirror, p2, quintic, quintic_yukawa_in_q,
    };

    // Published quintic counts; i128 keeps the degree-six count exact (f64 does not).
    let known: [i128; 6] = [
        2875,
        609250,
        317206375,
        242467530000,
        229305888887625,
        248249742118022000,
    ];
    let coefficients = lambert_coefficients_exact(5, &known).unwrap();
    assert_eq!(coefficients[2], 4_876_875); // n₁ + 8 n₂, not n₂ + 8 n₁
    let recovered = instanton_from_exact(&coefficients).unwrap();
    assert_eq!(recovered, known);
    println!("exact Lambert inversion of the literature K_A(q):");
    for (i, count) in recovered.iter().enumerate() {
        println!("  degree {}: {}", i + 1, count);
    }

    let (q, trial) = mirror(quintic(), 6);
    println!("mirror map q(z)    = {:?}", &q.0[..4]);
    println!("trial κ(dq/dz)³   = {:?}", &trial.0[..4]);
    println!(
        "normalized K_A(q) = {:?}",
        &quintic_yukawa_in_q(5).unwrap().0[..4]
    );
    let (q_p2, _) = mirror(p2(), 6);
    println!("P² mirror map      = {:?}", &q_p2.0[..3]);
}
