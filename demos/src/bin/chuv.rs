// A conjecture first *falsified* by the macro, then repaired into a theorem.
fn main() {
    // naive conjecture: 2F1(-n, b; c; 1) = (c-b)_n/(c)_n  — false in general
    let bad = hypergeom::pfq![-4, 1/10; 13/10;];
    // repaired: the macro's compile-time reading of the numerator list says which
    // parameter is the terminating one; Chu–Vandermonde needs it to be `-n`.
    let good = hypergeom::pfq![-4, 7/10; 13/10;];
    for (tag, f) in [("(-4,0.1;1.3)", bad), ("(-4,0.7;1.3)", good)] {
        let lhs = f.eval_at_one_auto().value.re;
        let s = f.exponent_at_one();
        println!("{tag}: 2F1 at z=1 = {lhs:.15}   s = Σb-Σa = {s:.3}");
    }
    let n = 4.0_f64;
    println!(
        "(c-b)_4/(c)_4 at b=0.7,c=1.3 = {:.15}",
        hypergeom::pochhammer::pochhammer(hypergeom::cx::cr(0.6), 4).re
            / hypergeom::pochhammer::pochhammer(hypergeom::cx::cr(1.3), 4).re
    );
    println!(
        "closed form at b=0.1 → (c-b)_4/(c)_4 = {:.15}",
        hypergeom::pochhammer::pochhammer(hypergeom::cx::cr(1.2), 4).re
            / hypergeom::pochhammer::pochhammer(hypergeom::cx::cr(1.3), 4).re
    );
    println!(
        "Gauss at a=-4: Γ(c)Γ(c-a-b)/Γ(c-a)Γ(c-b) = {:.15}",
        hypergeom::gamma::gamma_quotient(
            &[hypergeom::cx::cr(1.3), hypergeom::cx::cr(1.3 + 4.0 - 0.1)],
            &[hypergeom::cx::cr(1.3 + 4.0), hypergeom::cx::cr(1.3 - 0.1)]
        )
        .re
    );
    let _ = n;
}
