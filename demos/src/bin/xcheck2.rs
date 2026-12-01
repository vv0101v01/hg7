//! Independent high-precision cross-check: prints the *values* the Rust code produces,
//! to be compared against mpmath in a separate script (the point is that no mpmath
//! result is hard-coded in the Rust source).
fn main() {
    use hypergeom::cx::cr;
    // Laguerre / Hermite / Wilson / Racah / q-Racah / RS / RR
    println!(
        "laguerre(5,1.5,2.3)   = {:.17}",
        hypergeom::orthopoly::laguerre(5, 1.5, 2.3).re
    );
    println!(
        "hermite(7,0.4)        = {:.17}",
        hypergeom::orthopoly::hermite(7, cr(0.4)).re
    );
    println!(
        "wilson(2,0.7,[.3,.5,.7,.9]) = {:.17}",
        hypergeom::orthopoly::wilson(2, 0.7, [0.3, 0.5, 0.7, 0.9]).re
    );
    println!(
        "racah(2,3,[.3,.5,.7,.9])    = {:.17}",
        hypergeom::orthopoly::racah(2, 3.0, [0.3, 0.5, 0.7, 0.9]).re
    );
    println!(
        "q_racah(2,3,...,0.9)        = {:.17}",
        hypergeom::orthopoly::q_racah(2, 3.0, [0.3, 0.5, 0.7, 0.9], 0.9).re
    );
    println!(
        "rogers_szego(5,0.3,0.7)     = {:.17}",
        hypergeom::q::rogers_szego(5, cr(0.3), cr(0.7)).re
    );
    // c/(ab) = 1/6 lies inside the q-Gauss convergence disk.
    let q_sum = hypergeom::q::q_gauss_series(cr(0.2), cr(0.3), cr(0.01), cr(0.5)).re;
    let q_product = hypergeom::q::q_gauss_product(cr(0.2), cr(0.3), cr(0.01), cr(0.5)).re;
    println!("q-Gauss sum/product (.2,.3;.01;.5) = {q_sum:.17} / {q_product:.17}");
    assert!((q_sum - q_product).abs() < 1e-11);
    println!(
        "rr_sum(0.37)                = {:.17}",
        hypergeom::q::rogers_ramanujan_sum(cr(0.37)).re
    );
    // elliptic
    println!(
        "K(0.81)                     = {:.17}",
        hypergeom::elliptic::ellip_k(0.81).re
    );
    println!(
        "E(0.81)                     = {:.17}",
        hypergeom::elliptic::ellip_e(0.81).re
    );
    println!(
        "K(-2)                       = {:.17}",
        hypergeom::elliptic::ellip_k(-2.0).re
    );
    // L-functions
    println!(
        "L(2,chi4)                   = {:.17}",
        hypergeom::lseries::l_chi4(cr(2.0)).re
    );
    println!(
        "L(0.6,chi4)                 = {:.17}",
        hypergeom::lseries::l_chi4(cr(0.6)).re
    );
    println!(
        "zeta(2,0.3)                 = {:.17}",
        hypergeom::lseries::hurwitz_zeta(cr(2.0), cr(0.3)).re
    );
    // s=1/2 < min(a,b)=1: the Mellin integral actually converges here.
    let mellin = hypergeom::lseries::mellin_2f1(cr(1.0), cr(1.0), cr(2.0), cr(0.5)).re;
    println!("mellin_2f1(1,1;2;s=.5)      = {mellin:.17} (want 2π)");
    assert!((mellin - std::f64::consts::TAU).abs() < 1e-10);
}
