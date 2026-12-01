// Independent cross-check against mpmath 1.3.0 (values pasted from a separate process).
fn main() {
    use hypergeom::cx::{c, cr};
    let rf = |v: f64| ((v - 1.8028871051193044202) / 1.8028871051193044202).abs();
    println!(
        "2F1(0.3,0.7;1.3;1)   rust = {:.17}  err = {:.2e}",
        hypergeom::gauss::f2f1(cr(0.3), cr(0.7), cr(1.3), cr(1.0)).re,
        rf(hypergeom::gauss::f2f1(cr(0.3), cr(0.7), cr(1.3), cr(1.0)).re)
    );
    let v = hypergeom::gauss::f2f1(cr(0.5), cr(0.5), cr(1.0), c(-3.0, 4.0));
    let (wr, wi) = (0.60706721332215259416, 0.14701488735249276838);
    println!(
        "2F1(1/2,1/2;1;-3+4i) rust = ({:.17},{:.17})  err = {:.2e}",
        v.re,
        v.im,
        (((v.re - wr).powi(2) + (v.im - wi).powi(2)).sqrt() / (wr * wr + wi * wi).sqrt())
    );
    let u = hypergeom::confluent::m1f1(cr(0.5), cr(1.2), cr(-2.0)).re;
    println!(
        "1F1(0.5;1.2;-2)     rust = {:.17}  err = {:.2e}",
        u,
        ((u - 0.52952328450431335035) / 0.52952328450431335035).abs()
    );
    let p = hypergeom::pochhammer::pochhammer(c(0.5, 0.25), 7);
    println!(
        "(0.5+0.25i)_7       rust = ({:.10},{:.10})  err = {:.2e}",
        p.re,
        p.im,
        (((p.re - 714.2913818359375f64).powi(2) + (p.im - 976.26190185546875f64).powi(2)).sqrt()
            / 1186.7)
    );
    // G^{1,2}_{2,2}( z | a=(0,0.3) ; b=(0.7,0) )  →  first m=1 b's, first n=2 a's
    let gm = hypergeom::meijer::MeijerG {
        m: 1,
        n: 2,
        a: vec![cr(0.0), cr(0.3)],
        b: vec![cr(0.7), cr(0.0)],
    };
    let g = gm.mb(cr(0.7));
    println!(
        "G^(1,2)_(2,2)(0.7)  rust = ({:.13},{:.3e})  err = {:.2e}",
        g.re,
        g.im,
        ((g.re - 0.32884626192352873295) / 0.32884626192352873295).abs()
    );
    let k = hypergeom::gauss::series(cr(0.5), cr(0.5), cr(1.0), cr(0.9));
    let _ = k;
    println!(
        "K(m=0.9) via AGM = {:.17}",
        std::f64::consts::FRAC_PI_2 * {
            let (mut a, mut b) = (1.0f64, (1.0f64 - 0.9f64).sqrt());
            while (a - b).abs() > 2.0 * f64::EPSILON * a {
                let t = 0.5 * (a + b);
                b = (a * b).sqrt();
                a = t;
            }
            1.0 / a
        }
    );
}
