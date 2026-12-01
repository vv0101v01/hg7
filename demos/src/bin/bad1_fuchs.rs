fn main() {
    // exponents sum to 0.9, not 1 → not realisable by any Fuchsian equation
    let _s = hypergeom::riemann_p! {
        points = [0, 1, inf],
        upper  = [0, 0, 1/4],
        lower  = [1/2, 1/3, -1/5],
    };
}
