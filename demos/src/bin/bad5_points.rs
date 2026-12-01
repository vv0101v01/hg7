fn main() {
    // Gauss parameter extraction is only defined for the normalised 0,1,∞ coordinate.
    let _ = hypergeom::riemann_p! {
        points = [0, 2, inf],
        upper = [0, 0, 7/24],
        lower = [1/2, 1/4, -1/24],
    };
}
