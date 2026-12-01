fn main() {
    // Antisymmetry alone does not make a bracket into a Lie algebra.
    let _ = hypergeom::lie3! {
        xy = [1, 0, 0], yz = [0, 1, 0], zx = [0, 0, 0]
    };
}
