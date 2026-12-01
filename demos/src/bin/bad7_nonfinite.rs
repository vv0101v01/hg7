fn main() {
    // Reject a compile-time floating-point infinity instead of emitting an invalid literal.
    let _ = hypergeom::pfq![1/0; 1;];
}
