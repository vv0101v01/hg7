fn main() {
    // denominator parameter is a non-positive integer → pole
    let _f = hypergeom::pfq![1/2, 1/3; -2;];
}
