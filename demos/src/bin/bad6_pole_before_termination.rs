fn main() {
    // Denominator (-1)_k vanishes at k=2, but the numerator terminates only at k=3.
    let _ = hypergeom::pfq![-3, 1/3; -1;];
}
