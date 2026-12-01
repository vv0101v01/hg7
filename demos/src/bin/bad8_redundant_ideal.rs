// A compile-time quotient presentation should not silently keep redundant generators.
const BAD: hypergeom::geometry::MonomialIdeal2<2> = hypergeom::monomial_ideal2!([1, 1], [2, 1]); // xy divides x²y

fn main() {
    let _ = BAD;
}
