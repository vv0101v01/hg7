fn main() {
    for f in [
        hypergeom::mirror::quintic(),
        hypergeom::mirror::p2(),
        hypergeom::mirror::conifold(),
    ] {
        let zq = hypergeom::mirror::invert_mirror(f, 6).unwrap();
        let (q, _) = hypergeom::mirror::mirror(f, 6);
        println!("{}: z(q) = {:?}", f.name, &zq.0[..4]);
        println!("{}: q(z) = {:?}", f.name, &q.0[..4]);
        // round-trip: q(z(q)) should be q
        let back = hypergeom::mirror::roundtrip_check(f, 6);
        println!("{}: roundtrip max err = {:.3e}", f.name, back);
    }
}
