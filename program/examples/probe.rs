use phys_program::{net, session::attend, worlds};
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let n: u64 = a[2].parse().unwrap();
    let (at, ev) = net::listen("127.0.0.1:0").unwrap();
    let _t;
    match worlds::named(&a[1]) {
        Some(w) => w.open(at.to_string(), 1).unwrap(),
        None => _t = phys_program::launch::Running(phys_program::launch::run(&phys_program::launch::build(&a[1]).unwrap(), a.get(3).map(|s| s.as_str()), &at.to_string(), true).unwrap()),
    }
    attend(&ev, std::time::Duration::from_secs(20), |s| {
        println!("-- {} t={:.3e} cam at {:.3e} from {:?}", s.known.number, s.known.instant, s.camera.as_ref().unwrap().at.norm(), s.camera.as_ref().unwrap().anchor);
        println!("  hello {:?}", s.hello.observers);
        let c = s.camera.as_ref().unwrap();
        println!("  cam {:?} fwd {:?} up {:?} pose {:?}", c.at, c.forward(), c.up(&s.known), c.pose(&s.known));
        println!("  mid {:?}", phys_program::picture::pick(&s.known, &c.pose(&s.known).unwrap(), phys::math::v3(0.0, 0.0, -1.0)));
        for (k, h) in s.known.iter().take(9) {
            println!("   parent {:?} angle {}", h.facts.parent, h.angle);
            let far = h.specks.iter().map(|s| (s.pos[0].powi(2) + s.pos[1].powi(2) + s.pos[2].powi(2)).sqrt()).fold(0.0f32, f32::max);
            println!("  {k:?} tier {} r {:.3e} m {:.3e} T {:.3e} L {:.3e} specks {} first {} stride {} far {far:.2} described {} cells {} slot {} of ground {}", h.facts.tier, h.facts.radius, h.facts.mass, h.facts.temperature, h.facts.luminosity, h.specks.len(), h.first, h.stride,
                h.described.is_some(), h.ground().map(|g| g.cells as i64).unwrap_or(-1), h.facts.slot, h.of_the_ground());
            if let Some(g) = h.ground().filter(|g| !g.heights.is_empty()) {
                let (lo, hi) = g.heights.iter().fold((f32::MAX, f32::MIN), |a, x| (a.0.min(*x), a.1.max(*x)));
                println!("     heights {lo:.3e} {hi:.3e} side {:.3e} level {} sphere {:.6e}", g.side, g.level, g.sphere);
            }
            if let Some(phys::view::Described::Sheet(x)) = &h.described {
                println!("     sheet {}x{} dx {:.4} (bed+depth mm, depth mm)", x.nx, x.ny, x.dx);
                for j in (0..x.ny as usize).step_by(x.ny as usize / 10) {
                    println!("     {}", (0..x.nx as usize).step_by(x.nx as usize / 10).map(|i| { let k = j * x.nx as usize + i; format!("{:7.2}/{:5.2}", (x.bed[k] + x.depth[k]) * 1e3, x.depth[k] * 1e3) }).collect::<Vec<_>>().join(" "));
                }
            }
            if let Some(phys::view::Described::Sea(x)) = &h.described { println!("     sea r {:.6e} depth {:.3e}", x.radius, x.depth); }
            if let Some(phys::view::Described::Air(x)) = &h.described { println!("     air base {:.6e} h {:.3e} rho {}", x.base, x.height, x.density); }
        }
        if s.known.number >= n { tris(&s.picture(&phys_program::optics::Approximate, 1e-3)); }
        s.known.number >= n
    });
}
#[allow(dead_code)]
fn tris(p: &phys_program::picture::Picture) {
    for t in p.ground_faces.chunks(3) {
        let v: Vec<_> = t.iter().map(|&k| p.ground[k as usize]).collect();
        let c: Vec<[f64; 2]> = v.iter().map(|c| [c.at[0] as f64, c.at[1] as f64]).collect();
        let e = |a: [f64; 2], b: [f64; 2]| a[0] * b[1] - a[1] * b[0];
        let (x, y, z) = (e(c[0], c[1]), e(c[1], c[2]), e(c[2], c[0]));
        if (x > 0.0 && y > 0.0 && z > 0.0) || (x < 0.0 && y < 0.0 && z < 0.0) {
            println!("   hit z {:?} cell {:?}", v.iter().map(|c| c.at[2]).collect::<Vec<_>>(), v.iter().map(|c| c.cell).collect::<Vec<_>>());
        }
    }
}
