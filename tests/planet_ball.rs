//! EXPERIMENT (`docs/experiments/planet-collapse.md`): a ball of rock falling
//! in under gravity and its own pressure, with no world round it.
use phys::math::{v3, Vec3};
use phys::solvers::gravity::*;
use phys::state::*;
fn env(k:&str,d:f64)->f64{std::env::var(k).ok().and_then(|p|p.parse().ok()).unwrap_or(d)}
/// Prints density by depth and the energy kept; asserts nothing.
#[test]
#[ignore = "a measurement, not a check"]
fn ball(){
    let n=env("COUNT",1024.0) as usize; let r0=env("R0",2.0e7); let m=6.0e24; let dt=env("PACE",20.0);
    let mut s=12345u64; let mut rnd=||{s^=s<<13;s^=s>>7;s^=s<<17;(s>>11) as f64/(1u64<<53) as f64};
    let mut b:Vec<Body>=Vec::new();
    while b.len()<n{ let p=v3(rnd()*2.0-1.0,rnd()*2.0-1.0,rnd()*2.0-1.0); if p.norm()<1.0{ b.push(Body{pos:p.scale(r0),mass:m/n as f64,temperature:300.0,kind:BodyKind::Grain,..Default::default()}); } }
    let mut reg=phys::chem::Registry::default();
    let id=reg.intern(phys::material::substances::silica_arrangement()).unwrap();
    let mut mix=phys::chem::Mixture::new(); mix.add(id,phys::chem::Phase::Solid,1.0);
    let c=phys::eos::Eos::of_mixture(&mix,&reg,300.0).condensed().unwrap();
    println!("rest {:.0} K {:.3e} n {} c0 {:.0}",c.rest_density,c.bulk_modulus,c.stiffening,c.sound_speed(c.rest_density));
    let soft=env("SOFT",0.3)*2.0e7/(n as f64).cbrt();
    let pr=GravityParams{theta:env("THETA",0.5),softening:soft,retarded:env("RET",1.0)>0.0,post_newtonian:env("PN",1.0)>0.0,quadrupole:env("QUAD",1.0)>0.0};
    let e0=total_energy(&b,pr);
    let steps=(env("END",12000.0)/dt) as usize;
    for k in 0..=steps{
        if k%(steps/12)==0{
            let com=b.iter().fold(Vec3::ZERO,|a,x|a+x.pos).scale(1.0/n as f64);
            let mut r:Vec<f64>=b.iter().map(|x|(x.pos-com).norm()).collect(); r.sort_by(|a,b|a.partial_cmp(b).unwrap());
            let rr=r[n*95/100]; let mut hist=[0.0f64;8]; for x in &r{ let i=(x/1.0e6) as usize; if i<8{hist[i]+=m/n as f64;} }
            let d:Vec<String>=hist.iter().enumerate().map(|(i,h)|format!("{:.0}",h/(4.18879*1e18*(((i+1) as f64).powi(3)-(i as f64).powi(3))))).collect();
            let th:f64=b.iter().map(|x|x.internal_energy).sum();
            println!("t {:>6.0} r50/r95 {:.2} r95 {:.2e} T {:.0} E {:.3} density by 1000 km shell {}",k as f64*dt,r[n/2]/rr,rr,b.iter().map(|x|x.temperature).sum::<f64>()/n as f64,(total_energy(&b,pr)+th)/e0,d.join(" "));
        }
        step_condensed(&mut b,dt,pr,c);
    }
}

/// The four-core step and the one-core step give the same answer.
#[test]
fn the_parallel_step_matches_the_plain_one(){
    let n=2000; let mut s=99u64; let mut rnd=||{s^=s<<13;s^=s>>7;s^=s<<17;(s>>11) as f64/(1u64<<53) as f64};
    let mut b:Vec<Body>=Vec::new();
    while b.len()<n{ let p=v3(rnd()*2.0-1.0,rnd()*2.0-1.0,rnd()*2.0-1.0); if p.norm()<1.0{ b.push(Body{pos:p.scale(8.5e6),vel:p.scale(-3.0e3),mass:6.0e24/n as f64,temperature:300.0,kind:BodyKind::Grain,..Default::default()}); } }
    let c=phys::eos::Condensed{rest_density:2644.0,bulk_modulus:1.808e11,stiffening:4.0};
    let pr=GravityParams{theta:0.5,softening:4.0e5,retarded:true,post_newtonian:true,quadrupole:true};
    let mut a=b.clone();
    std::env::set_var("SLOW","1"); let t=std::time::Instant::now(); for _ in 0..10{step_condensed(&mut a,40.0,pr,c);} let ta=t.elapsed();
    std::env::remove_var("SLOW"); let t=std::time::Instant::now(); for _ in 0..10{step_condensed(&mut b,40.0,pr,c);} let tb=t.elapsed();
    let mut w=(0.0f64,0.0f64,0.0f64);
    for (x,y) in a.iter().zip(&b){ w.0=w.0.max((x.pos-y.pos).norm()); w.1=w.1.max((x.vel-y.vel).norm()); w.2=w.2.max((x.temperature-y.temperature).abs()); }
    println!("largest difference: {:.3e} m {:.3e} m/s {:.3e} K; one core {:?}, all {:?}; mean T {:.0}",w.0,w.1,w.2,ta,tb,a.iter().map(|x|x.temperature).sum::<f64>()/n as f64);
    assert!(w.0<1.0 && w.2<0.01);
}
