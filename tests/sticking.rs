//! Things that meet and stick, against Smoluchowski's own answers.

use phys::solvers::sticking::{grow, Meet};

/// All meet alike: the number falls as `1 / (1 + t/2)`, and the mean weight over weight rises as `1 + t`. Then the heavier the more often, as both together: number `exp(-t)`.
#[test]
fn they_grow_as_smoluchowski_says() {
    for (fine, near) in [(2.0, 0.01), (4.0, 0.01)] {
    let n = (30.0 * fine) as usize;
    let each: Vec<f64> = (0..n).map(|k| 2f64.powf(k as f64 / fine)).collect();
    for sum in [false, true] {
        for t in [1.0, 2.0, if sum { 3.0 } else { 100.0 }] {
            let mut much = vec![0.0; n];
            much[0] = 1.0;
            let g = grow(&each, &mut much, t, &[], |i, j| Meet { often: if sum { each[i] + each[j] } else { 1.0 }, whole: each[i] + each[j], rest: 0 });
            let count: f64 = much.iter().zip(&each).map(|(m, e)| m / e).sum();
            let should = if sum { (-t as f64).exp() } else { 1.0 / (1.0 + 0.5 * t) };
            let w: f64 = much.iter().zip(&each).map(|(m, e)| m * e).sum();
            let heavy = if sum { (2.0 * t as f64).exp() } else { 1.0 + t };
            let all: f64 = much.iter().sum();
            println!("{} at {t}: number {:.4} of what it should be, weight {:.4}, all {:.1e} off; {} steps", if sum { "by weight" } else { "alike" }, count / should, w / heavy, all - 1.0, g.steps);
            assert!((all - 1.0).abs() < 1e-12 && (count / should - 1.0).abs() < if sum { near } else { 0.01 });
            let given: f64 = g.gave.iter().map(|g| g.3).sum();
            assert!(given > 0.0 && g.kept.iter().all(|k| (0.0..=1.0).contains(k)));
        }
    }
    }
}

/// Where all stick below a weight and go to dust above it, what there is comes to lie the same way for good, whatever it began as, and none is lost.
#[test]
fn what_sticks_and_breaks_comes_to_rest() {
    let n = 40;
    let each: Vec<f64> = (0..n).map(|k| 2f64.powi(k as i32)).collect();
    let dust: Vec<f64> = (0..n).map(|k| if k == 0 { 1.0 } else { 0.0 }).collect();
    let go = |from: usize, t: f64| {
        let mut much = vec![0.0; n];
        much[from] = 1.0;
        let g = grow(&each, &mut much, t, &[dust.clone()], |i, j| {
            let both = each[i] + each[j];
            Meet { often: (each[i].cbrt() + each[j].cbrt()).powi(2), whole: if both < 1e6 { both } else { 0.0 }, rest: 0 }
        });
        println!("from {from}: all {:.1e} off, {} steps", much.iter().sum::<f64>() - 1.0, g.steps);
        assert!((much.iter().sum::<f64>() - 1.0).abs() < 1e-12);
        much
    };
    let (a, b) = (go(0, 1e5), go(25, 1e5));
    let most = a.iter().zip(&b).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
    println!("{most:.1e} apart; most at {:?}", a.iter().enumerate().max_by(|a, b| a.1.total_cmp(b.1)));
    assert!(most < 1e-6 && a[25..].iter().sum::<f64>() < 1e-9);
}
