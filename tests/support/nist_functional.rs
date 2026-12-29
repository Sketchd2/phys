//! NIST's functional, for checking against NIST's atoms and nothing else: the
//! uniform gas's exchange, Vosko, Wilk and Nusair's fit of its correlation
//! (Can. J. Phys. 58, 1200 (1980), the fit to Ceperley and Alder), and, where a speed of light
//! is given, MacDonald and Vosko's relativistic exchange (J. Phys. C 12, 2977
//! (1979)). The engine's own correlation is Perdew and Wang's fit of the same
//! simulation; the two put tin a few millihartree apart, a thousand times
//! what these comparisons resolve. No spin in the correlation: only equal spins are
//! compared.

fn correlation(n: f64) -> f64 {
    let (a, x0, b, c) = (0.0310907, -0.10498, 3.72744, 12.9352);
    let rs = (3.0 / (4.0 * std::f64::consts::PI * n)).powf(1.0 / 3.0);
    let x = rs.sqrt();
    let big = |x: f64| x * x + b * x + c;
    let q = f64::sqrt(4.0 * c - b * b);
    let at = (q / (2.0 * x + b)).atan();
    n * a * ((x * x / big(x)).ln() + 2.0 * b / q * at - b * x0 / big(x0) * (((x - x0) * (x - x0) / big(x)).ln() + 2.0 * (b + 2.0 * x0) / q * at))
}

fn exchange(n: f64, light: Option<f64>) -> f64 {
    let pi = std::f64::consts::PI;
    let e = -0.75 * (3.0 / pi).powf(1.0 / 3.0) * n.powf(4.0 / 3.0);
    let Some(c) = light else { return e };
    let b = (3.0 * pi * pi * n).powf(1.0 / 3.0) / c;
    // The bracket is 2b/3 for small b, where its two terms cancel.
    let bracket = if b < 1e-2 { b * (2.0 / 3.0 - b * b / 5.0 + 3.0 / 28.0 * b.powi(4)) } else { (b * (1.0 + b * b).sqrt() - b.asinh()) / (b * b) };
    e * (1.0 - 1.5 * bracket * bracket)
}

/// Energy density and potential at equal spins, in the solver's form.
pub fn lda_vwn(a: f64, b: f64, light: Option<f64>) -> (f64, [f64; 5]) {
    let n = a + b;
    if n < 1e-25 {
        return (0.0, [0.0; 5]);
    }
    let e = |n: f64| exchange(n, light) + correlation(n);
    // Five-point slope in ln n: the function is smooth there, and it is good
    // to 1e-11 of itself, beyond what the comparison resolves.
    let h = 2e-3f64;
    let f = |k: f64| e(n * (k * h).exp());
    let v = (8.0 * (f(1.0) - f(-1.0)) - (f(2.0) - f(-2.0))) / (12.0 * h * n);
    (e(n), [v, v, 0.0, 0.0, 0.0])
}

/// The same without relativity for unequal spins: NIST's LSD. Vosko, Wilk and
/// Nusair's three fits and their interpolation between none and all polarised.
#[allow(dead_code)]
pub fn lsd_vwn(a: f64, b: f64) -> (f64, [f64; 5]) {
    let pi = std::f64::consts::PI;
    if a + b < 1e-25 {
        return (0.0, [0.0; 5]);
    }
    let e = |a: f64, b: f64| -> f64 {
        let n = a + b;
        let z = (a - b) / n;
        let x = (3.0 / (4.0 * pi * n)).powf(1.0 / 6.0);
        let fit = |amp: f64, x0: f64, b: f64, c: f64| {
            let big = |x: f64| x * x + b * x + c;
            let q = f64::sqrt(4.0 * c - b * b);
            let at = (q / (2.0 * x + b)).atan();
            amp * ((x * x / big(x)).ln() + 2.0 * b / q * at - b * x0 / big(x0) * (((x - x0) * (x - x0) / big(x)).ln() + 2.0 * (b + 2.0 * x0) / q * at))
        };
        let para = fit(0.0310907, -0.10498, 3.72744, 12.9352);
        let ferro = fit(0.01554535, -0.325, 7.06042, 18.0578);
        let stiff = fit(-1.0 / (6.0 * pi * pi), -0.0047584, 1.13107, 13.0045);
        let f = ((1.0 + z).powf(4.0 / 3.0) + (1.0 - z).powf(4.0 / 3.0) - 2.0) / (2.0 * (2f64.powf(1.0 / 3.0) - 1.0));
        let f2 = 4.0 / (9.0 * (2f64.powf(1.0 / 3.0) - 1.0));
        let z4 = z.powi(4);
        let ex = -0.75 * (6.0 / pi).powf(1.0 / 3.0) * (a.powf(4.0 / 3.0) + b.powf(4.0 / 3.0));
        ex + n * (para + stiff * f / f2 * (1.0 - z4) + (ferro - para) * f * z4)
    };
    // Five points in ln of each spin's density; a spin nearly absent has a
    // potential nobody occupies.
    let h = 2e-3f64;
    let slope = |g: &dyn Fn(f64) -> f64, n: f64| if n < 1e-25 { 0.0 } else { (8.0 * (g(1.0) - g(-1.0)) - (g(2.0) - g(-2.0))) / (12.0 * h * n) };
    let va = slope(&|k| e(a * (k * h).exp(), b), a);
    let vb = slope(&|k| e(a, b * (k * h).exp()), b);
    (e(a, b), [va, vb, 0.0, 0.0, 0.0])
}
