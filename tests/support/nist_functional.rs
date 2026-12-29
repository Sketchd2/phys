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
