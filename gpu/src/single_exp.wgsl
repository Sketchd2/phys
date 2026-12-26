// exp(-x), 0 <= x <= 40, in single precision, to about its last place: a card's own may
// be 3 + 2x units of it off.
fn exp_of(x: f32) -> f32 {
    let k = round(x * -1.44269504);
    let q = (-x - k * 6.93145752e-1) - k * 1.42860677e-6;
    var p = 1.9841270e-4;
    p = p * q + 1.3888889e-3;
    p = p * q + 8.3333333e-3;
    p = p * q + 4.1666667e-2;
    p = p * q + 1.6666667e-1;
    p = p * q + 0.5;
    p = p * q + 1.0;
    p = p * q + 1.0;
    return p * bitcast<f32>(u32(i32(k) + 127) << 23u);
}
