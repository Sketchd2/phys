// exp(-x), 0 <= x <= 60, as `electrons::exponential::exp_neg`: WGSL has none in double.
fn exp_neg(x: f64) -> f64 {
    let k = i32(round(f32(x) * -1.44269504));
    let kd = f64(k);
    let q = (-x - kd * 6.931471803691238e-1lf) - kd * 1.9082149292705877e-10lf;
    var p = 1.6059043836821613e-10lf;
    p = p * q + 2.08767569878681e-9lf;
    p = p * q + 2.505210838544172e-8lf;
    p = p * q + 2.755731922398589e-7lf;
    p = p * q + 2.7557319223985893e-6lf;
    p = p * q + 2.48015873015873e-5lf;
    p = p * q + 1.984126984126984e-4lf;
    p = p * q + 1.388888888888889e-3lf;
    p = p * q + 8.333333333333333e-3lf;
    p = p * q + 4.1666666666666664e-2lf;
    p = p * q + 1.6666666666666666e-1lf;
    p = p * q + 0.5lf;
    p = p * q + 1.0lf;
    p = p * q + 1.0lf;
    // 2^k, k no less than -87, is a single-precision number exactly.
    return p * f64(bitcast<f32>(u32(k + 127) << 23u));
}
