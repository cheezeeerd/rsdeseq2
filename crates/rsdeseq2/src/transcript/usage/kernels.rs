//! Elementary functions of many values at once.
//!
//! The loops hold plain arithmetic without branches, which the compiler turns
//! into vector instructions. They give the same results on every platform.
use crate::numeric::math::ProfileMath;

const LN_2_HIGH: f64 = 0.6931471803691238;
const LN_2_LOW: f64 = 1.9082149292705877e-10;
/// Adding and subtracting this rounds to an integer, whose bits are then the
/// lowest of the sum.
const ROUND: f64 = 6_755_399_441_055_744.0;
/// Arguments up to this size have a normal result.
const EXP_LIMIT: f64 = 700.0;

/// Terms `1 / 13!` to `1 / 2!` of the exponential series.
const EXP_TERMS: [f64; 12] = [
    1.6059043836821613e-10,
    2.08767569878681e-09,
    2.505210838544172e-08,
    2.755731922398589e-07,
    2.7557319223985893e-06,
    2.48015873015873e-05,
    0.0001984126984126984,
    0.001388888888888889,
    0.008333333333333333,
    0.041666666666666664,
    0.16666666666666666,
    0.5,
];

/// `x = n ln 2 + r` with `|r| <= ln(2) / 2`: returns `2^n` and `exp(r) - 1`, for
/// which 13 terms of the Taylor series reach rounding error.
#[inline(always)]
fn split_exp(value: f64) -> (f64, f64) {
    let shifted = value * std::f64::consts::LOG2_E + ROUND;
    let count = shifted - ROUND;
    let rest = (value - count * LN_2_HIGH) - count * LN_2_LOW;
    let mut sum = 0.0;
    for term in EXP_TERMS {
        sum = sum * rest + term;
    }
    let power = f64::from_bits(shifted.to_bits().wrapping_add(1023) << 52);
    (power, rest + rest * rest * sum)
}

fn within_exp_limit(values: &[f64]) -> bool {
    values
        .iter()
        .fold(true, |within, value| within & (value.abs() <= EXP_LIMIT))
}

/// Replace each value by its exponential.
pub(super) fn exp_all(values: &mut [f64]) {
    if within_exp_limit(values) {
        for value in values {
            let (power, rest) = split_exp(*value);
            *value = (1.0 + rest) * power;
        }
    } else {
        for value in values {
            *value = value.exp_p();
        }
    }
}

/// Replace each value by its exponential minus one.
pub(super) fn exp_m1_all(values: &mut [f64]) {
    if within_exp_limit(values) {
        for value in values {
            let (power, rest) = split_exp(*value);
            *value = rest * power + (power - 1.0);
        }
    } else {
        for value in values {
            *value = value.exp_m1_p();
        }
    }
}

/// Largest argument of the series in [`ln_scale_growth`].
const SERIES_LIMIT: f64 = 0.14;

/// Change of `ln(1 + dispersion * mean)` when each mean grows by a factor
/// `1 + growth`.
///
/// With `b` and `a` the arguments of the logarithm before and after,
/// `ln(a / b) = 2 artanh((a - b) / (a + b))`. For ratios near one, ten more
/// terms of the series reach rounding error. As `a - b` comes from the growth,
/// rounding of the mean only scales the result.
pub(super) fn ln_scale_growth(means: &[f64], growths: &[f64], dispersion: f64, logs: &mut [f64]) {
    const TERMS: [f64; 10] = [
        0.047619047619047616,
        0.05263157894736842,
        0.058823529411764705,
        0.06666666666666667,
        0.07692307692307693,
        0.09090909090909091,
        0.1111111111111111,
        0.14285714285714285,
        0.2,
        0.3333333333333333,
    ];
    let mut near = true;
    for ((mean, growth), log) in means.iter().zip(growths).zip(logs.iter_mut()) {
        let mean = dispersion * mean;
        let difference = mean * growth;
        *log = difference / (2.0 + 2.0 * mean + difference);
        near &= log.abs() <= SERIES_LIMIT;
    }
    if !near {
        for ((mean, growth), log) in means.iter().zip(growths).zip(logs) {
            let mean = dispersion * mean;
            let difference = mean * growth;
            *log = if difference >= 0.0 {
                (difference / (1.0 + mean)).ln_1p_p()
            } else {
                -(-difference / (1.0 + mean * (1.0 + growth))).ln_1p_p()
            };
        }
        return;
    }
    for log in logs {
        let square = *log * *log;
        let mut sum = 0.0;
        for term in TERMS {
            sum = sum * square + term;
        }
        *log = 2.0 * (*log + *log * (square * sum));
    }
}

/// Sum in four lanes.
#[inline]
pub(super) fn sum(values: &[f64]) -> f64 {
    let (lanes, rest) = values.as_chunks::<4>();
    let mut sums = [0.0; 4];
    for lane in lanes {
        for (sum, value) in sums.iter_mut().zip(lane) {
            *sum += value;
        }
    }
    (sums[0] + sums[1]) + (sums[2] + sums[3]) + rest.iter().sum::<f64>()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exponentials_are_accurate() {
        let points = (-70_000..=70_000)
            .map(|k| f64::from(k) * 0.009_999_7)
            .collect::<Vec<_>>();
        let mut values = points.clone();
        exp_all(&mut values);
        for (point, value) in points.iter().zip(&values) {
            let expected = libm::exp(*point);
            assert!(
                (value / expected - 1.0).abs() < 4.0 * f64::EPSILON,
                "{point}: {value} {expected}"
            );
        }
        let mut extreme = [-800.0, 0.0, 800.0];
        exp_all(&mut extreme);
        assert_eq!(extreme, [0.0, 1.0, f64::INFINITY]);
    }

    #[test]
    fn small_exponentials_minus_one_are_accurate() {
        for size in [1e-12, 1e-3, 0.3, 2.0, 40.0, 705.0] {
            let points = (-50..=50)
                .map(|k| size * f64::from(k) / 50.0)
                .collect::<Vec<_>>();
            let mut values = points.clone();
            exp_m1_all(&mut values);
            for (point, value) in points.iter().zip(&values) {
                let expected = libm::expm1(*point);
                assert!(
                    (value - expected).abs() <= 4.0 * f64::EPSILON * expected.abs(),
                    "{point}: {value} {expected}"
                );
            }
        }
    }

    #[test]
    fn changes_of_the_logarithm_are_accurate() {
        for dispersion in [1e-8, 0.01, 0.3, 20.0] {
            for spread in [1e-9, 1e-3, 0.2, 5.0] {
                let means = (0..200)
                    .map(|k| (f64::from(k) * 0.07 - 4.0).exp())
                    .collect::<Vec<_>>();
                let growths = (0..200)
                    .map(|k| libm::expm1(spread * (f64::from(k) / 100.0 - 1.0)))
                    .collect::<Vec<_>>();
                let mut logs = vec![0.0; means.len()];
                ln_scale_growth(&means, &growths, dispersion, &mut logs);
                for ((mean, growth), log) in means.iter().zip(&growths).zip(&logs) {
                    let ratio = dispersion * mean / (1.0 + dispersion * mean) * growth;
                    let expected = libm::log1p(ratio);
                    // The reference loses digits as its argument nears -1.
                    let bound = 1e-15 * (expected.abs() + ratio.abs() / (1.0 + ratio));
                    assert!(
                        (log - expected).abs() <= bound,
                        "{mean} {growth} {dispersion}: {log} {expected}"
                    );
                }
            }
        }
    }

    #[test]
    fn lanes_add_everything() {
        let values = (1..=11).map(f64::from).collect::<Vec<_>>();
        assert_eq!(sum(&values), 66.0);
        assert_eq!(sum(&values[..3]), 6.0);
        assert_eq!(sum(&[]), 0.0);
    }
}
