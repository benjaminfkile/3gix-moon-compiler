//! The reference ball and frame coordinates to latitude, longitude, and
//! height, deterministically.
//!
//! The frame's surface tiles (`matter-format.md` section 10) take a ball:
//! `radius_xy` and `radius_z` are both [`R`]. Frame z is the pole and frame
//! x the prime meridian. On a ball the normal is the direction from the
//! center, so a point's latitude is the angle of its direction above the
//! equator, `asin(z / r)`, its longitude `atan2(y, x)`, and its height
//! `r - R`. `gx_core::detmath` has neither an inverse tangent nor an
//! inverse sine, so both are written out here from `+`, `-`, `*`, `/`, and
//! `sqrt` ([`atan2`], [`asin`]); latitude is computed as
//! `atan2(z, sqrt(x^2 + y^2))`, which is the same angle without a division
//! by `r` near the center.

use core::f64::consts::{FRAC_PI_2, PI};

/// Radius of the reference ball, meters: the heights of the source data
/// are given above it.
pub const R: f64 = 1_737_400.0;

/// The lowest height the module's surface reaches, meters: every height it
/// reads is clamped to at least this (`crate::surface::Surface`), and the
/// surface tiles declare it as `height_floor`. The data's lowest sample is
/// at -9,127.5 m; Catmull-Rom interpolation undershoots a sample by at
/// most an eighth of the largest step between neighbors, and the margin
/// of 1,872.5 m covers a step of over 14 km between two samples.
pub const H_MIN: f64 = -11_000.0;

/// The highest height the module's surface reaches, meters (the data's
/// highest sample is below 11 km; the same reasoning as [`H_MIN`]).
pub const H_MAX: f64 = 13_000.0;

/// Below this radius every point is solid.
pub const R_SOLID: f64 = R + H_MIN;

/// Above this radius every point is vacuum.
pub const R_VACUUM: f64 = R + H_MAX;

/// `atan2(y, x)` in radians, `-pi` to `pi`, from `+`, `-`, `*`, `/`, and
/// `sqrt`; 0 for the origin.
pub fn atan2(y: f64, x: f64) -> f64 {
    let (ax, ay) = (x.abs(), y.abs());
    if ax == 0.0 && ay == 0.0 {
        return 0.0;
    }
    let a = if ay <= ax {
        atan_unit(ay / ax)
    } else {
        FRAC_PI_2 - atan_unit(ax / ay)
    };
    let a = if x < 0.0 { PI - a } else { a };
    if y < 0.0 {
        -a
    } else {
        a
    }
}

/// `asin(s)` in radians for `s` in `-1` to `1` (clamped), from [`atan2`].
pub fn asin(s: f64) -> f64 {
    let s = s.clamp(-1.0, 1.0);
    atan2(s, (1.0 - s * s).sqrt())
}

/// `atan(t)` for `t` from 0 to 1.
///
/// Two half-angle steps, `atan(t) = 2 atan(t / (1 + sqrt(1 + t^2)))`, bring
/// the argument below `tan(pi/16)` (about 0.199). There the Taylor series
/// to the `t^27` term is exact to below a part in `10^17`.
fn atan_unit(t: f64) -> f64 {
    let t = t / (1.0 + (1.0 + t * t).sqrt());
    let t = t / (1.0 + (1.0 + t * t).sqrt());
    let t2 = t * t;
    // Horner over the coefficients (-1)^k / (2k + 1), k = 13 down to 0.
    let mut s = 0.0f64;
    for k in (0..14u32).rev() {
        let c = 1.0 / f64::from(2 * k + 1);
        let c = if k % 2 == 1 { -c } else { c };
        s = c + t2 * s;
    }
    4.0 * (t * s)
}

/// Latitude and longitude (radians) of the direction of `p` (frame
/// coordinates, any length).
pub fn lat_lon(p: [f64; 3]) -> (f64, f64) {
    let q = (p[0] * p[0] + p[1] * p[1]).sqrt();
    (atan2(p[2], q), atan2(p[1], p[0]))
}

/// The frame point at latitude `lat`, longitude `lon` (radians), and
/// height `h` (meters). Native helper for tests and the command line: it
/// uses the platform's `sin` and `cos` and is not on the module's output
/// path.
#[cfg(not(target_arch = "wasm32"))]
pub fn frame_point(lat: f64, lon: f64, h: f64) -> [f64; 3] {
    let r = R + h;
    [
        r * lat.cos() * lon.cos(),
        r * lat.cos() * lon.sin(),
        r * lat.sin(),
    ]
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn inverse_tangent_and_sine_match_the_platform() {
        for i in -200..=200 {
            let y = f64::from(i) * 0.037;
            for x in [-3.0, -1.0, -0.01, 0.0, 0.01, 0.5, 2.0] {
                assert!((atan2(y, x) - y.atan2(x)).abs() < 1e-15, "{y} {x}");
            }
            let s = f64::from(i) / 200.0;
            assert!((asin(s) - s.asin()).abs() < 1e-14, "{s}");
        }
    }

    #[test]
    fn latitude_and_longitude_invert_frame_point() {
        for &(lat, lon) in &[(0.1, 0.2), (-1.2, 3.0), (1.5, -2.9), (0.0, 0.0)] {
            let (a, o) = lat_lon(frame_point(lat, lon, 100.0));
            assert!((a - lat).abs() < 1e-12 && (o - lon).abs() < 1e-12);
        }
    }
}
