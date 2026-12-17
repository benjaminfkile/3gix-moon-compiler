//! The interior below the surface: density from a published layered model
//! of the interior and temperature from a piecewise linear profile.
//!
//! # Density
//!
//! Constant density in five spherical shells, each holding radii from its
//! lower radius (inclusive) to its upper radius (exclusive), the last
//! continuing above the reference ball up to the surface wherever it is:
//!
//! | Shell | Radius | Density | Source |
//! |---|---|---|---|
//! | solid inner core | 0 to 240 km | 8,000 kg/m^3 | Weber, R. C., et al. (2011), Seismic detection of the lunar core, Science 331, 309 to 312 |
//! | fluid outer core | 240 to 330 km | 5,100 kg/m^3 | Weber et al. (2011) |
//! | partially molten layer | 330 to 480 km | 3,400 kg/m^3 | Weber et al. (2011) |
//! | mantle | 480 to 1,697.4 km | 3,380 kg/m^3 | the value that brings the whole to the measured mass (see below) |
//! | crust | from 1,697.4 km | 2,550 kg/m^3, 40 km thick | Wieczorek, M. A., et al. (2013), The crust of the Moon as seen by GRAIL, Science 339, 671 to 675 |
//!
//! Weber et al. give the core and the layer above it; the crust's density
//! and mean thickness are the GRAIL values. The mantle's density is not
//! taken from a model: it is the one value that makes the shells add up
//! to 7.346e22 kg over the reference ball, within the range of published
//! mantle models (3,300 to 3,400 kg/m^3). The cells add up to the frame
//! record's mass within 1 percent (`tests/moon.rs`).
//!
//! # Temperature
//!
//! Piecewise linear in depth `d = R - r` between the points of [`PROFILE`],
//! held at the end values beyond them; the surface value above the
//! reference ball:
//!
//! | Depth | Temperature |
//! |---|---|
//! | 0 km | 270.4 K, the surface's radiating temperature ([`SURFACE_TEMPERATURE`]) |
//! | 100 km | 900 K |
//! | 500 km | 1,300 K |
//! | 1,257.4 km (radius 480 km) | 1,650 K, near the solidus at the top of the partially molten layer |
//! | 1,407.4 km (radius 330 km) | 1,700 K, the core boundary |
//! | 1,737.4 km (the center) | 1,750 K |
//!
//! The values are rounded and lie within the ranges of published
//! present-day profiles (for example Gagnepain-Beyneix, J., et al. (2006),
//! Physics of the Earth and Planetary Interiors 159, 140 to 166, for the
//! mantle, and Weber et al. (2011) for the partial melt and the core);
//! those ranges are hundreds of kelvin wide.
//!
//! Only `+`, `-`, `*`, and `/` are used.

use crate::geodesy::R;

/// Radiating temperature of the whole surface, kelvin: one documented
/// constant (the system module's value for this body). A measured map is
/// not used.
pub const SURFACE_TEMPERATURE: f64 = 270.4;

/// The density shells: upper radius in meters (the last has none) and
/// density in kilograms per cubic meter, innermost first.
pub const SHELLS: [(f64, f64); 5] = [
    (240_000.0, 8000.0),
    (330_000.0, 5100.0),
    (480_000.0, 3400.0),
    (R - 40_000.0, 3380.0),
    (f64::INFINITY, 2550.0),
];

/// The temperature profile: depth in meters and temperature in kelvin, by
/// increasing depth.
pub const PROFILE: [(f64, f64); 6] = [
    (0.0, SURFACE_TEMPERATURE),
    (100_000.0, 900.0),
    (500_000.0, 1300.0),
    (R - 480_000.0, 1650.0),
    (R - 330_000.0, 1700.0),
    (R, 1750.0),
];

/// Density at radius `r` (meters), kilograms per cubic meter.
pub fn density(r: f64) -> f64 {
    for &(top, rho) in &SHELLS {
        if r < top {
            return rho;
        }
    }
    SHELLS[SHELLS.len() - 1].1
}

/// Temperature at radius `r` (meters), kelvin.
pub fn temperature(r: f64) -> f64 {
    let d = R - r;
    if d <= PROFILE[0].0 {
        return PROFILE[0].1;
    }
    for w in PROFILE.windows(2) {
        let ((d0, t0), (d1, t1)) = (w[0], w[1]);
        if d < d1 {
            return t0 + (t1 - t0) * ((d - d0) / (d1 - d0));
        }
    }
    PROFILE[PROFILE.len() - 1].1
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The shells over the reference ball hold 7.346e22 kg to a part in a
    /// thousand.
    #[test]
    fn shells_add_up_to_the_mass() {
        let ball = |r: f64| 4.0 / 3.0 * core::f64::consts::PI * r * r * r;
        let mut lo = 0.0;
        let mut m = 0.0;
        for &(top, rho) in &SHELLS {
            let hi = top.min(R);
            m += rho * (ball(hi) - ball(lo));
            lo = hi;
        }
        assert!((m / 7.346e22 - 1.0).abs() < 1e-3, "{m}");
    }

    #[test]
    fn profile_is_continuous_and_rising() {
        assert_eq!(temperature(R), SURFACE_TEMPERATURE);
        assert_eq!(temperature(R + 5000.0), SURFACE_TEMPERATURE);
        assert_eq!(temperature(0.0), 1750.0);
        let mut last = 0.0;
        for i in 0..=1000 {
            let t = temperature(R * f64::from(1000 - i) / 1000.0 + 1.0);
            assert!(t >= last);
            last = t;
        }
        assert_eq!(density(0.0), 8000.0);
        assert_eq!(density(R), 2550.0);
        assert_eq!(density(1_000_000.0), 3380.0);
    }
}
