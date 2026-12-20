//! Convection and absorbed solar irradiance on a surface.
//!
//! The free convection power law follows W. H. McAdams, *Heat Transmission*, 3rd ed.
//! (1954), ch. 7. Geometry and fluid properties are folded into the user coefficient.
//! α is h at a 1 K difference, so the power acts on a dimensionless ratio. Solar
//! absorptance follows Duffie & Beckman, *Solar Engineering of Thermal Processes*,
//! 4th ed., ch. 4. Irradiance is already incident on the selected plane.
use crate::{Error, Result, curves::sorted_value, nonnegative, positive};
use serde::{Deserialize, Serialize};

/// Bound the work of checking a table and integrating its time segments.
pub const MAX_ROWS: usize = crate::MAX_AMPLITUDE_POINTS;

#[derive(Debug, Clone, Copy, Default, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum TemperatureBasis {
    #[default]
    Surface,
    Film,
}

impl TemperatureBasis {
    fn argument(self, surface: f64, sink: f64) -> (f64, f64) {
        match self {
            Self::Surface => (surface, 1.0),
            Self::Film => (0.5 * surface + 0.5 * sink, 0.5),
        }
    }
}

#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case", deny_unknown_fields)]
pub enum FilmLaw {
    /// The original scalar `film` stays on the load for file and journal compatibility.
    #[default]
    Constant,
    #[serde(rename = "mcadams")]
    McAdams {
        alpha: f64,
        exponent: f64,
    },
    Temperature {
        #[serde(default)]
        basis: TemperatureBasis,
        points: Vec<[f64; 2]>,
    },
    Time {
        points: Vec<[f64; 2]>,
    },
    /// Time-major rectangular grid of (seconds, kelvin, h).
    TimeTemperature {
        #[serde(default)]
        basis: TemperatureBasis,
        grid: Vec<[f64; 3]>,
    },
}

fn count(n: usize) -> Result<()> {
    if !(2..=MAX_ROWS).contains(&n) {
        return Err(Error::Invalid(format!("a heat load table needs 2 to {MAX_ROWS} rows")));
    }
    Ok(())
}

fn increasing(axis: &str, x: f64, previous: f64) -> Result<()> {
    nonnegative(axis, x)?;
    if x <= previous {
        return Err(Error::Invalid(format!("{axis} must increase strictly")));
    }
    Ok(())
}

fn check_curve(points: &[[f64; 2]], axis: &str, ordinate: &str) -> Result<()> {
    count(points.len())?;
    let mut previous = f64::NEG_INFINITY;
    for &[x, y] in points {
        increasing(axis, x, previous)?;
        nonnegative(ordinate, y)?;
        previous = x;
    }
    Ok(())
}

fn width(grid: &[[f64; 3]]) -> usize {
    grid.first().map_or(0, |row| grid.partition_point(|p| p[0] == row[0]))
}

/// Linear interpolation and its slope. Outside the table, hold the nearest endpoint.
fn interpolate<const N: usize>(rows: &[[f64; N]], x: f64, pair: impl Fn(&[f64; N]) -> (f64, f64)) -> (f64, f64) {
    let i = rows.partition_point(|p| pair(p).0 < x);
    let Some(b) = rows.get(i) else { return (rows.last().map_or(0., |r| pair(r).1), 0.) };
    let (xb, yb) = pair(b);
    let Some(a) = rows.get(i.wrapping_sub(1)) else { return (yb, 0.) };
    let (xa, ya) = pair(a);
    (ya + (x - xa) / (xb - xa) * (yb - ya), (yb - ya) / (xb - xa))
}

impl FilmLaw {
    pub fn constant(&self) -> bool {
        matches!(self, Self::Constant)
    }
    pub fn timed(&self) -> bool {
        matches!(self, Self::Time { .. } | Self::TimeTemperature { .. })
    }

    pub fn validate(&self, film: Option<f64>) -> Result<()> {
        if film.is_some() && !self.constant() {
            return Err(Error::Invalid("choose either a constant film coefficient or a variable law".into()));
        }
        match self {
            Self::Constant => {
                positive("film coefficient", film.ok_or_else(|| Error::Invalid("a constant film needs a coefficient".into()))?)?;
            }
            Self::McAdams { alpha, exponent } => {
                positive("McAdams alpha", *alpha)?;
                nonnegative("McAdams exponent", *exponent)?;
            }
            Self::Temperature { points, .. } => check_curve(points, "temperature", "film coefficient")?,
            Self::Time { points } => check_curve(points, "time", "film coefficient")?,
            Self::TimeTemperature { grid, .. } => {
                count(grid.len())?;
                let n = width(grid);
                if n < 2 || grid.len() <= n || !grid.len().is_multiple_of(n) {
                    return Err(Error::Invalid("h(T,t) needs at least two times, each with the same two or more temperatures".into()));
                }
                let mut last_time = f64::NEG_INFINITY;
                for slice in grid.chunks(n) {
                    let Some(&[time, _, _]) = slice.first() else { continue };
                    increasing("time", time, last_time)?;
                    last_time = time;
                    let mut last_temp = f64::NEG_INFINITY;
                    for (&[t, temp, h], first) in slice.iter().zip(grid) {
                        if t != time || temp != first[1] {
                            return Err(Error::Invalid("repeat the same sorted temperature grid at each time".into()));
                        }
                        increasing("temperature", temp, last_temp)?;
                        nonnegative("film coefficient", h)?;
                        last_temp = temp;
                    }
                }
            }
        }
        Ok(())
    }

    /// Outward heat flux and the slope used by the positive-definite heat solve.
    /// For a decreasing flux freeze h in the tangent only (Picard iteration).
    pub fn loss(&self, film: Option<f64>, surface: f64, sink: f64, time: f64) -> (f64, f64) {
        let delta = surface - sink;
        let (h, dh) = match self {
            Self::Constant => (film.unwrap_or_default(), 0.),
            Self::McAdams { alpha, exponent } => {
                let h = alpha * libm::pow(delta.abs(), *exponent);
                // At the zero-slope equilibrium use the secant over the 1 K reference
                // interval for the search direction only. The physical loss stays zero.
                return (h * delta, if delta == 0. { *alpha } else { (1. + exponent) * h });
            }
            Self::Time { points } => (sorted_value(points, time), 0.),
            Self::Temperature { points, basis } => {
                let (x, scale) = basis.argument(surface, sink);
                let (h, d) = interpolate(points, x, |&[t, h]| (t, h));
                (h, d * scale)
            }
            Self::TimeTemperature { grid, basis } => {
                let (x, scale) = basis.argument(surface, sink);
                let n = width(grid).max(1);
                let lookup = |i: usize| {
                    let from = (i / n) * n;
                    interpolate(grid.get(from..from.saturating_add(n)).unwrap_or_default(), x, |&[_, t, h]| (t, h))
                };
                let i = grid.partition_point(|p| p[0] < time);
                let (h, d) = match (grid.get(i.wrapping_sub(1)), grid.get(i)) {
                    (Some(a), Some(b)) => {
                        let f = (time - a[0]) / (b[0] - a[0]);
                        let (ha, da) = lookup(i - 1);
                        let (hb, db) = lookup(i);
                        (ha + f * (hb - ha), da + f * (db - da))
                    }
                    (_, Some(_)) => lookup(0),
                    _ => lookup(grid.len().saturating_sub(1)),
                };
                (h, d * scale)
            }
        };
        let slope = h + delta * dh;
        (h * delta, if slope > 0. { slope } else { h })
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case", deny_unknown_fields)]
pub enum SolarProfile {
    Constant { flux: f64 },
    Periodic { flux: f64, period: f64, start: f64, duration: f64 },
    Table { points: Vec<[f64; 2]> },
}

impl SolarProfile {
    pub fn validate(&self) -> Result<()> {
        match self {
            Self::Constant { flux } => {
                nonnegative("solar irradiance", *flux)?;
            }
            Self::Periodic { flux, period, start, duration } => {
                nonnegative("solar irradiance", *flux)?;
                positive("period", *period)?;
                positive("sunlight duration", *duration)?;
                nonnegative("sunlight start", *start)?;
                if start >= period || duration > period {
                    return Err(Error::Invalid("sunlight must start within the cycle and last at most one period".into()));
                }
            }
            Self::Table { points } => check_curve(points, "time", "irradiance")?,
        }
        Ok(())
    }
    pub fn value(&self, time: f64) -> f64 {
        match self {
            Self::Constant { flux } => *flux,
            Self::Table { points } => sorted_value(points, time),
            Self::Periodic { flux, period, start, duration } => {
                if (time - start).rem_euclid(*period) < *duration {
                    *flux
                } else {
                    0.
                }
            }
        }
    }
    /// Exact time average of the prescribed flux, including events inside a step.
    pub fn mean(&self, a: f64, b: f64) -> f64 {
        if b <= a {
            return self.value(a);
        }
        match self {
            Self::Constant { flux } => *flux,
            Self::Periodic { flux, period, start, duration } => {
                let dt = b - a;
                let phase = (a - start).rem_euclid(*period);
                let tail = dt % period;
                let on = (dt - tail) * (duration / period) + (duration - phase).max(0.).min(tail) + (tail - (period - phase)).max(0.).min(*duration);
                flux * (on / dt).clamp(0., 1.)
            }
            Self::Table { points } => {
                let (mut t, mut q) = (a, self.value(a));
                let mut mean = 0.;
                for &[x, y] in points.iter().skip(points.partition_point(|p| p[0] <= a)).take_while(|p| p[0] < b) {
                    mean += (0.5 * q + 0.5 * y) * ((x - t) / (b - a));
                    (t, q) = (x, y);
                }
                mean + (0.5 * q + 0.5 * self.value(b)) * ((b - t) / (b - a))
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Load;
    use serde_json::json;

    #[test]
    fn legacy_convection_and_input_checks() {
        let v = json!({"type":"convection","film":10.,"sink":300.,"set":"Wall"});
        let load: Load = serde_json::from_value(v.clone()).unwrap();
        load.validate().unwrap();
        assert_eq!(serde_json::to_value(load).unwrap(), v);
        let law = FilmLaw::McAdams { alpha: 2., exponent: 0.25 };
        assert_eq!(law.loss(None, 300., 300., 0.).0, 0.);
        assert_eq!(law.loss(None, 284., 300., 0.).0, -64.);
        assert!(law.validate(Some(2.)).is_err());
        assert!(FilmLaw::McAdams { alpha: 1., exponent: -1. }.validate(None).is_err());
        assert!(FilmLaw::Time { points: vec![[1., 10.], [1., 20.]] }.validate(None).is_err());
        assert!(FilmLaw::Temperature { basis: TemperatureBasis::Film, points: vec![[0., 1.], [2., -5.]] }.validate(None).is_err());
        assert!(SolarProfile::Periodic { flux: 10., period: 10., duration: 11., start: 0. }.validate().is_err());
        assert!(Load::SolarFlux { set: "Wall".into(), absorptivity: 1.1, profile: SolarProfile::Constant { flux: 1. } }.validate().is_err());
    }

    #[test]
    fn bilinear_grid_clamps_both_axes_and_has_a_consistent_slope() {
        let mut law =
            FilmLaw::TimeTemperature { basis: TemperatureBasis::Film, grid: vec![[0., 300., 1.], [0., 320., 3.], [10., 300., 3.], [10., 320., 7.]] };
        law.validate(None).unwrap();
        // Film temperature 310 K at t=5 gives h=3.5 and dh/dTs=0.075.
        let (q, slope) = law.loss(None, 320., 300., 5.);
        assert_eq!(q, 70.);
        assert!((slope - 5.).abs() < 1e-12);
        assert_eq!(law.loss(None, 400., 300., 20.).0, 700.);
        assert_eq!(law.loss(None, 280., 300., 0.).0, -20.);
        if let FilmLaw::TimeTemperature { grid, .. } = &mut law {
            grid.last_mut().unwrap()[1] = 321.;
        }
        assert!(law.validate(None).is_err());
    }

    #[test]
    fn sunlight_wraps_midnight_and_integrates_multiple_cycles() {
        let sun = SolarProfile::Periodic { flux: 800., period: 24., duration: 12., start: 18. };
        assert_eq!(sun.value(0.), 800.);
        assert_eq!(sun.value(6.), 0.);
        assert_eq!(sun.value(18.), 800.);
        assert_eq!(sun.mean(0., 48.), 400.);
        assert_eq!(sun.mean(16., 20.), 400.);
        assert_eq!(sun.mean(23., 26.), 800.);
        let table = SolarProfile::Table { points: vec![[1., 0.], [3., 800.], [4., 0.]] };
        assert!((table.mean(0., 6.) / 200. - 1.).abs() <= f64::EPSILON);
    }
}
