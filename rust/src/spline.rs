use crate::{Error, Result};

/// A cubic spline: nodes, values and second derivatives.
#[derive(Default)]
pub struct Spline {
    pub x: Vec<f64>,
    pub y: Vec<f64>,
    pub y2: Vec<f64>,
}

impl Spline {
    /// Interpolates at `x`. Like xraylib, allows 1e-7 beyond the last node.
    pub fn at(&self, x: f64) -> Result<f64> {
        let (Some(&first), Some(&last)) = (self.x.first(), self.x.last()) else {
            return Err(Error::ZOutOfRange);
        };
        if x - last > 1e-7 || x < first {
            return Err(Error::Extrapolation);
        }
        // Bisection step for step as in xraylib. The nodes of curium's photoelectric table are
        // not quite in order, so another search could pick another interval.
        let (mut lo, mut hi) = (0, self.x.len() - 1);
        while hi - lo > 1 {
            let middle = (lo + hi + 2) / 2 - 1;
            if self.x[middle] > x {
                hi = middle;
            } else {
                lo = middle;
            }
        }
        let h = self.x[hi] - self.x[lo];
        if h == 0.0 {
            return Ok((self.y[lo] + self.y[hi]) / 2.0);
        }
        let a = (self.x[hi] - x) / h;
        let b = (x - self.x[lo]) / h;
        let curvature = (a * a * a - a) * self.y2[lo] + (b * b * b - b) * self.y2[hi];
        Ok(a * self.y[lo] + b * self.y[hi] + curvature * (h * h) / 6.0)
    }
}
