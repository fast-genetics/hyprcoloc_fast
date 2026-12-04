// SPDX-License-Identifier: GPL-3.0-or-later
// Part of hyprcoloc_fast (https://github.com/fast-genetics/hyprcoloc_fast). See LICENSE and THIRD_PARTY.md.
//! A matrix of doubles in R's and Eigen's layout: one column after the other.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Mat { pub r: usize, pub c: usize, pub d: Vec<f64> }
impl Mat {
    pub fn new(r: usize, c: usize, d: Vec<f64>) -> Mat { assert_eq!(d.len(), r * c); Mat { r, c, d } }
    pub fn zeros(r: usize, c: usize) -> Mat { Mat { r, c, d: vec![0.0; r * c] } }
    pub fn identity(n: usize) -> Mat { let mut m = Mat::zeros(n, n); for i in 0..n { m.d[i * n + i] = 1.0; } m }
    pub fn filled(r: usize, c: usize, v: f64) -> Mat { Mat { r, c, d: vec![v; r * c] } }
    #[inline(always)] pub fn at(&self, i: usize, j: usize) -> f64 { self.d[j * self.r + i] }
    #[inline(always)] pub fn set(&mut self, i: usize, j: usize, v: f64) { self.d[j * self.r + i] = v; }
    pub fn col(&self, j: usize) -> &[f64] { &self.d[j * self.r..(j + 1) * self.r] }
    /// The columns `cols` (from 0), in that order.
    pub fn cols(&self, cols: &[usize]) -> Mat { let mut d = Vec::with_capacity(self.r * cols.len()); for &j in cols { d.extend_from_slice(self.col(j)); } Mat { r: self.r, c: cols.len(), d } }
    /// The rows and columns `idx` of a square matrix.
    pub fn sub(&self, idx: &[usize]) -> Mat { let n = idx.len(); let mut m = Mat::zeros(n, n); for (b, &j) in idx.iter().enumerate() { for (a, &i) in idx.iter().enumerate() { m.d[b * n + a] = self.at(i, j); } } m }
    pub fn map(&self, f: impl Fn(f64) -> f64) -> Mat { Mat { r: self.r, c: self.c, d: self.d.iter().map(|&x| f(x)).collect() } }
    pub fn rstats(&self) -> fast_rstats::linalg::Matrix { fast_rstats::linalg::Matrix::new(self.r, self.c, self.d.clone()) }
}
