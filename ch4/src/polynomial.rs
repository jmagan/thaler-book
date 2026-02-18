use std::{
    cmp::max,
    ops::{Add, Deref, DerefMut, Mul, Sub},
    vec,
};

use ark_ff::Field;
use ark_poly::{
    DenseMVPolynomial,
    multivariate::{SparsePolynomial, SparseTerm, Term},
};

#[derive(Clone)]
pub struct ExtSparsePolynomial<F: Field>(pub SparsePolynomial<F, SparseTerm>);

impl<F: Field> ExtSparsePolynomial<F> {
    pub fn from_coefficients_vec(
        num_vars: usize,
        terms: Vec<(F, SparseTerm)>,
    ) -> ExtSparsePolynomial<F> {
        ExtSparsePolynomial(SparsePolynomial::from_coefficients_vec(num_vars, terms))
    }
}

impl<F: Field> From<F> for ExtSparsePolynomial<F> {
    fn from(elem: F) -> Self {
        ExtSparsePolynomial::from_coefficients_vec(0, vec![(elem, SparseTerm::new(vec![]))])
    }
}

impl<F: Field> From<SparsePolynomial<F, SparseTerm>> for ExtSparsePolynomial<F> {
    fn from(poly: SparsePolynomial<F, SparseTerm>) -> Self {
        ExtSparsePolynomial(poly)
    }
}

impl<F: Field> From<ExtSparsePolynomial<F>> for SparsePolynomial<F, SparseTerm> {
    fn from(ext_poly: ExtSparsePolynomial<F>) -> Self {
        ext_poly.0
    }
}

impl<F: Field> Deref for ExtSparsePolynomial<F> {
    type Target = SparsePolynomial<F, SparseTerm>;

    fn deref(&self) -> &Self::Target {
        &self.0
    }
}

impl<F: Field> DerefMut for ExtSparsePolynomial<F> {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.0
    }
}

impl<F: Field> Add for ExtSparsePolynomial<F> {
    type Output = Self;

    fn add(self, rhs: Self) -> Self::Output {
        ExtSparsePolynomial(self.0 + rhs.0)
    }
}

impl<'a, 'b, F: Field> Add<&'b ExtSparsePolynomial<F>> for &'a ExtSparsePolynomial<F> {
    type Output = ExtSparsePolynomial<F>;

    fn add(self, rhs: &'b ExtSparsePolynomial<F>) -> Self::Output {
        ExtSparsePolynomial(&self.0 + &rhs.0)
    }
}

impl<'a, 'b, F: Field> Sub<&'b ExtSparsePolynomial<F>> for &'a ExtSparsePolynomial<F> {
    type Output = ExtSparsePolynomial<F>;

    fn sub(self, rhs: &'b ExtSparsePolynomial<F>) -> Self::Output {
        ExtSparsePolynomial(&self.0 - &rhs.0)
    }
}

impl<F: Field> Mul<&ExtSparsePolynomial<F>> for &ExtSparsePolynomial<F> {
    type Output = ExtSparsePolynomial<F>;

    fn mul(self, rhs: &ExtSparsePolynomial<F>) -> Self::Output {
        let lhs = &self.0;
        let rhs = &rhs.0;

        let num_vars = max(lhs.num_vars, rhs.num_vars);

        let mut result = SparsePolynomial::from_coefficients_vec(num_vars, vec![]);

        for l_term in &lhs.terms {
            // let m = SparsePolynomial::from_coefficients_vec(0, SparseTerm::new(vec![]));
            for r_term in &rhs.terms {
                let new_coeff = l_term.0 * r_term.0;
                let new_term = SparseTerm::new(
                    [l_term.1.iter().as_slice(), r_term.1.iter().as_slice()].concat(),
                );
                result +=
                    &SparsePolynomial::from_coefficients_vec(num_vars, vec![(new_coeff, new_term)]);
            }
        }

        ExtSparsePolynomial(result)
    }
}

impl<F: Field> Mul for ExtSparsePolynomial<F> {
    type Output = ExtSparsePolynomial<F>;

    fn mul(self, rhs: Self) -> Self::Output {
        &self * &rhs
    }
}
