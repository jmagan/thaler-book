use std::{
    cmp::max,
    fmt::Debug,
    ops::{Add, Deref, DerefMut, Mul, Sub},
    vec,
};

use ark_ff::{Field, Zero};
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

    pub fn partial_evaluation(&self, points: &Vec<(usize, F)>) -> ExtSparsePolynomial<F> {
        let mut result = self.clone();
        for point in points {
            let mut new_poly = ExtSparsePolynomial(SparsePolynomial::zero());

            for (coeff, terms) in &result.0.terms {
                let mut new_coeff = coeff.clone();
                let mut new_terms = vec![];

                for (var, p) in terms.iter() {
                    if point.0 == *var {
                        new_coeff = new_coeff * point.1.pow([*p as u64])
                    } else {
                        new_terms.push((*var, *p));
                    }
                }
                new_poly = new_poly
                    + ExtSparsePolynomial::from_coefficients_vec(
                        self.num_vars,
                        vec![(new_coeff, SparseTerm::new(new_terms))],
                    );
            }
            result = new_poly
        }

        result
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

impl<F: Field> Debug for ExtSparsePolynomial<F> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        if self.terms.len() == 0 {
            write!(f, "0")?;
        }

        for (i, (coeff, term)) in self
            .0
            .terms
            .iter()
            .filter(|(c, _)| !c.is_zero())
            .enumerate()
        {
            if i != 0 {
                write!(f, " + ")?;
            };
            if term.is_constant() {
                if *coeff != F::ZERO {
                    write!(f, "{:?}", coeff)?;
                } else {
                    write!(f, "0")?;
                }
            } else {
                write!(f, "{:?}{:?}", coeff, term)?;
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use crate::fq::Fq;
    use ark_poly::{
        DenseMultilinearExtension,
        multivariate::{SparsePolynomial, SparseTerm},
    };
    use ark_std::rand::Rng;

    use crate::multilinear_lagrange_interpolation;

    use super::*;

    #[test]
    fn test_multilinear_polynomial_multiplication() {
        println!("\n=== Testing Multilinear Polynomial Multiplication ===\n");

        // Create polynomial 1: f(x_0, x_1) = x_0
        // This is represented by the term x_0 with coefficient 1
        let poly1 = ExtSparsePolynomial(SparsePolynomial::from_coefficients_vec(
            2,
            vec![
                (Fq::from(1), SparseTerm::new(vec![(0, 1)])), // 1 * x_0
            ],
        ));

        println!("Polynomial 1: f(x_0, x_1) = x_0");
        println!("  Terms: {:?}", poly1.0);

        // Create polynomial 2: g(x_0, x_1) = x_1
        // This is represented by the term x_1 with coefficient 1
        let poly2 = ExtSparsePolynomial(SparsePolynomial::from_coefficients_vec(
            2,
            vec![
                (Fq::from(1), SparseTerm::new(vec![(1, 1)])), // 1 * x_1
            ],
        ));

        println!("\nPolynomial 2: g(x_0, x_1) = x_1");
        println!("  Terms: {:?}", poly2.0);

        // Multiply: h(x_0, x_1) = f * g = x_0 * x_1
        let result = poly1 * poly2;

        println!("\nResult: h(x_0, x_1) = x_0 * x_1");
        println!("  Terms: {:?}", result.0);
        println!("  Number of terms: {}", result.0.terms.len());

        // Verify the result has the expected term
        assert_eq!(result.0.terms.len(), 1);
        let (coeff, term) = &result.0.terms[0];
        println!("\n  Coefficient: {}", coeff);
        println!("  Term debug: {:?}", term);

        assert_eq!(*coeff, Fq::from(1));

        println!("\n=== Test Passed! ===\n");
    }

    #[test]
    fn test_complex_multilinear_polynomial_multiplication() {
        println!("\n=== Testing Complex Multilinear Polynomial Multiplication ===\n");

        // Create polynomial 1: f(x_0, x_1) = 2 + 3*x_0 + 5*x_1 + 7*x_0*x_1
        let poly1 = ExtSparsePolynomial(SparsePolynomial::from_coefficients_vec(
            2,
            vec![
                (Fq::from(2), SparseTerm::new(vec![])),       // 2 (constant)
                (Fq::from(3), SparseTerm::new(vec![(0, 1)])), // 3*x_0
                (Fq::from(5), SparseTerm::new(vec![(1, 1)])), // 5*x_1
                (Fq::from(7), SparseTerm::new(vec![(0, 1), (1, 1)])), // 7*x_0*x_1
            ],
        ));

        println!("Polynomial 1: f(x_0, x_1) = 2 + 3*x_0 + 5*x_1 + 7*x_0*x_1");
        println!("  Terms: {:?}", poly1.0);

        // Create polynomial 2: g(x_0, x_1) = 1 + 2*x_1
        let poly2 = ExtSparsePolynomial(SparsePolynomial::from_coefficients_vec(
            2,
            vec![
                (Fq::from(1), SparseTerm::new(vec![])),       // 1 (constant)
                (Fq::from(2), SparseTerm::new(vec![(1, 1)])), // 2*x_1
            ],
        ));

        println!("\nPolynomial 2: g(x_0, x_1) = 1 + 2*x_1");
        println!("  Terms: {:?}", poly2.0);

        // Multiply: h(x_0, x_1) = f * g
        // = (2 + 3*x_0 + 5*x_1 + 7*x_0*x_1) * (1 + 2*x_1)
        // = 2 + 4*x_1 + 3*x_0 + 6*x_0*x_1 + 5*x_1 + 10*x_1^2 + 7*x_0*x_1 + 14*x_0*x_1^2
        // But since it's multilinear, x_1^2 = x_1, so:
        // = 2 + 3*x_0 + (4 + 5 + 10)*x_1 + (6 + 7)*x_0*x_1 + 14*x_0*x_1^2
        // Note: The actual multiplication might not simplify multilinear terms automatically
        let result = poly1 * poly2;

        println!("\nResult: h(x_0, x_1) = f * g");
        println!("  Terms: {:?}", result.0);
        println!("  Number of terms: {}", result.0.terms.len());

        println!("\n  Detailed breakdown:");
        for (i, (coeff, term)) in result.0.terms.iter().enumerate() {
            println!(
                "    Term {}: coefficient = {}, term = {:?}",
                i + 1,
                coeff,
                term
            );
        }

        // The SparsePolynomial automatically combines like terms
        println!("\n  Expected terms after combining like terms:");
        println!("    2*1 = 2                    (constant)");
        println!("    2*2*x_1 + 5*x_1*1 = 9*x_1  (x_1 terms combined: 4 + 5)");
        println!("    3*x_0*1 = 3*x_0            (x_0 term)");
        println!("    5*x_1*2*x_1 = 10*x_1^2     (x_1^2, non-multilinear)");
        println!("    3*x_0*2*x_1 + 7*x_0*x_1*1 = 13*x_0*x_1  (x_0*x_1 combined: 6 + 7)");
        println!("    7*x_0*x_1*2*x_1 = 14*x_0*x_1^2  (x_0*x_1^2, non-multilinear)");

        // Verify the combined terms
        assert_eq!(
            result.0.terms.len(),
            6,
            "Should have 6 terms after combining like terms"
        );

        // Verify specific coefficients
        let coeffs: Vec<_> = result.0.terms.iter().map(|(c, _)| *c).collect();
        assert!(coeffs.contains(&Fq::from(2)), "Should have constant term 2");
        assert!(
            coeffs.contains(&Fq::from(9)),
            "Should have x_1 coefficient 9"
        );
        assert!(
            coeffs.contains(&Fq::from(3)),
            "Should have x_0 coefficient 3"
        );
        assert!(
            coeffs.contains(&Fq::from(13)),
            "Should have x_0*x_1 coefficient 13"
        );

        println!("\n=== Test Passed! ===\n");
    }

    #[test]
    fn test_debug() {
        let poly = ExtSparsePolynomial::from_coefficients_vec(
            3,
            vec![
                (Fq::from(2), SparseTerm::new(vec![(0, 3), (1, 1), (2, 0)])),
                (Fq::from(10), SparseTerm::new(vec![(2, 2)])),
                (Fq::from(3), SparseTerm::new(vec![])),
            ],
        );

        println!("{:?}", poly);
    }

    #[test]
    fn test_partial_evaluation() {
        let mut rng = ark_std::test_rng();

        const NV: usize = 3;

        let evaluations = (0..(1 << NV))
            .map(|_| Fq::from(rng.gen_range(0..10)))
            .collect::<Vec<_>>();

        let example_poly = DenseMultilinearExtension::from_evaluations_vec(NV, evaluations.clone());
        let sparse_poly = multilinear_lagrange_interpolation(example_poly);

        println!("{:?}", sparse_poly);

        let points = vec![(0, Fq::from(2)), (1, Fq::from(3))];
        let partial_eval = sparse_poly.partial_evaluation(&points);

        println!("Partial evaluation:");
        println!("{:?}", partial_eval);
    }
}
