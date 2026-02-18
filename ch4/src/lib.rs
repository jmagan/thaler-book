use std::vec;

use ark_ff::{Field, Zero};
use ark_poly::{
    DenseMultilinearExtension, MultilinearExtension,
    multivariate::{SparsePolynomial, SparseTerm, Term},
};

use crate::polynomial::ExtSparsePolynomial;

pub mod fq;
mod polynomial;

pub fn multilinear_lagrange_interpolation<F: Field>(
    mle: DenseMultilinearExtension<F>,
) -> ExtSparsePolynomial<F> {
    let num_vars = mle.num_vars();

    let mut result = ExtSparsePolynomial(SparsePolynomial::zero());

    for w in 0..(1 << num_vars) {
        let eval = ExtSparsePolynomial::from(mle.evaluations[w]); // f(w)

        let mut chi_w = ExtSparsePolynomial::from(F::ONE);

        for j in 0..num_vars {
            let w_j = ExtSparsePolynomial::from(F::from(((w >> j) & 1) as u64));
            let x_j = ExtSparsePolynomial::from_coefficients_vec(
                num_vars,
                vec![(F::ONE, SparseTerm::new(vec![(j, 1)]))],
            );

            let one = ExtSparsePolynomial::from(F::ONE);

            chi_w = chi_w * (&w_j * &x_j + (&one - &w_j) * (&one - &x_j));
        }

        result = result + eval * chi_w
    }

    println!("{}", 1 << mle.num_vars());
    result
}

pub fn get_g_i_poly<F: Field>(poly: ExtSparsePolynomial<F>, rs: &Vec<F>) -> ExtSparsePolynomial<F> {
    let j = rs.len();

    let rs: Vec<(usize, F)> = rs.iter().cloned().enumerate().collect();

    let eval = if rs.len() > 0 {
        poly.partial_evaluation(&rs)
    } else {
        poly
    };
    let num_vars = eval.num_vars;
    let mut result = eval;
    for j in j + 1..num_vars {
        let mut new_result = ExtSparsePolynomial(SparsePolynomial::zero());
        for x_j in [0, 1] {
            new_result = new_result + result.partial_evaluation(&vec![(j, F::from(x_j))]);
        }
        result = new_result
    }

    result
}
#[cfg(test)]
mod tests {
    use super::*;
    use ark_bls12_381::Fq;
    use ark_poly::Polynomial;

    #[test]
    fn test_multilinear_lagrange_interpolation() {
        println!("\n=== Testing Multilinear Lagrange Interpolation ===\n");

        // Create a simple polynomial: f(x_0, x_1) = x_0 + x_1
        // Evaluations at boolean hypercube:
        // f(0,0) = 0
        // f(1,0) = 1
        // f(0,1) = 1
        // f(1,1) = 2
        let evaluations = vec![
            Fq::from(0), // f(0,0)
            Fq::from(1), // f(1,0)
            Fq::from(1), // f(0,1)
            Fq::from(2), // f(1,1)
        ];

        let mle = DenseMultilinearExtension::from_evaluations_vec(2, evaluations.clone());

        println!("Input MLE evaluations:");
        println!("  f(0,0) = {}", evaluations[0]);
        println!("  f(1,0) = {}", evaluations[1]);
        println!("  f(0,1) = {}", evaluations[2]);
        println!("  f(1,1) = {}", evaluations[3]);

        // Convert to sparse polynomial representation
        let sparse_poly = multilinear_lagrange_interpolation(mle.clone());

        println!("\nResult sparse polynomial:");
        println!("  {:?}", sparse_poly);
        println!("  Number of terms: {}", sparse_poly.terms.len());

        println!("\n  Terms breakdown:");
        for (i, (coeff, term)) in sparse_poly.terms.iter().enumerate() {
            println!("    Term {}: {} * {:?}", i + 1, coeff, term);
        }

        // Verify the polynomial evaluates correctly at the boolean hypercube
        println!("\n  Verifying evaluations:");
        for i in 0..4 {
            let x_0 = Fq::from((i & 1) as u64);
            let x_1 = Fq::from(((i >> 1) & 1) as u64);
            let point = vec![x_0, x_1];

            let mle_eval = mle.evaluate(&point);
            let sparse_eval = sparse_poly.evaluate(&point);

            println!(
                "    f({},{}) = {} (MLE) vs {} (Sparse)",
                x_0, x_1, mle_eval, sparse_eval
            );
            assert_eq!(
                mle_eval, sparse_eval,
                "Evaluations should match at ({}, {})",
                x_0, x_1
            );
        }

        // Test at a non-boolean point
        let test_point = vec![Fq::from(3), Fq::from(5)];
        let mle_eval = mle.evaluate(&test_point);
        let sparse_eval = sparse_poly.evaluate(&test_point);

        println!("\n  Testing at non-boolean point (3, 5):");
        println!("    MLE evaluation: {}", mle_eval);
        println!("    Sparse evaluation: {}", sparse_eval);
        println!("    Expected (3 + 5): {}", Fq::from(8));

        assert_eq!(
            mle_eval, sparse_eval,
            "Evaluations should match at non-boolean points"
        );
        assert_eq!(sparse_eval, Fq::from(8), "Should equal 3 + 5 = 8");

        println!("\n=== Test Passed! ===\n");
    }

    #[test]
    fn test_multilinear_lagrange_interpolation_complex() {
        println!("\n=== Testing Multilinear Lagrange Interpolation (Complex) ===\n");

        // Create a more complex polynomial: f(x_0, x_1) = 2 + 3*x_0 + 5*x_1
        // Evaluations at boolean hypercube:
        // f(0,0) = 2
        // f(1,0) = 2 + 3 = 5
        // f(0,1) = 2 + 5 = 7
        // f(1,1) = 2 + 3 + 5 = 10
        let evaluations = vec![
            Fq::from(2),  // f(0,0)
            Fq::from(5),  // f(1,0)
            Fq::from(7),  // f(0,1)
            Fq::from(10), // f(1,1)
        ];

        let mle = DenseMultilinearExtension::from_evaluations_vec(2, evaluations.clone());

        println!("Input MLE for f(x_0, x_1) = 2 + 3*x_0 + 5*x_1:");
        println!("  f(0,0) = {}", evaluations[0]);
        println!("  f(1,0) = {}", evaluations[1]);
        println!("  f(0,1) = {}", evaluations[2]);
        println!("  f(1,1) = {}", evaluations[3]);

        // Convert to sparse polynomial representation
        let sparse_poly = multilinear_lagrange_interpolation(mle.clone());

        println!("\nResult sparse polynomial:");
        println!("  Number of terms: {}", sparse_poly.terms.len());

        println!("\n  Terms breakdown:");
        for (i, (coeff, term)) in sparse_poly.terms.iter().enumerate() {
            println!("    Term {}: {} * {:?}", i + 1, coeff, term);
        }

        // Verify at boolean points
        println!("\n  Verifying at boolean hypercube:");
        for i in 0..4 {
            let x_0 = Fq::from((i & 1) as u64);
            let x_1 = Fq::from(((i >> 1) & 1) as u64);
            let point = vec![x_0, x_1];

            let mle_eval = mle.evaluate(&point);
            let sparse_eval = sparse_poly.evaluate(&point);

            println!(
                "    f({},{}) = {} (MLE) vs {} (Sparse)",
                x_0, x_1, mle_eval, sparse_eval
            );
            assert_eq!(mle_eval, sparse_eval);
        }

        // Test at point (2, 3): should be 2 + 3*2 + 5*3 = 2 + 6 + 15 = 23
        let test_point = vec![Fq::from(2), Fq::from(3)];
        let result = sparse_poly.evaluate(&test_point);
        let expected = Fq::from(2) + Fq::from(3) * Fq::from(2) + Fq::from(5) * Fq::from(3);

        println!("\n  Testing at point (2, 3):");
        println!("    Result: {}", result);
        println!("    Expected (2 + 3*2 + 5*3): {}", expected);

        assert_eq!(result, expected);

        println!("\n=== Test Passed! ===\n");
    }
}
