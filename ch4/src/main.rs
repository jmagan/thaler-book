#![allow(unused)]
use core::num;

use ark_bls12_381::fq::Fq;
use ark_poly::{
    DenseMVPolynomial, DenseMultilinearExtension, MultilinearExtension, Polynomial,
    SparseMultilinearExtension,
    multivariate::{SparsePolynomial, SparseTerm, Term},
};
use ark_std::rand::Rng;
use ch4::multilinear_lagrange_interpolation;
use std::fmt::Display;

struct DisplayDME(DenseMultilinearExtension<Fq>);

impl Display for DisplayDME {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let num_vars = self.0.num_vars();

        for i in 0..(1 << num_vars) {
            let eval = self.0.evaluations[i];
            let var_assignment = (0..num_vars)
                .map(|j| if (i & (1 << j)) != 0 { 1 } else { 0 })
                .collect::<Vec<_>>();

            writeln!(f, "f({:?}) = {}", var_assignment, eval)?;
        }
        Ok(())
    }
}

fn main() {
    println!("Hello SumCheck!");
    println!("Let's go step by step through a SumCheck protocol example.");

    let mut rng = ark_std::test_rng();

    const NV: usize = 2;

    let evaluations = (0..(1 << NV))
        .map(|_| Fq::from(rng.gen_range(0..10)))
        .collect::<Vec<_>>();

    let example_poly = DenseMultilinearExtension::from_evaluations_vec(NV, evaluations.clone());

    println!("Example polynomial (dense representation):");
    println!("{}", DisplayDME(example_poly));

    println!("Sum over all inputs: {}", evaluations.iter().sum::<Fq>());

    println!("{:?}", evaluations.iter().enumerate().collect::<Vec<_>>());

    let sparse_poly = SparseMultilinearExtension::from_evaluations(
        NV,
        &evaluations
            .clone()
            .into_iter()
            .enumerate()
            .collect::<Vec<_>>(),
    );

    println!(
        "Example polynomial (sparse representation): {:?}",
        sparse_poly
    );

    println!("The first round the prover will send the univariate polynomial g1");

    multilinear_lagrange_interpolation::<Fq>(sparse_poly.to_dense_multilinear_extension());
}
