#![allow(unused)]
use core::num;

use ark_ff::{AdditiveGroup, Field, One, UniformRand, Zero};
use ark_poly::{
    DenseMVPolynomial, DenseMultilinearExtension, MultilinearExtension, Polynomial,
    SparseMultilinearExtension,
    multivariate::{SparsePolynomial, SparseTerm, Term},
};
use ark_std::rand::Rng;
use ch4::{fq::Fq, get_g_i_poly, multilinear_lagrange_interpolation};
use std::{fmt::Display, vec};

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

    const NV: usize = 3;

    let evaluations = (0..(1 << NV))
        .map(|_| Fq::from(rng.gen_range(0..10)))
        .collect::<Vec<_>>();

    let example_poly = DenseMultilinearExtension::from_evaluations_vec(NV, evaluations.clone());

    println!("Example polynomial (dense representation):");
    println!("{}", DisplayDME(example_poly.clone()));

    println!("Sum over all inputs: {}", evaluations.iter().sum::<Fq>());

    let sparse_poly = multilinear_lagrange_interpolation(example_poly);
    println!("Example polynomial: {:?}", sparse_poly);

    let g_1 = get_g_i_poly(sparse_poly.clone(), &vec![]);
    println!("This is g_1 polynomial: {:?}", g_1);
    println!(
        "We can check that: H = g_1(0) + g_1(1) = {:?} + {:?} = {:?}",
        g_1.partial_evaluation(&vec![(0, Fq::from(0))]),
        g_1.partial_evaluation(&vec![(0, Fq::from(1))]),
        g_1.partial_evaluation(&vec![(0, Fq::from(0))])
            + g_1.partial_evaluation(&vec![(0, Fq::from(1))])
    );

    let mut rs = vec![];

    println!("Starting the protocol rounds");

    for i in 1..NV + 1 {
        let g_i = get_g_i_poly(sparse_poly.clone(), &rs);
        println!("This is g_{} polynomial: {:?}", i, g_i);

        let g_i_1 = g_i.partial_evaluation(&vec![(i - 1, Fq::zero())])
            + g_i.partial_evaluation(&vec![(i - 1, Fq::one())]);

        println!("Calculating g_{i}(0) + g_{i}(1) = {:?}", g_i_1);

        let r_i = Fq::rand(&mut rng);
        println!("The {} random is: {}", i, r_i);
        rs.push(r_i);

        let rs_points = rs.iter().cloned().enumerate().collect();
        let g_i_r = g_i.partial_evaluation(&rs_points);
        println!("This is g_{i}(r_{i}) = {:?}", g_i_r);
    }

    let g_v = sparse_poly.evaluate(&rs);
    println!("Check if g_v(r_v) = g_{NV}(0) + g_{NV}(1) = {:?}", g_v);
}
