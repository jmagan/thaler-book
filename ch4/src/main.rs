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
    println!("╔══════════════════════════════════════╗");
    println!("║       SumCheck Protocol Demo         ║");
    println!("╚══════════════════════════════════════╝");
    println!();

    let mut rng = ark_std::test_rng();

    const NV: usize = 4;

    // Helper: evaluate a constant ExtSparsePolynomial as a scalar
    let zero_pt = vec![Fq::zero(); NV];

    let evaluations = (0..(1 << NV))
        .map(|_| Fq::from(rng.gen_range(0..10)))
        .collect::<Vec<_>>();

    let example_poly = DenseMultilinearExtension::from_evaluations_vec(NV, evaluations.clone());
    let h: Fq = evaluations.iter().cloned().sum();

    println!("━━━ Input polynomial f : {{0,1}}^{NV} → F ━━━");
    println!("{}", DisplayDME(example_poly.clone()));
    println!("Claimed sum  H = Σ_{{b∈{{0,1}}^{NV}}} f(b) = {h}");
    println!();

    let sparse_poly = multilinear_lagrange_interpolation(example_poly);
    println!("Multilinear extension (sparse):");
    println!("  f̃(x) = {:?}", sparse_poly);
    println!();

    // Sanity-check g_1 before the interactive rounds
    let g_1 = get_g_i_poly(sparse_poly.clone(), &vec![]);
    let g1_0 = g_1
        .partial_evaluation(&vec![(0, Fq::zero())])
        .evaluate(&zero_pt);
    let g1_1 = g_1
        .partial_evaluation(&vec![(0, Fq::one())])
        .evaluate(&zero_pt);
    println!(
        "Pre-check  g_1(0) + g_1(1) = {g1_0} + {g1_1} = {} (== H? {})",
        g1_0 + g1_1,
        if g1_0 + g1_1 == h { "✓" } else { "✗" }
    );
    println!();

    // ── Interactive rounds ────────────────────────────────────────────────────
    println!("━━━ Interactive rounds ━━━");
    let mut rs: Vec<Fq> = Vec::with_capacity(NV);
    let mut claim = h;

    for i in 1..=NV {
        println!();
        println!("  ┌─ Round {i}/{NV} ──────────────────────────────");

        let g_i = get_g_i_poly(sparse_poly.clone(), &rs);
        println!("  │  g_{i}(z)         = {:?}", g_i);
        println!("  │  Current claim    = {claim}");

        let gi0 = g_i
            .partial_evaluation(&vec![(i - 1, Fq::zero())])
            .evaluate(&zero_pt);
        let gi1 = g_i
            .partial_evaluation(&vec![(i - 1, Fq::one())])
            .evaluate(&zero_pt);
        let round_sum = gi0 + gi1;
        let check = if round_sum == claim {
            "✓ OK"
        } else {
            "✗ FAIL"
        };
        println!("  │  g_{i}(0) + g_{i}(1) = {gi0} + {gi1} = {round_sum}  [{check}]");

        let r_i = Fq::rand(&mut rng);
        println!("  │  Verifier sends   r_{i} = {r_i}");
        rs.push(r_i);

        let rs_points: Vec<(usize, Fq)> = rs.iter().cloned().enumerate().collect();
        claim = g_i.partial_evaluation(&rs_points).evaluate(&zero_pt);
        println!("  │  New claim        g_{i}(r_1,…,r_{i}) = {claim}");
        println!("  └────────────────────────────────────────");
    }

    // ── Final verifier check ──────────────────────────────────────────────────
    println!();
    println!("━━━ Final verifier check ━━━");
    let direct = sparse_poly.evaluate(&rs);
    println!("  Oracle query  f̃(r_1,…,r_{NV}) = {direct}");
    println!("  Last claim                    = {claim}");
    let verdict = if direct == claim {
        "✓  ACCEPT"
    } else {
        "✗  REJECT"
    };
    println!("  Verifier decision: {verdict}");
    println!();
}
