use ark_ff::{Fp64, MontBackend};

#[derive(ark_ff::MontConfig)]
#[modulus = "19"]
#[generator = "2"]
pub struct FqConfig;
pub type Fq = Fp64<MontBackend<FqConfig, 1>>;
