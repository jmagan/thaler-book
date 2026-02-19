# Thaler Book — ZK Learning

Rust implementations of the protocols and constructions from
[*Proofs, Arguments, and Zero-Knowledge*](https://people.cs.georgetown.edu/jthaler/ProofsArgsAndZK.html)
by Justin Thaler.

---

## Workspace layout

```
thaler/
├── Cargo.toml        # workspace manifest
└── ch4/              # Chapter 4 — The Sum-Check Protocol
    └── src/
        ├── main.rs          # interactive demo
        ├── lib.rs           # public API (interpolation + g_i helper)
        ├── fq.rs            # finite field Fq = F_19
        └── polynomial.rs    # ExtSparsePolynomial + arithmetic
```

---

## Chapter 4 — Sum-Check Protocol

### What it does

Given a multilinear polynomial $\tilde{f} : \mathbb{F}^n \to \mathbb{F}$, the
**Sum-Check protocol** lets a prover convince a verifier that

$$H = \sum_{b \in \{0,1\}^n} \tilde{f}(b)$$

in $O(n)$ verifier work (instead of $O(2^n)$).

### Protocol sketch

| Step | Who | Action |
|------|-----|--------|
| 0 | Prover | Sends claimed sum $H$ |
| Round $i$ | Prover | Sends univariate $g_i(z) = \sum_{b_{i+1},\ldots,b_n \in \{0,1\}} \tilde{f}(r_1,\ldots,r_{i-1},z,b_{i+1},\ldots,b_n)$ |
| Round $i$ | Verifier | Checks $g_i(0) + g_i(1) =$ previous claim; sends random $r_i \in \mathbb{F}$ |
| Final | Verifier | Queries oracle: checks $g_n(r_n) = \tilde{f}(r_1,\ldots,r_n)$ |

### Key source files

| File | Responsibility |
|------|---------------|
| [ch4/src/fq.rs](ch4/src/fq.rs) | Field `Fq = F_19` (64-bit Montgomery form) |
| [ch4/src/polynomial.rs](ch4/src/polynomial.rs) | `ExtSparsePolynomial<F>` — sparse multivariate polynomial with `partial_evaluation` |
| [ch4/src/lib.rs](ch4/src/lib.rs) | `multilinear_lagrange_interpolation` and `get_g_i_poly` |
| [ch4/src/main.rs](ch4/src/main.rs) | End-to-end protocol demo with round-by-round output |

---

## Running

```bash
# Run the Sum-Check demo
cargo run

# Run all tests
cargo test

# Run a specific test
cargo test test_partial_evaluation
```

### Example output

```
╔══════════════════════════════════════╗
║       SumCheck Protocol Demo         ║
╚══════════════════════════════════════╝

━━━ Input polynomial f : {0,1}^4 → F ━━━
...
Pre-check  g_1(0) + g_1(1) = ... (== H? ✓)

━━━ Interactive rounds ━━━

  ┌─ Round 1/4 ──────────────────────────────
  │  g_1(z)         = ...
  │  g_1(0) + g_1(1) = ...  [✓ OK]
  │  Verifier sends   r_1 = ...
  │  New claim        g_1(r_1,…,r_1) = ...
  └────────────────────────────────────────
  ...

━━━ Final verifier check ━━━
  Oracle query  f̃(r_1,…,r_4) = ...
  Verifier decision: ✓  ACCEPT
```

---

## Dependencies

| Crate | Version | Purpose |
|-------|---------|---------|
| [`ark-ff`](https://docs.rs/ark-ff) | 0.5 | Finite field arithmetic |
| [`ark-poly`](https://docs.rs/ark-poly) | 0.5 | Multilinear / multivariate polynomials |
| [`ark-bls12-381`](https://docs.rs/ark-bls12-381) | 0.5 | BLS12-381 curve (field types in tests) |
| [`ark-std`](https://docs.rs/ark-std) | 0.5 | RNG utilities |

---

## References

- Thaler, J. *Proofs, Arguments, and Zero-Knowledge* (v2024).
  <https://people.cs.georgetown.edu/jthaler/ProofsArgsAndZK.html>
- arkworks ecosystem: <https://arkworks.rs>
