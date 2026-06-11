# Reproducibility Study of Walk on Spheres (WoS) in Julia

This repository contains an investigation into the reproducibility of the Walk on Spheres (WoS) Monte Carlo method implementation across C++ and Julia.

The original C++ implementation is taken from the research project:

- Keenan Crane — *Monte Carlo Geometry Processing*  
  https://www.cs.cmu.edu/~kmcrane/Projects/MonteCarloGeometryProcessing/

Specifically, the provided C++ code is a quick and dirty implementation of the naïve estimator for solving the 2D Laplace equation using the Walk on Spheres algorithm.

## Repository Contents

- `main.cpp`  
  Original C++ implementation from the research project.

- `main.jl`  
  Julia implementation of the WoS algorithm with attempts at reproducibility.

- `randnum.cpp`  
  C++ helper file used by Julia to reproduce:
  - the exact random number generator behavior

---

# Goal

The goal of this project is to investigate whether a Monte Carlo algorithm can produce reproducible results across programming languages when:

1. The same algorithm is used
2. The same random number generator is used
3. The same seed is used

---

# Key Findings

## Random Number Generator Reproducibility

Using the same RNG algorithm and the same seed is necessary for reproducibility.

When Julia uses the exact same RNG behavior as the C++ implementation, the generated random sequences match.

However, matching RNG behavior alone is not sufficient for full reproducibility.

---

## Floating Point Differences

The primary source of divergence comes from floating point computations.

In particular, Julia's implementation of `abs(parameter)` computation produces slightly different floating point values compared to C++.

These tiny numerical differences accumulate over Monte Carlo iterations and eventually produce different outputs in some entries.

---

## Reproducing `length()` in Pure Julia

All attempted Julia implementations of the `length()` function fail to produce bit-identical results with the C++ original, **except** for the following expression:

```julia
sqrt(muladd(re, re, im * im))
```

This formulation matches the floating-point behavior of C++'s `length()` exactly, making it the only known pure-Julia approach that achieves full reproducibility without calling into C++.

All other alternatives — including `sqrt(re^2 + im^2)`, `hypot(re, im)`, `sqrt(re*re + im*im)`, and `norm([re, im])` — produce values that diverge from the C++ output due to differences in floating-point evaluation order, intermediate rounding, or the use of `hypot`-style range reduction.

This suggests that:

- the specific sequence of floating-point operations, not just the mathematical formula, determines reproducibility
- `muladd` is critical here because it maps to a fused multiply-add (FMA) instruction that matches the rounding behavior of the C++ compiler's codegen for this expression
- reproducing C++ floating-point arithmetic in Julia requires careful attention to how each operation is lowered to hardware instructions

---

# Important Notes

This project achieves full reproducibility in pure Julia using:

```julia
sqrt(muladd(re, re, im * im))
```

as the `length()` implementation. All other pure-Julia alternatives fail to produce bit-identical results with the C++ original.

To obtain matching outputs with the original C++ implementation:

1. The same RNG implementation must be used
2. The same seed must be used
3. The `length()` function must be implemented as `sqrt(muladd(re, re, im * im))` in Julia,  

Without this approach, some output values will diverge.

---

# Disclaimer

The original C++ implementation belongs to the respective authors of the Monte Carlo Geometry Processing project and is included here for research and experimentation purposes.