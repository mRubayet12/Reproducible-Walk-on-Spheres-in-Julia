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
  - the exact `length()` computation behavior from C++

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

## Using the C++ `length()` Function in Julia

When Julia calls the C++ `length()` function through `randnum.cpp`, the outputs become reproducible and match the original C++ implementation.

This suggests that:

- floating point implementation details matter significantly
- mathematically equivalent computations may not be bitwise identical across languages
- reproducibility in Monte Carlo methods depends on more than RNG synchronization

---

# Important Notes

This project is not entirely reproducible using pure Julia alone.

To obtain matching outputs with the original C++ implementation:

1. The same RNG implementation must be used
2. The same seed must be used
3. The C++ `length()` function must be used inside Julia

Without matching the floating point behavior of `length()`, some output values diverge.

---

# Disclaimer

The original C++ implementation belongs to the respective authors of the Monte Carlo Geometry Processing project and is included here for research and experimentation purposes.