# Bitwise Reproducibility of Walk on Spheres Across C++ and Julia

**Author:** Mohammad Rubayet Islam, Department of Computer Science, Florida State University
**Advisor:** Prof. Michael Mascagni, Department of Computer Science, Florida State University
**Period:** September 2025 – August 2026 (undergraduate research)

## Abstract

This project asks whether a Monte Carlo PDE solver can give *bit-identical* results when it is ported from C++ to Julia. We port a reference C++ implementation of the Walk on Spheres (WoS) method to Julia. We control the algorithm, the random number generator (RNG) and the seed, and compare every output of a 128 × 128 solution grid by its exact bit pattern. Matching the RNG is necessary but not sufficient. The remaining divergence comes from a single helper, the Euclidean `length()` of a 2D vector. Of the pure-Julia formulations we tried, only `sqrt(muladd(re, re, im * im))` reproduces the C++ output exactly. The reason is that `muladd` uses the same fused multiply-add (FMA) instruction that the C++ compiler generates for `sqrt(norm(u))`. So reproducing C++ in Julia depends on the exact sequence of floating-point operations and how each is lowered to hardware instructions, not only on the mathematical formula.

## 1. Background

Walk on Spheres (Muller, 1956) estimates the solution of the Laplace equation Δu = 0 inside a domain. Starting from a point x, it repeatedly jumps to a random point on the largest circle centred at x that fits inside the domain. When the walk comes within ε of the boundary it stops, and the estimate is the average of the boundary values g at the stopping points. Sawhney and Crane (2020) brought the method into geometry processing. The C++ code in this repository is their short tutorial implementation of the naïve estimator (Equation 5 of the paper).

Monte Carlo codes are a hard case for cross-language reproducibility. Every random sample passes through a long chain of floating-point operations, and branches such as the stopping test `R > ε` can turn a one-bit difference into a different random path.

## 2. Research question

Can a Monte Carlo algorithm give bit-identical output in two programming languages when:

1. the same algorithm is used,
2. the same random number generator is used, and
3. the same seed is used?

If not, which operations break reproducibility, and how can they be fixed?

## 3. Method

**Problem setup (identical in both languages).**

- Domain: five line segments (`scene` in `main.cpp` and `main.jl`)
- Boundary condition: a 6 × 6 checkerboard, g(x) ∈ {0, 1}
- Evaluation points: a 128 × 128 grid on [0, 1)², for 16,384 outputs in total
- Walks per point: 128; maximum walk length: 16 steps; stopping tolerance: ε = 0.01
- All arithmetic in 32-bit floating point (`float` / `Float32`, `std::complex<float>` / `ComplexF32`)

**Controlling the RNG.** Julia does not use its own random number generator. Instead, `main.jl` calls the C functions in `randnum.cpp` through `ccall`. These functions use the same C library `rand()` and the same scaling as `random()` in `main.cpp`, so both programs draw the same random sequence.

**Controlling the seed.** Both programs must be seeded with the same value. The committed code seeds with `srand(time(NULL))`, and a fixed seed is already provided as the commented-out line `srand(123)` in both `main.cpp` and `randnum.cpp`. For the comparisons in this study, both programs use `srand(123)` (see Section 6).

**Bitwise output.** Each result is written as the hexadecimal bit pattern of the 32-bit float (for example `0x3F000000`): to `cppOut.csv` by C++ and to `juliaOut.csv` by Julia. Two runs are therefore reproducible only if their files are identical, character for character.

**Variants.** We tried several mathematically equivalent formulations of `length()` in Julia and compared each one's output against the C++ output.

## 4. Results

### 4.1 Matching the RNG is necessary but not sufficient

With the same RNG algorithm and the same seed, the random sequences in Julia and C++ match exactly. Without this, the outputs cannot agree at all. But even with matching random numbers, using Julia's standard ways of computing a vector's length leaves some output entries different from the C++ results. The remaining difference comes from floating-point arithmetic, not from randomness.

### 4.2 Only one formulation of `length()` reproduces C++

In C++, `length(u)` is `sqrt(norm(u))`, where `norm` of a `std::complex<float>` is `re*re + im*im`. We tested these Julia formulations:

| Julia `length()` implementation | Bit-identical to C++? |
|---|---|
| `sqrt(muladd(re, re, im * im))` | **Yes** (all 16,384 outputs match) |
| `sqrt(re * re + im * im)` | No |
| `sqrt(re^2 + im^2)` | No |
| `hypot(re, im)` | No |
| `abs(u)` (Julia's built-in, which uses `hypot`) | No |
| `norm([re, im])` | No |

The failing formulations fall into two groups:

- **`hypot`, `abs` and `norm`** rescale their inputs to avoid overflow and underflow (`hypot`-style range reduction). That changes the intermediate rounding. Julia's `abs` on a complex number is computed with `hypot`, so it fails for the same reason. Our earlier observation that `abs()` causes the divergence is one instance of this `length()` problem, not a separate cause.
- **`sqrt(re*re + im*im)` and `sqrt(re^2 + im^2)`** round the product `re*re` to `Float32` before adding `im*im`. The C++ binary does not (Section 4.3).

`main.jl` uses the one formulation that works.

### 4.3 Why `muladd` works: fused multiply-add

`muladd(a, b, c)` computes `a*b + c` and lets Julia use a single FMA instruction, which rounds once instead of twice. When compiling `re*re + im*im`, the C++ compiler is also allowed to contract it into `fma(re, re, im*im)`. On the test platform it does, so the C++ `length()` is effectively `sqrt(fma(re, re, im*im))`. Writing `sqrt(muladd(re, re, im * im))` in Julia asks for exactly the same operation with the same operands in the same order, so the two programs round identically.

This leads to three conclusions:

- The specific sequence of floating-point operations, not just the mathematical formula, determines whether results are reproducible.
- `muladd` is the key: it lowers to the same FMA instruction, with the same rounding, that the C++ compiler emits for this expression.
- Reproducing C++ floating-point results in Julia means paying attention to how each operation is lowered to hardware instructions, including choices the compiler makes on its own, such as FMA contraction.

### 4.4 Divergences are discrete, not gradual

Each walk adds g(x) ∈ {0, 1} to a running sum, and the estimate is that sum divided by 128. Any difference between two runs is therefore an exact multiple of 1/128 = 0.0078125. A one-ULP difference in the distance `R` does not slowly drift the answer. It can move a walk's final position across a checkerboard edge, so that walk's boundary value flips between 0 and 1. A small arithmetic difference can also change the outcome of the stopping test `R > ε`, so the walk takes a different number of steps. Then the two programs consume the shared random sequence differently from that point on, and their results can diverge for every later grid point.

## 5. Tested environment

- **OS:** macOS (the RNG helper is built as a macOS dynamic library, `librandnum.dylib`)
- **C++ compiler:** clang++ (Apple), `-std=c++17 -O3`, as given in the header of `main.cpp`
- **Julia:** with the `CSV` package installed (`main.jl` loads it)

Because FMA contraction is a compiler and hardware decision, the result in Section 4.3 is specific to this platform. On a target where the C++ compiler does not emit an FMA for `re*re + im*im` (for example, some default x86-64 builds), the formulation that matches C++ may be different (Section 7).

## 6. How to reproduce (macOS)

1. **Set a fixed seed in both programs.** In `main.cpp` (inside `main`) and in `randnum.cpp` (inside `init_random`), comment out `srand(time(NULL));` and uncomment `srand(123);`. With the default time-based seed, the two programs start from different random sequences and cannot be compared.

2. **Build and run the C++ reference.** This writes `cppOut.csv`.
   ```bash
   c++ -std=c++17 -O3 main.cpp -o wos
   ./wos
   ```

3. **Build the RNG helper that Julia calls.**
   ```bash
   clang++ -dynamiclib randnum.cpp -o librandnum.dylib
   ```

4. **Run the Julia port from the same directory.** This writes `juliaOut.csv`.
   ```bash
   julia -e 'using Pkg; Pkg.add("CSV")'   # first time only
   julia main.jl
   ```

5. **Compare the outputs bit for bit.**
   ```bash
   cmp cppOut.csv juliaOut.csv && echo "bit-identical"
   ```
   To count how many of the 16,384 entries differ:
   ```bash
   python3 -c "a=[l.split(',') for l in open('cppOut.csv').read().split()]; b=[l.split(',') for l in open('juliaOut.csv').read().split()]; print(sum(x!=y for r,s in zip(a,b) for x,y in zip(r,s)), 'differing entries')"
   ```

6. **Try another formulation.** To test a different `length()`, replace the `return` line of `length` in `main.jl` with one of the formulations from Section 4.2, then repeat steps 4–5.

## 7. Limitations and future work

- **Other platforms.** The Julia–C++ comparison was run on one platform. A next step is to repeat it on x86-64 Linux and with different compiler flags (for example `-ffp-contract=off`, or `-march` with and without FMA), to test whether the formulation that matches C++ changes with the compiler's FMA decision.
- **`sin`/`cos`.** These match on the test platform, but Julia uses its own `Float32` implementations while C++ calls the platform math library (`libm`), so they could differ elsewhere.
- **The shared RNG.** The RNG is shared by calling C from Julia. A pure-Julia reimplementation of the C library's `rand()` would remove that dependency, but the `rand()` algorithm itself differs between C libraries (glibc vs. macOS libc).
- **Broader relevance.** For cross-language or cross-platform reproducibility, the order of floating-point operations and the compiler's freedom to fuse them must be pinned down. The same issue affects reduced-precision and parallel workloads such as large language model inference, which is the direction this research is heading.

## 8. Repository contents

| File | Description |
|---|---|
| `main.cpp` | Original C++ implementation (Sawhney & Crane), with hexadecimal output added for bitwise comparison |
| `main.jl` | Julia port of WoS using the reproducible `length()` formulation |
| `randnum.cpp` | C++ helper called from Julia to reproduce the exact C `rand()` behaviour |

## References

- M. E. Muller. "Some Continuous Monte Carlo Methods for the Dirichlet Problem." *Annals of Mathematical Statistics*, 27(3), 1956.
- R. Sawhney and K. Crane. "Monte Carlo Geometry Processing: A Grid-Free Approach to PDE-Based Methods on Volumetric Domains." *ACM Transactions on Graphics (SIGGRAPH)*, 39(4), 2020. Project page: https://www.cs.cmu.edu/~kmcrane/Projects/MonteCarloGeometryProcessing/

## Disclaimer

The original C++ implementation belongs to the authors of the Monte Carlo Geometry Processing project and is included here for research and experimentation purposes.
