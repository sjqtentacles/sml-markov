# sml-markov

[![CI](https://github.com/sjqtentacles/sml-markov/actions/workflows/ci.yml/badge.svg)](https://github.com/sjqtentacles/sml-markov/actions/workflows/ci.yml)

Discrete-time Markov chains in pure Standard ML — n-step distributions and
matrix powers, the stationary distribution by direct elimination, and **seeded,
reproducible** trajectory sampling. Built on
[`sml-prng`](https://github.com/sjqtentacles/sml-prng) for deterministic
inverse-CDF sampling and [`sml-matrix`](https://github.com/sjqtentacles/sml-matrix)
for the dense linear algebra. No FFI, no external dependencies, and
**deterministic**, byte-identically under both [MLton](http://mlton.org/) and
[Poly/ML](https://www.polyml.org/).

## Status

- 63 assertions, green on MLton and Poly/ML.
- Basis-library + vendored `sml-prng` and `sml-matrix` only; deterministic
  across compilers.
- Sampling is **pure and seedable**: the generator state is threaded through
  every step, so the same seed yields the same trajectory on every run,
  machine, and compiler.
- Vendors `sml-prng` and `sml-matrix` (Layout B), so the repo builds
  standalone.

## Install

With [`smlpkg`](https://github.com/diku-dk/smlpkg):

```
smlpkg add github.com/sjqtentacles/sml-markov
smlpkg sync
```

Include the MLB from your own (it pulls in the vendored `sml-prng` and
`sml-matrix`):

```
local
  $(SML_LIB)/basis/basis.mlb
  lib/github.com/sjqtentacles/sml-markov/... (via smlpkg)
in
  ...
end
```

This brings `structure Markov` (and the vendored generators and `Matrix`) into
scope.

## Quick start

```sml
(* a row-stochastic transition matrix; each row sums to 1 *)
val p = Markov.fromMatrix [[0.9, 0.1], [0.5, 0.5]]

(* distribution dynamics *)
val d1 = Markov.step p [1.0, 0.0]            (* [0.9, 0.1]   *)
val d2 = Markov.nStep p 2 [1.0, 0.0]         (* [0.86, 0.14] *)
val pn = Markov.powerMatrix p 2              (* [[0.86,0.14],[0.70,0.30]] *)

(* stationary distribution: pi . P = pi *)
val pi = Markov.stationary p                 (* [5/6, 1/6] ~ [0.8333, 0.1667] *)

(* seeded, pure sampling (thread the generator state) *)
val (next, s1) = Markov.sampleNext p 0 (SplitMix64.seed 0w42)
val (path, s2) = Markov.samplePath p { start = 0, steps = 1000 } s1
val freq = Markov.empirical 2 path           (* visit frequencies *)
```

## API (`signature MARKOV`)

```sml
type rng       (* the generator state, e.g. SplitMix64.state *)
type chain
exception Markov of string

(* construction *)
val fromMatrix  : real list list -> chain    (* square, row-stochastic *)
val size        : chain -> int
val matrix      : chain -> real list list

(* distribution dynamics *)
val step        : chain -> real list -> real list           (* dist . P  *)
val nStep       : chain -> int -> real list -> real list     (* dist . P^n *)
val powerMatrix : chain -> int -> real list list             (* P^n        *)

(* stationary distribution (GTH elimination) *)
val stationary  : chain -> real list

(* seeded trajectory sampling (thread the generator state) *)
val sampleNext  : chain -> int -> rng -> int * rng
val samplePath  : chain -> { start : int, steps : int } -> rng -> int list * rng
val histogram   : int -> int list -> int list
val empirical   : int -> int list -> real list
```

The library is a functor `MarkovFn (R : RANDOM) :> MARKOV where type rng = R.state`
over a [`sml-prng`](https://github.com/sjqtentacles/sml-prng) generator. The
default `structure Markov = MarkovFn (SplitMix64)`, so its `rng` is
`SplitMix64.state`; instantiate `MarkovFn` yourself to sample with
`Xoshiro256ss` or `Pcg32` instead.

### Conventions

- A `chain` is built from a **square, row-stochastic** matrix: each row sums to
  1 (within `1e-6`) and entries are non-negative; otherwise `fromMatrix` raises
  `Markov`. An entry in `[-1e-9, 0)` counts as a rounding error and is stored
  as 0.
- Distributions are **row vectors**; `step`/`nStep` post-multiply by `P` and
  `Pⁿ` through the vendored `Matrix` (a distribution is a 1 x n matrix, `Pⁿ` is
  repeated `Matrix.mul`).
- `stationary` solves for the distribution directly (GTH elimination), so
  periodic and slowly mixing chains work too. It is unique exactly when the
  chain has a single closed class of states (every irreducible chain does);
  with several, the result is the long-run distribution from a uniform start.
- Sampling uses **inverse-CDF** over the current state's row with a uniform
  `R.real01` draw; `samplePath` returns `steps + 1` states (the start plus each
  transition). Same seed ⇒ identical trajectory.
- Real comparisons use an explicit epsilon; sampling-based checks use a wider
  tolerance (law of large numbers).

## Build & test

```
make test        # MLton
make test-poly   # Poly/ML
make all-tests   # both
make example     # build + run examples/demo.sml
make clean
```

Both compilers run the same strict-TDD suite, seeded with closed-form vectors:
the two-state chain `P = [[0.9,0.1],[0.5,0.5]]` with hand-computed
`P² = [[0.86,0.14],[0.70,0.30]]` and stationary `[5/6, 1/6]`; doubly-stochastic
2×2/3×3 and a cyclic chain whose stationary distribution is uniform; periodic, slowly
mixing and reducible chains;
inverse-CDF sampling on deterministic (absorbing / swap) rows; seed
reproducibility; and a 100 000-step seeded path whose empirical frequencies
approach `[5/6, 1/6]` within a loose tolerance.

## Example

`make example` propagates the weather chain, prints its stationary
distribution, and draws a seeded 10 000-step sample-path histogram (output is
byte-identical under MLton and Poly/ML):

```
=== sml-markov demo ===========================================

Two-state weather chain  (states: Sunny, Rainy)
  P = [ [0.9, 0.1]
        [0.5, 0.5] ]

n-step distribution from Sunny  (start = [1, 0])
     n      Sunny    Rainy
     0    1.00000  0.00000
     1    0.90000  0.10000
     2    0.86000  0.14000
     5    0.83504  0.16496
    10    0.83335  0.16665
    20    0.83333  0.16667

Stationary distribution  (pi . P = pi)
  Sunny = 0.833333   Rainy = 0.166667
  (closed form: [5/6, 1/6] = [0.833333, 0.166667])

Seeded sample path  (SplitMix64 seed 0x20260621, 10000 steps from Sunny)
   Sunny | ################################################## 8287  (0.8286)
   Rainy | ########## 1714  (0.1714)

===============================================================
```

The committed asset is [`assets/demo.txt`](assets/demo.txt).

### Poly/ML note

CI builds Poly/ML 5.9.1 from source rather than using the Ubuntu package
(Poly/ML 5.7.1), whose X86 code generator crashes (`asGenReg raised while
compiling`) on heavy real-arithmetic code. See `.github/workflows/ci.yml`.

## License

MIT — see [LICENSE](LICENSE).
