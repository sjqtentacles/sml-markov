(* markov.sig

   Discrete-time Markov chains in pure Standard ML, parameterised over a
   `sml-prng` generator so that trajectory sampling is seedable, pure, and
   byte-identical under MLton and Poly/ML.

   A chain is built from a row-stochastic transition matrix (each row sums to
   1). Distribution propagation and matrix powers go through the vendored dense
   linear algebra (`sml-matrix`); the stationary distribution is found by a
   direct elimination; trajectories are sampled by inverse-CDF lookup with a generator
   state threaded through every step. *)

signature MARKOV =
sig
  (* The generator state type (e.g. `SplitMix64.state`). *)
  type rng

  (* An immutable n-state chain. *)
  type chain

  exception Markov of string   (* malformed transition matrix / bad state *)

  (* --- construction --- *)

  (* Build a chain from a square, row-stochastic matrix (n x n, each row sums
     to 1 within tolerance, entries >= 0). Raises `Markov` otherwise. An entry
     in [-1e-9, 0), i.e. a rounding error, is stored as 0. *)
  val fromMatrix : real list list -> chain
  (* Number of states. *)
  val size       : chain -> int
  (* The transition matrix as rows. *)
  val matrix     : chain -> real list list

  (* --- distribution dynamics --- *)

  (* One step of a row distribution: dist' = dist · P. *)
  val step        : chain -> real list -> real list
  (* n steps: dist · Pⁿ (n >= 0; n = 0 is the identity). *)
  val nStep       : chain -> int -> real list -> real list
  (* The n-step transition matrix Pⁿ as rows. *)
  val powerMatrix : chain -> int -> real list list

  (* --- stationary distribution --- *)

  (* The stationary distribution π (π · P = π, Σπ = 1), solved directly, so
     periodic and slowly mixing chains are fine. It is unique exactly when the
     chain has a single closed class of states. With several, the result is the
     long-run distribution from a uniform start: each class weighted by the
     probability of ending in it. *)
  val stationary  : chain -> real list

  (* --- seeded trajectory sampling (thread the generator state) --- *)

  (* Sample the next state from the current state's row via inverse-CDF.
     Raises `Markov` if the state index is out of range. *)
  val sampleNext  : chain -> int -> rng -> int * rng
  (* Sample a trajectory of `steps` transitions starting at `start`; returns
     the visited states (length steps + 1, including the start) and the
     successor generator state. *)
  val samplePath  : chain -> { start : int, steps : int } -> rng -> int list * rng
  (* Per-state visit counts of a state list over an n-state space.
     Raises `Markov` if n < 0 or a state is out of range. *)
  val histogram   : int -> int list -> int list
  (* Empirical distribution (visit frequencies) of a state list. *)
  val empirical   : int -> int list -> real list
end
