(* support.sml -- shared helpers for the sml-markov tests.

   Probabilities are floating point, so comparisons go through an explicit
   epsilon (`approx`) rather than string or structural equality: `Real.toString`
   differs between MLton and Poly/ML. Closed-form stationary/n-step values use
   the tight `eps`; sampling-based law-of-large-numbers checks use a wider
   tolerance inline. The default `Markov` is `MarkovFn (SplitMix64)`. *)

structure Support =
struct
  val eps = 1E~9

  fun approx (a, b) = Real.abs (a - b) <= eps
  fun approxTol tol (a, b) = Real.abs (a - b) <= tol

  fun checkApprox name (expected, actual) =
    Harness.check name (approx (expected, actual))
  fun checkApproxTol tol name (expected, actual) =
    Harness.check name (approxTol tol (expected, actual))

  (* compare two real lists elementwise within a tolerance *)
  fun listApproxTol tol (xs, ys) =
    List.length xs = List.length ys andalso
    List.all (fn (a, b) => Real.abs (a - b) <= tol) (ListPair.zip (xs, ys))

  fun checkListApprox name (expected, actual) =
    Harness.check name (listApproxTol eps (expected, actual))
  fun checkListApproxTol tol name (expected, actual) =
    Harness.check name (listApproxTol tol (expected, actual))

  val seeded = SplitMix64.seed
end
