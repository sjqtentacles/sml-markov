(* markov.sml

   Implementation of `MARKOV` as a functor over a `sml-prng` RANDOM generator,
   plus a default `Markov` instantiated with SplitMix64.

   Distribution propagation and matrix powers are computed through the vendored
   `Matrix` (a row distribution is a 1 x n matrix, P^n is repeated `Matrix.mul`).
   Sampling threads the generator `state` and selects the next state by
   inverse-CDF over the current row, so the same seed yields the same
   trajectory on every run and compiler. *)

functor MarkovFn (R : RANDOM) :> MARKOV where type rng = R.state =
struct
  type rng = R.state

  exception Markov of string

  (* tolerance for row-sum validation and convergence *)
  val tol = 1E~9

  type chain =
    { n     : int
    , rows  : real list list
    , rowsV : real vector vector   (* fast row/entry access for sampling *)
    , m     : Matrix.t }

  fun fromMatrix rows =
    let
      val n = List.length rows
      val () = if n = 0 then raise Markov "empty transition matrix" else ()
      val () =
        List.app
          (fn r =>
             if List.length r <> n
             then raise Markov "transition matrix must be square"
             else ())
          rows
      val () =
        List.app
          (fn r =>
             let val s = List.foldl (op +) 0.0 r
             in
               if Real.abs (s - 1.0) > 1E~6
               then raise Markov "each row must sum to 1"
               else if List.exists (fn x => x < ~tol) r
               then raise Markov "transition probabilities must be >= 0"
               else ()
             end)
          rows
    in
      { n = n
      , rows = rows
      , rowsV = Vector.fromList (List.map Vector.fromList rows)
      , m = Matrix.fromRows rows }
    end

  fun size (c : chain) = #n c
  fun matrix (c : chain) = #rows c

  (* dist (length n) · P, via Matrix *)
  fun step (c : chain) dist =
    let
      val () = if List.length dist <> #n c
               then raise Markov "distribution length mismatch" else ()
      val d = Matrix.fromRows [dist]
      val p = Matrix.mul (d, #m c)
    in
      List.hd (Matrix.toRows p)
    end

  (* P^k as a Matrix.t (k >= 0) *)
  fun powMat (c : chain) k =
    let
      val n = #n c
      fun loop (0, acc) = acc
        | loop (i, acc) = loop (i - 1, Matrix.mul (acc, #m c))
    in
      if k < 0 then raise Markov "negative power"
      else loop (k, Matrix.identity n)
    end

  fun powerMatrix c k = Matrix.toRows (powMat c k)

  fun nStep c k dist =
    let
      val () = if List.length dist <> #n c
               then raise Markov "distribution length mismatch" else ()
      val d = Matrix.fromRows [dist]
      val p = Matrix.mul (d, powMat c k)
    in
      List.hd (Matrix.toRows p)
    end

  (* stationary distribution by power iteration from the uniform start *)
  fun stationary (c : chain) =
    let
      val n = #n c
      val start = List.tabulate (n, fn _ => 1.0 / real n)
      fun maxDiff (a, b) =
        List.foldl Real.max 0.0
          (ListPair.map (fn (x, y) => Real.abs (x - y)) (a, b))
      fun normalise d =
        let val s = List.foldl (op +) 0.0 d
        in List.map (fn x => x / s) d end
      fun iterate (0, d) = raise Markov "power iteration did not converge"
        | iterate (k, d) =
            let val d' = normalise (step c d)
            in if maxDiff (d, d') <= tol then d' else iterate (k - 1, d') end
    in
      iterate (100000, start)
    end

  (* sample the next state from row `i` by inverse-CDF over a uniform draw *)
  fun sampleNext (c : chain) i s =
    let
      val n = #n c
      val () = if i < 0 orelse i >= n
               then raise Markov "state index out of range" else ()
      val row = Vector.sub (#rowsV c, i)
      val (u, s') = R.real01 s
      (* walk the cumulative distribution; clamp to the last state *)
      fun pick (j, acc) =
        if j >= n - 1 then n - 1
        else
          let val acc' = acc + Vector.sub (row, j)
          in if u < acc' then j else pick (j + 1, acc') end
    in
      (pick (0, 0.0), s')
    end

  fun samplePath c { start, steps } s =
    let
      val () = if start < 0 orelse start >= #n c
               then raise Markov "start state out of range" else ()
      fun loop (0, cur, s, acc) = (List.rev (cur :: acc), s)
        | loop (k, cur, s, acc) =
            let val (nxt, s') = sampleNext c cur s
            in loop (k - 1, nxt, s', cur :: acc) end
    in
      if steps < 0 then raise Markov "negative step count"
      else loop (steps, start, s, [])
    end

  fun histogram n states =
    let
      val counts = Array.array (n, 0)
      val () =
        List.app
          (fn i =>
             if i >= 0 andalso i < n
             then Array.update (counts, i, Array.sub (counts, i) + 1)
             else raise Markov "state out of range in histogram")
          states
    in
      Array.foldr (op ::) [] counts
    end

  fun empirical n states =
    let
      val len = List.length states
      val counts = histogram n states
    in
      if len = 0 then List.map (fn _ => 0.0) counts
      else List.map (fn c => real c / real len) counts
    end
end

structure Markov = MarkovFn (SplitMix64)
