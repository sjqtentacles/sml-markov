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

  (* how far below 0 an entry may be and still count as a rounding error *)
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
               (* written so that a NaN entry fails it *)
               if not (Real.abs (s - 1.0) <= 1E~6)
               then raise Markov "each row must sum to 1"
               else if List.exists (fn x => x < ~tol) r
               then raise Markov "transition probabilities must be >= 0"
               else ()
             end)
          rows
      val rows = List.map (List.map (fn x => if x < 0.0 then 0.0 else x)) rows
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

  (* stationary distribution by GTH elimination (Grassmann, Taksar, Heyman)
     over each closed class. GTH never subtracts, so it stays accurate when the
     off-diagonal entries are tiny. *)
  fun stationary (c : chain) =
    let
      val n = #n c
      fun p (i, j) = Vector.sub (Vector.sub (#rowsV c, i), j)
      val states = List.tabulate (n, fn i => i)

      (* mark in `seen` everything reachable from i along `edge` *)
      fun visit edge seen i =
        if Array.sub (seen, i) then ()
        else
          ( Array.update (seen, i, true)
          ; List.app (fn j => if edge (i, j) then visit edge seen j else ())
              states )
      fun reach edge i =
        let val seen = Array.array (n, false)
        in visit edge seen i; seen end
      fun fwd (i, j) = p (i, j) > 0.0
      fun bwd (i, j) = p (j, i) > 0.0
      fun members set = List.filter (fn i => Array.sub (set, i)) states

      (* The root of the last tree in a depth-first sweep of the reversed graph
         lies in a closed class. *)
      val seen = Array.array (n, false)
      val root =
        List.foldl
          (fn (i, r) =>
             if Array.sub (seen, i) then r else (visit bwd seen i; i))
          0 states

      fun sum f js = List.foldl (fn (j, acc) => acc + f j) 0.0 js

      (* The stationary distribution of one closed class, as (state, value). *)
      fun solveClass class =
        let
          val idx = Vector.fromList class
          val m = Vector.length idx
          val a = Array.tabulate (m * m, fn k =>
                    p (Vector.sub (idx, k div m), Vector.sub (idx, k mod m)))
          fun get (i, j) = Array.sub (a, i * m + j)
          fun set (i, j, x) = Array.update (a, i * m + j, x)
          fun upto k f = List.app f (List.tabulate (k, fn i => i))
          fun sumTo k f = List.foldl (op +) 0.0 (List.tabulate (k, f))

          (* censor state k out of the chain on 0..k *)
          fun eliminate k =
            if k < 1 then ()
            else
              let val s = sumTo k (fn j => get (k, j))
              in
                upto k (fn i => set (i, k, get (i, k) / s));
                upto k (fn i => upto k (fn j =>
                  set (i, j, get (i, j) + get (i, k) * get (k, j))));
                eliminate (k - 1)
              end
          val () = eliminate (m - 1)

          val x = Array.array (m, 1.0)
          val () = upto (m - 1) (fn k' =>
            let
              val k = k' + 1
              val v = sumTo k (fn i => Array.sub (x, i) * get (i, k))
            in
              Array.update (x, k, v);
              (* rescale: the weights of a long biased walk span more than the
                 range of a real *)
              if v > 1E100
              then upto (k + 1) (fn i => Array.update (x, i, Array.sub (x, i) / v))
              else ()
            end)
          val total = Array.foldl (op +) 0.0 x
          val () = if Real.isFinite total then ()
                   else raise Markov "stationary distribution out of real range"
        in
          List.tabulate (m, fn k => (Vector.sub (idx, k), Array.sub (x, k) / total))
        end

      val out = Array.array (n, 0.0)
      fun place w class =
        List.app (fn (i, v) => Array.update (out, i, w * v)) (solveClass class)

      (* Several closed classes: weigh each by the probability of ending in it
         from a uniform start. Take the transient states out one at a time,
         handing the mass and the incoming edges of each to its successors. *)
      fun several () =
        let
          val reachV = Vector.tabulate (n, reach fwd)
          fun reaches (i, j) = Array.sub (Vector.sub (reachV, i), j)
          fun recurrent i =
            List.all (fn j => not (reaches (i, j)) orelse reaches (j, i)) states
          val (closed, transient) = List.partition recurrent states

          val q = Array.tabulate (n * n, fn k => p (k div n, k mod n))
          val mass = Array.array (n, 1.0 / real n)
          fun get (i, j) = Array.sub (q, i * n + j)
          fun remove [] = ()
            | remove (k :: rest) =
                let
                  val live = closed @ rest
                  val s = sum (fn j => get (k, j)) live
                  fun share j = get (k, j) / s
                in
                  List.app (fn j =>
                    Array.update (mass, j,
                      Array.sub (mass, j) + Array.sub (mass, k) * share j)) live;
                  List.app (fn i =>
                    if get (i, k) > 0.0
                    then List.app (fn j =>
                           Array.update (q, i * n + j,
                             get (i, j) + get (i, k) * share j)) live
                    else ()) rest;
                  remove rest
                end
          val () = remove transient

          fun classes [] = ()
            | classes (i :: rest) =
                let val (own, others) =
                      List.partition (fn j => reaches (i, j)) (i :: rest)
                in place (sum (fn j => Array.sub (mass, j)) own) own;
                   classes others end
        in
          classes closed;
          if Real.isFinite (Array.foldl (op +) 0.0 out) then ()
          else raise Markov "stationary distribution out of real range"
        end
    in
      (* one closed class iff every state can reach the root *)
      if Array.all (fn b => b) (reach bwd root)
      then place 1.0 (members (reach fwd root))
      else several ();
      Array.foldr (op ::) [] out
    end

  (* sample the next state from row `i` by inverse-CDF over a uniform draw *)
  fun sampleNext (c : chain) i s =
    let
      val n = #n c
      val () = if i < 0 orelse i >= n
               then raise Markov "state index out of range" else ()
      val row = Vector.sub (#rowsV c, i)
      val (u, s') = R.real01 s
      (* walk the cumulative distribution; a row may sum to a
         little less than 1, so clamp to the last state that can be reached *)
      fun pick (j, acc, last) =
        if j >= n then last
        else
          let
            val p = Vector.sub (row, j)
            val acc' = acc + p
          in
            if u < acc' then j
            else pick (j + 1, acc', if p > 0.0 then j else last)
          end
    in
      (pick (0, 0.0, n - 1), s')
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
      val () = if n < 0 then raise Markov "negative state count" else ()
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
