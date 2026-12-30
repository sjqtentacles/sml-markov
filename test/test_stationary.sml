(* test_stationary.sml -- stationary distributions.

   Closed forms:
     P = [[0.9,0.1],[0.5,0.5]]  ->  pi = [5/6, 1/6]
     doubly-stochastic chains   ->  uniform stationary distribution
   The stationary vector must also be a fixed point of `step` (pi . P = pi). *)

structure StationaryTests =
struct
  open Support
  structure M = Markov

  fun run () =
    let
      val () = Harness.section "two-state chain"
      val p   = M.fromMatrix [[0.9, 0.1], [0.5, 0.5]]
      val pi  = M.stationary p
      val () = checkListApproxTol 1E~6 "pi = [5/6, 1/6]"
                 ([5.0 / 6.0, 1.0 / 6.0], pi)
      val () = checkListApproxTol 1E~6 "pi is a fixed point: pi . P = pi"
                 (pi, M.step p pi)
      val () = checkApproxTol 1E~9 "pi sums to 1"
                 (1.0, List.foldl (op +) 0.0 pi)

      val () = Harness.section "doubly-stochastic 2x2 -> uniform"
      val d2  = M.fromMatrix [[0.5, 0.5], [0.5, 0.5]]
      val () = checkListApproxTol 1E~6 "uniform [0.5,0.5]"
                 ([0.5, 0.5], M.stationary d2)

      val () = Harness.section "doubly-stochastic 3x3 -> uniform"
      val d3  = M.fromMatrix
                  [ [0.2, 0.3, 0.5]
                  , [0.5, 0.2, 0.3]
                  , [0.3, 0.5, 0.2] ]
      val third = 1.0 / 3.0
      val () = checkListApproxTol 1E~6 "uniform [1/3,1/3,1/3]"
                 ([third, third, third], M.stationary d3)

      val () = Harness.section "asymmetric 3-state chain"
      val q   = M.fromMatrix
                  [ [0.0, 1.0, 0.0]
                  , [0.0, 0.0, 1.0]
                  , [1.0, 0.0, 0.0] ]
      (* a deterministic cycle is doubly stochastic -> uniform stationary *)
      val () = checkListApproxTol 1E~6 "cyclic chain -> uniform"
                 ([third, third, third], M.stationary q)

      val () = Harness.section "periodic and slowly mixing chains"
      fun residual c pi =
        List.foldl Real.max 0.0
          (ListPair.map (fn (x, y) => Real.abs (x - y)) (M.step c pi, pi))
      fun checkPi name rows expected =
        let
          val c = M.fromMatrix rows
          val pi = M.stationary c handle M.Markov _ => []
        in
          checkListApproxTol 1E~12 name (expected, pi);
          Harness.check (name ^ ": residual")
            (not (List.null pi) andalso residual c pi <= 1E~12)
        end
      val () = checkPi "period 2 -> [1/4,1/2,1/4]"
                 [[0.0, 1.0, 0.0], [0.5, 0.0, 0.5], [0.0, 1.0, 0.0]]
                 [0.25, 0.5, 0.25]
      val () = checkPi "rates 1e-4 -> [2/3,1/3]"
                 [[0.9999, 0.0001], [0.0002, 0.9998]] [2.0 * third, third]
      val () = checkPi "rates 1e-9 -> [1/3,2/3]"
                 [[1.0 - 2E~9, 2E~9], [1E~9, 1.0 - 1E~9]] [third, 2.0 * third]
      val () = checkPi "rates 1e-14 -> [1/3,2/3]"
                 [[1.0, 2E~14], [1E~14, 1.0]] [third, 2.0 * third]
      val () = checkPi "one state" [[1.0]] [1.0]

      val () = Harness.section "one closed class vs several"
      val () = checkPi "transient state gets 0"
                 [[0.5, 0.5, 0.0], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]]
                 [0.0, 0.5, 0.5]
      val () = checkPi "absorbing first state"
                 [[1.0, 0.0], [0.5, 0.5]] [1.0, 0.0]
      (* several: the long-run distribution from a uniform start *)
      val () = checkPi "identity" [[1.0, 0.0], [0.0, 1.0]] [0.5, 0.5]
      val () = checkPi "two absorbing states"
                 [[1.0, 0.0, 0.0], [0.5, 0.0, 0.5], [0.0, 0.0, 1.0]]
                 [0.5, 0.0, 0.5]
      (* gambler's ruin, up 0.6: P(ruin from i) = (r^i - r^4) / (1 - r^4), r = 2/3 *)
      val () = checkPi "gambler's ruin"
                 [[1.0, 0.0, 0.0, 0.0, 0.0], [0.4, 0.0, 0.6, 0.0, 0.0],
                  [0.0, 0.4, 0.0, 0.6, 0.0], [0.0, 0.0, 0.4, 0.0, 0.6],
                  [0.0, 0.0, 0.0, 0.0, 1.0]]
                 [131.0 / 325.0, 0.0, 0.0, 0.0, 194.0 / 325.0]
      val () = checkPi "a two-state class and an absorbing state"
                 [[0.5, 0.5, 0.0, 0.0], [0.25, 0.75, 0.0, 0.0],
                  [0.1, 0.1, 0.5, 0.3], [0.0, 0.0, 0.0, 1.0]]
                 [0.2, 0.4, 0.0, 0.4]

      (* up 0.9, down 0.1: weights grow as 9^i, past the largest real *)
      val () = Harness.section "weights beyond the range of a real"
      fun walk n = List.tabulate (n, fn i => List.tabulate (n, fn j =>
        if j = Int.min (i + 1, n - 1) then 0.9
        else if j = Int.max (i - 1, 0) then 0.1 else 0.0))
      val tail = List.drop (M.stationary (M.fromMatrix (walk 400)), 398)
                 handle M.Markov _ => []
      val () = checkListApproxTol 1E~12 "biased walk on 400 states"
                 ([8.0 / 81.0, 8.0 / 9.0], tail)
    in
      ()
    end
end
