(* test_stationary.sml -- stationary distributions via power iteration.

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
    in
      ()
    end
end
