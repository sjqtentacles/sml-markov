(* test_chain.sml -- construction and distribution dynamics.

   Reference chain P = [[0.9,0.1],[0.5,0.5]]. By hand:
     P^2 = [[0.86,0.14],[0.70,0.30]]
     [1,0] · P   = [0.9, 0.1]
     [1,0] · P^2 = [0.86, 0.14] *)

structure ChainTests =
struct
  open Support
  structure M = Markov

  val p  = M.fromMatrix [[0.9, 0.1], [0.5, 0.5]]

  fun run () =
    let
      val () = Harness.section "construction & validation"
      val () = Harness.checkInt "size = 2" (2, M.size p)
      val () = Harness.checkRaises "non-square raises"
                 (fn () => M.fromMatrix [[0.5, 0.5], [1.0]])
      val () = Harness.checkRaises "rows not summing to 1 raises"
                 (fn () => M.fromMatrix [[0.5, 0.4], [0.5, 0.5]])
      val () = Harness.checkRaises "negative probability raises"
                 (fn () => M.fromMatrix [[1.2, ~0.2], [0.5, 0.5]])
      val () = Harness.checkRaises "empty matrix raises"
                 (fn () => M.fromMatrix [])

      val () = Harness.section "one-step propagation"
      val () = checkListApprox "[1,0] . P = row 0"
                 ([0.9, 0.1], M.step p [1.0, 0.0])
      val () = checkListApprox "[0,1] . P = row 1"
                 ([0.5, 0.5], M.step p [0.0, 1.0])
      val () = checkListApprox "step preserves mass"
                 ([0.7, 0.3], M.step p [0.5, 0.5])

      val () = Harness.section "n-step propagation"
      val () = checkListApprox "[1,0] . P^0 = [1,0]"
                 ([1.0, 0.0], M.nStep p 0 [1.0, 0.0])
      val () = checkListApprox "[1,0] . P^1 = [0.9,0.1]"
                 ([0.9, 0.1], M.nStep p 1 [1.0, 0.0])
      val () = checkListApprox "[1,0] . P^2 = [0.86,0.14]"
                 ([0.86, 0.14], M.nStep p 2 [1.0, 0.0])

      val () = Harness.section "power matrix"
      val p2 = M.powerMatrix p 2
      val () = checkListApprox "P^2 row 0" ([0.86, 0.14], List.nth (p2, 0))
      val () = checkListApprox "P^2 row 1" ([0.70, 0.30], List.nth (p2, 1))
      val () = checkListApprox "P^0 = I row 0"
                 ([1.0, 0.0], List.nth (M.powerMatrix p 0, 0))
    in
      ()
    end
end
