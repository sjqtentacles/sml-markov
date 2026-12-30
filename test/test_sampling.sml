(* test_sampling.sml -- seeded inverse-CDF trajectory sampling.

   Sampling threads a SplitMix64 state, so it is pure and reproducible: the
   same seed yields the same trajectory on every run and compiler. Over many
   steps the empirical visit frequencies approach the stationary distribution
   (law of large numbers), checked within a loose tolerance against the fixed
   seed's deterministic path. *)

structure SamplingTests =
struct
  open Support
  structure M = Markov

  val p = M.fromMatrix [[0.9, 0.1], [0.5, 0.5]]

  fun run () =
    let
      val () = Harness.section "deterministic rows"
      val absorbing = M.fromMatrix [[1.0, 0.0], [0.0, 1.0]]
      val swap      = M.fromMatrix [[0.0, 1.0], [1.0, 0.0]]
      val () = Harness.checkInt "absorbing: 0 -> 0"
                 (0, #1 (M.sampleNext absorbing 0 (seeded 0w1)))
      val () = Harness.checkInt "absorbing: 1 -> 1"
                 (1, #1 (M.sampleNext absorbing 1 (seeded 0w1)))
      val () = Harness.checkInt "swap: 0 -> 1"
                 (1, #1 (M.sampleNext swap 0 (seeded 0w7)))
      val () = Harness.checkInt "swap: 1 -> 0"
                 (0, #1 (M.sampleNext swap 1 (seeded 0w7)))
      val () = Harness.checkRaises "sampleNext out-of-range raises"
                 (fn () => M.sampleNext p 5 (seeded 0w1))
      (* this seed's first draw is 0.99999985, above the row's sum *)
      val short = M.fromMatrix [[0.9999995, 0.0], [0.0, 1.0]]
      val () = Harness.checkInt "a zero-probability last state is never drawn"
                 (0, #1 (M.sampleNext short 0 (seeded 0w2866022)))

      val () = Harness.section "reproducibility"
      val (path1, _) = M.samplePath p { start = 0, steps = 20 } (seeded 0w20260621)
      val (path2, _) = M.samplePath p { start = 0, steps = 20 } (seeded 0w20260621)
      val () = Harness.checkIntList "same seed -> identical path" (path1, path2)
      val () = Harness.checkInt "path length = steps + 1" (21, List.length path1)
      val () = Harness.checkInt "path starts at start state"
                 (0, List.hd path1)

      val () = Harness.section "histogram & empirical"
      val states = [0, 0, 1, 0, 1, 1, 0]
      val () = Harness.checkIntList "histogram counts" ([4, 3], M.histogram 2 states)
      val () = checkListApprox "empirical frequencies"
                 ([4.0 / 7.0, 3.0 / 7.0], M.empirical 2 states)

      fun badCount f =
        (ignore (f ()); false) handle M.Markov _ => true | _ => false
      val () = Harness.check "histogram ~1 raises Markov"
                 (badCount (fn () => M.histogram ~1 []))
      val () = Harness.check "empirical ~1 raises Markov"
                 (badCount (fn () => M.empirical ~1 []))
      val () = Harness.checkIntList "histogram 0 []" ([], M.histogram 0 [])

      val () = Harness.section "law of large numbers"
      val (longPath, _) =
        M.samplePath p { start = 0, steps = 100000 } (seeded 0w12345)
      val freq = M.empirical 2 longPath
      val pi = M.stationary p
      (* the seeded empirical distribution approaches the stationary [5/6,1/6] *)
      val () = checkListApproxTol 0.02 "empirical ~ stationary"
                 (pi, freq)
      val () = checkApproxTol 1E~9 "frequencies sum to 1"
                 (1.0, List.foldl (op +) 0.0 freq)
    in
      ()
    end
end
