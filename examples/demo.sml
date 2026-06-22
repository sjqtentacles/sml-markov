(* demo.sml

   A deterministic tour of `sml-markov`: a two-state weather chain, its n-step
   distributions and stationary distribution, and a seeded sample-path
   histogram. Sampling threads a fixed SplitMix64 seed, so the output is
   byte-identical across MLton and Poly/ML.

   Build and run with `make example`. *)

structure M = Markov

fun fmt k x = Real.fmt (StringCvt.FIX (SOME k)) x
fun fmtD k x =
  let val s = fmt k x
  in if String.isPrefix "~" s then "-" ^ String.extract (s, 1, NONE) else s end
fun line s = print (s ^ "\n")
fun padL n s = StringCvt.padLeft #" " n s

(* "Sunny / Rainy" weather chain: P(sunny->sunny)=0.9, P(rainy->sunny)=0.5. *)
val labels = ["Sunny", "Rainy"]
val p = M.fromMatrix [[0.9, 0.1], [0.5, 0.5]]

val () = line "=== sml-markov demo ==========================================="
val () = line ""
val () = line "Two-state weather chain  (states: Sunny, Rainy)"
val () = line "  P = [ [0.9, 0.1]"
val () = line "        [0.5, 0.5] ]"
val () = line ""

(* ---- n-step distribution starting from Sunny ---- *)
val () = line "n-step distribution from Sunny  (start = [1, 0])"
val () = line ("  " ^ padL 4 "n" ^ "   " ^ padL 8 "Sunny" ^ padL 9 "Rainy")
val () =
  List.app
    (fn n =>
       let val d = M.nStep p n [1.0, 0.0]
       in line ("  " ^ padL 4 (Int.toString n) ^ "   "
                ^ padL 8 (fmt 5 (List.nth (d, 0)))
                ^ padL 9 (fmt 5 (List.nth (d, 1)))) end)
    [0, 1, 2, 5, 10, 20]
val () = line ""

(* ---- stationary distribution ---- *)
val pi = M.stationary p
val () = line "Stationary distribution  (pi . P = pi)"
val () = line ("  Sunny = " ^ fmt 6 (List.nth (pi, 0))
               ^ "   Rainy = " ^ fmt 6 (List.nth (pi, 1)))
val () = line "  (closed form: [5/6, 1/6] = [0.833333, 0.166667])"
val () = line ""

(* ---- seeded sample-path histogram ---- *)
val steps = 10000
val (path, _) = M.samplePath p { start = 0, steps = steps } (SplitMix64.seed 0w20260621)
val counts = M.histogram 2 path
val freq = M.empirical 2 path
val total = steps + 1
val barW = 50
val maxCount = List.foldl Int.max 0 counts
fun bar c =
  let val len = if maxCount = 0 then 0 else (c * barW) div maxCount
  in CharVector.tabulate (len, fn _ => #"#") end

val () = line ("Seeded sample path  (SplitMix64 seed 0x20260621, "
               ^ Int.toString steps ^ " steps from Sunny)")
val () =
  ListPair.app
    (fn (label, (c, f)) =>
       line ("  " ^ padL 6 label ^ " | " ^ bar c ^ " "
             ^ Int.toString c ^ "  (" ^ fmt 4 f ^ ")"))
    (labels, ListPair.zip (counts, freq))
val () = line ""
val () = line "==============================================================="
