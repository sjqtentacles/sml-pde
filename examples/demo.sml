(* demo.sml

   Diffuses a hot square on a 31x31 grid with cold (Dirichlet 0) edges using the
   explicit FTCS heat solver, then renders the temperature field as a
   deterministic ASCII heatmap at a fixed time step.  Output is byte-identical
   across MLton and Poly/ML (integer step counts and a fixed value->glyph map;
   no RNG, no real formatting in the picture itself).

   Build and run with `make example`. *)

structure P = Pde
structure M = Matrix

fun line s = print (s ^ "\n")
fun fmt k x = Real.fmt (StringCvt.FIX (SOME k)) x

val n = 31
val alpha = 0.2
val steps = 120

(* initial field: a hot square (value 100) in the middle, cold elsewhere;
   the four edges are held at 0 (Dirichlet) by the solver. *)
val init =
  M.fromRows (List.tabulate (n, fn i =>
    List.tabulate (n, fn j =>
      if i >= 12 andalso i <= 18 andalso j >= 12 andalso j <= 18
      then 100.0 else 0.0)))

val field = P.heat2dExplicit { alpha = alpha } steps init

val () = line "=== sml-pde demo ============================================="
val () = line ""
val () = line ("2-D heat equation (explicit FTCS), " ^ Int.toString n ^ "x"
               ^ Int.toString n ^ " grid, alpha = " ^ fmt 1 alpha)
val () = line ("Hot square (100) diffusing into cold Dirichlet (0) edges,")
val () = line ("shown after " ^ Int.toString steps ^ " time steps.")
val () = line ""
val () = line ("peak temperature = " ^ fmt 4 (P.maxAbs2d field))
val () = line ("glyph ramp (low -> high):  \" .:-=+*#%@\"")
val () = line ""
val () = line (P.heatmap field)
val () = line ""
val () = line "============================================================="
