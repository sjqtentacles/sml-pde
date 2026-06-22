(* support.sml -- shared helpers for the sml-pde tests.

   Grid fields are floating point, so the suite compares against analytic
   targets (linear steady states, conserved integrals, standing-wave
   recurrences) through an explicit epsilon rather than string/structural
   equality (`Real.toString` differs between MLton and Poly/ML). A tight `eps`
   (1e-9) pins exact algebraic identities (symmetry, conservation); scheme-
   accuracy checks pass their own looser tolerance. *)

structure Support =
struct
  structure M = Matrix
  structure P = Pde

  val eps = 1E~9
  val pi = 3.14159265358979323846

  fun approx (a, b) = Real.abs (a - b) <= eps
  fun approxTol tol (a, b) = Real.abs (a - b) <= tol

  fun checkApprox name (expected, actual) =
    Harness.check name (approx (expected, actual))

  fun checkApproxTol tol name (expected, actual) =
    Harness.check name (approxTol tol (expected, actual))

  (* max |a_i - b_i| over two 1-D fields *)
  fun maxDiff1d (a, b) =
    let
      val n = Array.length a
      fun go (i, m) =
        if i >= n then m
        else go (i + 1, Real.max (m, Real.abs (Array.sub (a, i) - Array.sub (b, i))))
    in go (0, 0.0) end

  fun negate (a : real array) =
    Array.tabulate (Array.length a, fn i => ~ (Array.sub (a, i)))

  (* is the 1-D field symmetric about its centre? *)
  fun symmetric1d a =
    let
      val n = Array.length a
      fun go (i, m) =
        if i >= n then m
        else go (i + 1,
                 Real.max (m, Real.abs (Array.sub (a, i) - Array.sub (a, n - 1 - i))))
    in go (0, 0.0) end
end
