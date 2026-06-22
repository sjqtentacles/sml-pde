(* test_wave.sml -- wave equation: standing wave, symmetry, stability.

   On [0,1] with fixed (Dirichlet) ends and initial shape sin(pi x), zero
   initial velocity, the exact solution is the standing wave
   u(x,t) = sin(pi x) cos(pi t) (c = 1).  We check:
     - exact spatial symmetry about the centre is preserved (algebraic),
     - the ends stay pinned at 0,
     - at the half period (t = 1) the field inverts to -u0,
     - at the full period (t = 2) the field returns to u0,
     - the leapfrog scheme stays bounded (C2 < 1).
   A 2-D standing wave check confirms symmetry/boundedness on a grid. *)

structure WaveTests =
struct
  open Support

  fun run () =
    let
      (* ---- 1-D standing wave ---- *)
      val () = Harness.section "wave1d: standing wave sin(pi x), period recurrence"
      val nx = 21
      val dx = 0.05
      val c2 = 0.25                    (* C = 0.5 < 1: stable *)
      val dt = 0.025                   (* C = c*dt/dx = 1*0.025/0.05 = 0.5 *)
      val u0 = Array.tabulate (nx, fn i => Math.sin (pi * real i * dx))
      val cfg = { c2 = c2 }
      val u1 = P.wave1dInit cfg u0

      (* half period t = 1.0 -> (m+1)*dt = 1.0 -> m = 39 *)
      val half = P.wave1dRun cfg 39 { u0 = u0, u1 = u1 }
      val () = checkApproxTol 5E~3 "half period: u ~ -u0"
                 (0.0, maxDiff1d (half, negate u0))

      (* full period t = 2.0 -> m = 79 *)
      val full = P.wave1dRun cfg 79 { u0 = u0, u1 = u1 }
      val () = checkApproxTol 5E~3 "full period: u ~ u0"
                 (0.0, maxDiff1d (full, u0))

      val () = Harness.section "wave1d: symmetry and fixed ends preserved"
      val () = checkApproxTol 1E~12 "field stays symmetric about centre"
                 (0.0, symmetric1d half)
      val () = checkApprox "left end fixed at 0" (0.0, Array.sub (full, 0))
      val () = checkApprox "right end fixed at 0" (0.0, Array.sub (full, nx - 1))

      val () = Harness.section "wave1d: leapfrog stays bounded (C2 < 1)"
      val long = P.wave1dRun cfg 400 { u0 = u0, u1 = u1 }
      val () = Harness.check "bounded over 400 steps" (P.maxAbs1d long < 1.1)

      (* ---- 2-D standing wave ---- *)
      val () = Harness.section "wave2d: standing wave symmetry and boundedness"
      val ng = 11
      val h = 0.1
      val grid0 =
        M.fromRows (List.tabulate (ng, fn i =>
          List.tabulate (ng, fn j =>
            Math.sin (pi * real i * h) * Math.sin (pi * real j * h))))
      val cfg2 = { c2 = 0.25 }
      val g1 = P.wave2dInit cfg2 grid0
      val g = P.wave2dRun cfg2 30 { u0 = grid0, u1 = g1 }
      (* the init is symmetric in i<->j, and the scheme preserves it *)
      val sym2d =
        let
          fun go (i, j, mx) =
            if i >= ng then mx
            else if j >= ng then go (i + 1, 0, mx)
            else go (i, j + 1,
                     Real.max (mx, Real.abs (M.sub (g, i, j) - M.sub (g, j, i))))
        in go (0, 0, 0.0) end
      val () = checkApproxTol 1E~12 "2-D field symmetric under i<->j" (0.0, sym2d)
      val () = Harness.check "2-D leapfrog bounded" (P.maxAbs2d g < 1.1)
      val () = checkApprox "2-D corner edge fixed at 0" (0.0, M.sub (g, 0, 5))
    in
      ()
    end
end
