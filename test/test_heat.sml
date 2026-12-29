(* test_heat.sml -- heat equation: steady state, conservation, stability.

   1. 1-D Dirichlet steady state: u(0)=0, u(L)=1 relaxes to the linear profile
      u(x) = x/L (explicit FTCS and Crank-Nicolson agree).
   2. 1-D Neumann (insulated) conservation: zero-flux walls conserve the
      trapezoidal heat integral exactly, and the field relaxes to its mean.
   3. CFL stability: explicit FTCS stays bounded at alpha = 1/2 but blows up at
      alpha = 0.7 on the checkerboard mode; Crank-Nicolson is stable for large
      alpha.
   4. 2-D Dirichlet: a constant boundary forces a constant interior (discrete
      maximum principle); zero boundary makes an interior bump decay. *)

structure HeatTests =
struct
  open Support

  fun run () =
    let
      (* ---- 1-D Dirichlet steady state ---- *)
      val () = Harness.section "heat1d: Dirichlet steady state -> linear profile"
      val n = 11
      val dx = 0.1
      val u0 = Array.tabulate (n, fn i => if i = n - 1 then 1.0 else 0.0)
      val cfg : P.heat1d =
        { alpha = 0.25, dx = dx, left = P.Dirichlet 0.0, right = P.Dirichlet 1.0 }
      val ss = P.heat1dExplicit cfg 4000 u0
      fun linear i = real i / real (n - 1)
      val maxErr =
        let fun go (i, m) =
              if i >= n then m
              else go (i + 1, Real.max (m, Real.abs (Array.sub (ss, i) - linear i)))
        in go (0, 0.0) end
      val () = Harness.check "explicit FTCS -> linear (err < 1e-3)" (maxErr < 1E~3)
      val () = checkApproxTol 1E~3 "midpoint value ~ 0.5" (0.5, Array.sub (ss, 5))

      (* Crank-Nicolson reaches the same steady state, even at large alpha *)
      val cfgCN : P.heat1d =
        { alpha = 1.0, dx = dx, left = P.Dirichlet 0.0, right = P.Dirichlet 1.0 }
      val ssCN = P.heat1dCrankNicolson cfgCN 2000 u0
      val maxErrCN =
        let fun go (i, m) =
              if i >= n then m
              else go (i + 1, Real.max (m, Real.abs (Array.sub (ssCN, i) - linear i)))
        in go (0, 0.0) end
      val () = Harness.check "Crank-Nicolson -> linear (err < 1e-3)" (maxErrCN < 1E~3)

      (* ---- 1-D Neumann conservation ---- *)
      val () = Harness.section "heat1d: Neumann (insulated) conserves heat"
      val m = 21
      val dxN = 0.05
      val bump = Array.tabulate (m, fn i =>
                   let val x = real i / real (m - 1)
                   in Math.exp (~50.0 * (x - 0.5) * (x - 0.5)) end)
      val cfgN : P.heat1d =
        { alpha = 0.25, dx = dxN, left = P.Neumann 0.0, right = P.Neumann 0.0 }
      val heatBefore = P.integral1d dxN bump
      val afterField = P.heat1dExplicit cfgN 500 bump
      val heatAfter = P.integral1d dxN afterField
      val () = checkApproxTol 1E~9 "trapezoidal integral conserved"
                 (heatBefore, heatAfter)
      (* insulated diffusion relaxes to the mean value *)
      val meanVal = heatBefore / (real (m - 1) * dxN)
      val () = checkApproxTol 1E~3 "relaxes toward spatial mean"
                 (meanVal, Array.sub (afterField, m div 2))

      (* ---- CFL stability ---- *)
      val () = Harness.section "heat1d: CFL stability of explicit FTCS"
      val k = 11
      val checker = Array.tabulate (k, fn i =>
                      if i = 0 orelse i = k - 1 then 0.0
                      else if i mod 2 = 0 then 1.0 else ~1.0)
      val cfgStable : P.heat1d =
        { alpha = 0.5, dx = 0.1, left = P.Dirichlet 0.0, right = P.Dirichlet 0.0 }
      val stable = P.heat1dExplicit cfgStable 60 checker
      val () = Harness.check "alpha=1/2 stays bounded" (P.maxAbs1d stable <= 1.0 + 1E~9)
      val cfgUnstable : P.heat1d =
        { alpha = 0.7, dx = 0.1, left = P.Dirichlet 0.0, right = P.Dirichlet 0.0 }
      val unstable = P.heat1dExplicit cfgUnstable 60 checker
      val () = Harness.check "alpha=0.7 blows up (unstable)"
                 (P.maxAbs1d unstable > 100.0)

      (* ---- 2-D Dirichlet ---- *)
      val () = Harness.section "heat2d: constant boundary -> constant interior"
      val g = 7
      val edge = 50.0
      val grid0 =
        M.fromRows (List.tabulate (g, fn i =>
          List.tabulate (g, fn j =>
            if i = 0 orelse i = g - 1 orelse j = 0 orelse j = g - 1
            then edge else 0.0)))
      val ss2d = P.heat2dExplicit { alpha = 0.2 } 3000 grid0
      val () = checkApproxTol 1E~3 "interior -> boundary constant"
                 (edge, M.sub (ss2d, 3, 3))

      val () = Harness.section "heat2d: zero boundary -> interior bump decays"
      val grid1 =
        M.fromRows (List.tabulate (g, fn i =>
          List.tabulate (g, fn j =>
            if i = 3 andalso j = 3 then 100.0 else 0.0)))
      val maxBefore2d = P.maxAbs2d grid1
      val decayed = P.heat2dExplicit { alpha = 0.2 } 200 grid1
      val () = Harness.check "interior bump decays" (P.maxAbs2d decayed < maxBefore2d)
      val () = Harness.check "interior bump stays bounded"
                 (P.maxAbs2d decayed <= maxBefore2d + 1E~9)

      (* ---- non-zero Neumann walls ---- *)
      val () = Harness.section "heat1d: Neumann g is the outward gradient at both ends"
      fun walls (gl, gr) : P.heat1d =
        { alpha = 0.25, dx = 0.5, left = P.Neumann gl, right = P.Neumann gr }
      val zero5 = Array.array (5, 0.0)
      fun mirrored step =
        maxDiff1d (step (walls (1.0, 0.0)) zero5,
                   Array.tabulate (5, fn i =>
                     Array.sub (step (walls (0.0, 1.0)) zero5, 4 - i)))
      fun ftcs cfg u = P.heat1dStep cfg u
      fun cn cfg u = P.heat1dCrankNicolson cfg 1 u
      val () = checkApprox "FTCS left wall" (0.25, Array.sub (ftcs (walls (1.0, 1.0)) zero5, 0))
      val () = checkApprox "FTCS walls mirror each other" (0.0, mirrored ftcs)
      val () = checkApprox "Crank-Nicolson walls mirror each other" (0.0, mirrored cn)
      (* heat content grows by alpha * dx^2 * (gl + gr) per step *)
      fun gain step = P.integral1d 0.5 (step (walls (3.0, 1.0)) zero5)
      val () = checkApprox "FTCS flux balance" (0.25, gain ftcs)
      val () = checkApprox "Crank-Nicolson flux balance" (0.25, gain cn)

      (* ---- non-finite fields ---- *)
      val () = Harness.section "diagnostics: NaN and infinite cells"
      val nan = Real.posInf - Real.posInf
      val () = Harness.check "maxAbs1d reports NaN"
                 (List.all (fn l => Real.isNan (P.maxAbs1d (Array.fromList l)))
                    [[nan, 1.0], [1.0, nan], [1.0, nan, 2.0]])
      val () = Harness.check "maxAbs2d reports NaN"
                 (Real.isNan (P.maxAbs2d (M.fromRows [[1.0, nan], [2.0, 3.0]])))
      val () = Harness.check "a run that overflowed is not small"
                 (let val m = P.maxAbs1d (P.heat1dExplicit cfgUnstable 1294 checker)
                  in Real.isNan m orelse m > 1E300 end)
      val () = Harness.checkString "heatmap marks non-finite cells"
                 (" ?@??", P.heatmap (M.fromRows [[0.0, nan, 1.0, Real.posInf, Real.negInf]]))
      val () = Harness.checkString "heatmap with no finite cell"
                 ("??", P.heatmap (M.fromRows [[nan, Real.posInf]]))
      val () = Harness.checkString "heatmap of a span past the real range"
                 (" @", P.heatmap (M.fromRows [[~1.5E308, 1.5E308]]))

      (* ---- argument checks ---- *)
      val () = Harness.section "bad sizes raise Pde"
      fun bad name thunk =
        Harness.check name ((ignore (thunk ()); false) handle P.Pde _ => true)
      val one = Array.fromList [1.0]
      val none = Array.fromList [] : real array
      val two = Array.fromList [1.0, 2.0]
      val three = Array.fromList [1.0, 2.0, 3.0]
      val w = { c2 = 0.25 }
      val () = bad "heat1dStep, 1 point" (fn () => P.heat1dStep cfgN one)
      val () = bad "heat1dStep, 1 point, Dirichlet" (fn () => P.heat1dStep cfg one)
      val () = bad "heat1dExplicit, empty" (fn () => P.heat1dExplicit cfg 0 none)
      val () = bad "heat1dExplicit, steps < 0" (fn () => P.heat1dExplicit cfg ~1 three)
      val () = bad "heat1dCrankNicolson, empty" (fn () => P.heat1dCrankNicolson cfg 1 none)
      val () = bad "heat1dCrankNicolson, steps < 0" (fn () => P.heat1dCrankNicolson cfg ~1 three)
      val () = bad "wave1dInit, empty" (fn () => P.wave1dInit w none)
      val () = bad "wave1dStep, prev shorter" (fn () => P.wave1dStep w { prev = two, cur = three })
      val () = bad "wave1dStep, prev longer" (fn () => P.wave1dStep w { prev = three, cur = two })
      val () = bad "wave1dRun, lengths differ" (fn () => P.wave1dRun w 0 { u0 = two, u1 = three })
      val () = bad "wave1dRun, steps < 0" (fn () => P.wave1dRun w ~1 { u0 = two, u1 = two })
      fun badM name thunk =
        Harness.check name ((ignore (thunk () : M.t); false)
                            handle P.Pde _ => true | _ => false)
      val m33 = M.zeros (3, 3)
      val m34 = M.zeros (3, 4)
      val () = badM "wave2dStep, shapes differ" (fn () => P.wave2dStep w { prev = m34, cur = m33 })
      val () = badM "wave2dRun, shapes differ" (fn () => P.wave2dRun w 1 { u0 = m33, u1 = m34 })
      val () = badM "wave2dRun, steps < 0" (fn () => P.wave2dRun w ~1 { u0 = m33, u1 = m33 })
      val () = badM "heat2dExplicit, steps < 0" (fn () => P.heat2dExplicit { alpha = 0.2 } ~1 m33)
      val () = Harness.check "integral1d, empty"
                 ((ignore (P.integral1d 0.1 none); false) handle P.Pde _ => true)
      val () = checkApprox "integral1d, 1 point" (0.0, P.integral1d 0.1 (Array.fromList [5.0]))
      val () = checkApprox "integral1d, 2 points" (0.15, P.integral1d 0.1 two)
      val () = Harness.check "2 points are enough"
                 (Array.length (P.heat1dCrankNicolson cfgN 1 (P.heat1dStep cfgN two)) = 2)
    in
      ()
    end
end
