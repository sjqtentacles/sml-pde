(* pde.sml -- finite-difference heat and wave solvers over sml-matrix.

   1-D fields are real arrays; 2-D fields are Matrix.t (ny x nx). The explicit
   schemes are direct stencil updates; the Crank-Nicolson heat solver assembles
   a tridiagonal Matrix.t and calls Matrix.solve, which is where the vendored
   sml-matrix dependency is genuinely used. Everything is deterministic and
   identical across MLton and Poly/ML. *)

structure Pde :> PDE =
struct
  structure M = Matrix

  datatype bc = Dirichlet of real | Neumann of real

  exception Pde of string

  type heat1d = { alpha : real, dx : real, left : bc, right : bc }

  (* ---------- argument checks ---------- *)

  fun checkField name u =
    if Array.length u >= 2 then ()
    else raise Pde (name ^ ": a 1-D field needs at least 2 points")

  fun checkSteps name steps =
    if steps >= 0 then () else raise Pde (name ^ ": negative step count")

  fun checkPair name (a, b) =
    if Array.length a = Array.length b then checkField name a
    else raise Pde (name ^ ": the two time levels differ in length")

  fun checkPair2 name (a, b) =
    if M.rows a = M.rows b andalso M.cols a = M.cols b then ()
    else raise Pde (name ^ ": the two time levels differ in shape")

  fun lapArr (u, i) =
    Array.sub (u, i - 1) - 2.0 * Array.sub (u, i) + Array.sub (u, i + 1)

  (* ---------- 1-D heat: explicit FTCS ---------- *)

  fun heat1dStep ({ alpha, dx, left, right } : heat1d) u =
    let
      val () = checkField "heat1dStep" u
      val n = Array.length u
      val v = Array.array (n, 0.0)
      fun interior i =
        if i >= n - 1 then ()
        else (Array.update (v, i, Array.sub (u, i) + alpha * lapArr (u, i));
              interior (i + 1))
      val () = interior 1
      val () =
        case left of
          Dirichlet a => Array.update (v, 0, a)
        | Neumann g =>
            let
              val ghost = Array.sub (u, 1) + 2.0 * dx * g
              val lap = ghost - 2.0 * Array.sub (u, 0) + Array.sub (u, 1)
            in Array.update (v, 0, Array.sub (u, 0) + alpha * lap) end
      val () =
        case right of
          Dirichlet b => Array.update (v, n - 1, b)
        | Neumann g =>
            let
              val ghost = Array.sub (u, n - 2) + 2.0 * dx * g
              val lap = Array.sub (u, n - 2) - 2.0 * Array.sub (u, n - 1) + ghost
            in Array.update (v, n - 1, Array.sub (u, n - 1) + alpha * lap) end
    in v end

  fun heat1dExplicit cfg steps u =
    let fun go (k, cur) = if k <= 0 then cur else go (k - 1, heat1dStep cfg cur)
    in
      checkSteps "heat1dExplicit" steps;
      checkField "heat1dExplicit" u;
      go (steps, u)
    end

  (* ---------- 1-D heat: Crank-Nicolson (implicit) ---------- *)

  fun heat1dCrankNicolson ({ alpha, dx, left, right } : heat1d) steps u0 =
    let
      val () = checkSteps "heat1dCrankNicolson" steps
      val () = checkField "heat1dCrankNicolson" u0
      val n = Array.length u0
      val r = alpha / 2.0
      fun oneStep u =
        let
          val a = M.zeros (n, n)
          val rhs = Array.array (n, 0.0)
          fun sub i = Array.sub (u, i)
          (* left boundary row *)
          val () =
            (case left of
               Dirichlet va => (M.update (a, 0, 0, 1.0); Array.update (rhs, 0, va))
             | Neumann g =>
                 ( M.update (a, 0, 0, 1.0 + 2.0 * r)
                 ; M.update (a, 0, 1, ~2.0 * r)
                 ; Array.update
                     (rhs, 0, (1.0 - 2.0 * r) * sub 0 + 2.0 * r * sub 1
                              + 4.0 * r * dx * g) ))
          (* right boundary row *)
          val () =
            (case right of
               Dirichlet vb =>
                 (M.update (a, n - 1, n - 1, 1.0); Array.update (rhs, n - 1, vb))
             | Neumann g =>
                 ( M.update (a, n - 1, n - 1, 1.0 + 2.0 * r)
                 ; M.update (a, n - 1, n - 2, ~2.0 * r)
                 ; Array.update
                     (rhs, n - 1, (1.0 - 2.0 * r) * sub (n - 1)
                                  + 2.0 * r * sub (n - 2) + 4.0 * r * dx * g) ))
          (* interior rows *)
          fun row i =
            if i >= n - 1 then ()
            else
              ( M.update (a, i, i - 1, ~r)
              ; M.update (a, i, i, 1.0 + 2.0 * r)
              ; M.update (a, i, i + 1, ~r)
              ; Array.update
                  (rhs, i, r * sub (i - 1) + (1.0 - 2.0 * r) * sub i
                           + r * sub (i + 1))
              ; row (i + 1) )
          val () = row 1
          val rhsList = Array.foldr (op ::) [] rhs
        in Array.fromList (M.solve a rhsList) end
      fun go (k, cur) = if k <= 0 then cur else go (k - 1, oneStep cur)
    in go (steps, u0) end

  (* ---------- 2-D heat: explicit FTCS, Dirichlet edges ---------- *)

  fun copyMat m = M.fromRows (M.toRows m)

  fun heat2dStep { alpha } u =
    let
      val ny = M.rows u
      val nx = M.cols u
      val v = copyMat u
      fun cell (i, j) =
        let
          val lap = M.sub (u, i - 1, j) + M.sub (u, i + 1, j)
                    + M.sub (u, i, j - 1) + M.sub (u, i, j + 1)
                    - 4.0 * M.sub (u, i, j)
        in M.update (v, i, j, M.sub (u, i, j) + alpha * lap) end
      fun loopI i =
        if i >= ny - 1 then ()
        else
          ( let fun loopJ j =
                  if j >= nx - 1 then () else (cell (i, j); loopJ (j + 1))
            in loopJ 1 end
          ; loopI (i + 1) )
      val () = loopI 1
    in v end

  fun heat2dExplicit cfg steps u =
    let fun go (k, cur) = if k <= 0 then cur else go (k - 1, heat2dStep cfg cur)
    in checkSteps "heat2dExplicit" steps; go (steps, u) end

  (* ---------- 1-D wave: leapfrog, Dirichlet ends ---------- *)

  fun wave1dInit { c2 } u0 =
    let
      val () = checkField "wave1dInit" u0
      val n = Array.length u0
      val v = Array.array (n, 0.0)
      val () = Array.update (v, 0, Array.sub (u0, 0))
      val () = Array.update (v, n - 1, Array.sub (u0, n - 1))
      fun go i =
        if i >= n - 1 then ()
        else (Array.update (v, i, Array.sub (u0, i) + 0.5 * c2 * lapArr (u0, i));
              go (i + 1))
      val () = go 1
    in v end

  fun wave1dStep { c2 } { prev, cur } =
    let
      val () = checkPair "wave1dStep" (prev, cur)
      val n = Array.length cur
      val v = Array.array (n, 0.0)
      val () = Array.update (v, 0, Array.sub (cur, 0))
      val () = Array.update (v, n - 1, Array.sub (cur, n - 1))
      fun go i =
        if i >= n - 1 then ()
        else
          ( Array.update
              (v, i, 2.0 * Array.sub (cur, i) - Array.sub (prev, i)
                     + c2 * lapArr (cur, i))
          ; go (i + 1) )
      val () = go 1
    in v end

  fun wave1dRun cfg steps { u0, u1 } =
    let fun go (k, prev, cur) =
          if k <= 0 then cur
          else go (k - 1, cur, wave1dStep cfg { prev = prev, cur = cur })
    in
      checkSteps "wave1dRun" steps;
      checkPair "wave1dRun" (u0, u1);
      go (steps, u0, u1)
    end

  (* ---------- 2-D wave: leapfrog, Dirichlet edges ---------- *)

  fun lap2 (u, i, j) =
    M.sub (u, i - 1, j) + M.sub (u, i + 1, j) + M.sub (u, i, j - 1)
    + M.sub (u, i, j + 1) - 4.0 * M.sub (u, i, j)

  fun wave2dInit { c2 } u0 =
    let
      val ny = M.rows u0
      val nx = M.cols u0
      val v = copyMat u0
      fun loopI i =
        if i >= ny - 1 then ()
        else
          ( let fun loopJ j =
                  if j >= nx - 1 then ()
                  else (M.update (v, i, j, M.sub (u0, i, j)
                                           + 0.5 * c2 * lap2 (u0, i, j));
                        loopJ (j + 1))
            in loopJ 1 end
          ; loopI (i + 1) )
      val () = loopI 1
    in v end

  fun wave2dStep { c2 } { prev, cur } =
    let
      val () = checkPair2 "wave2dStep" (prev, cur)
      val ny = M.rows cur
      val nx = M.cols cur
      val v = copyMat cur
      fun loopI i =
        if i >= ny - 1 then ()
        else
          ( let fun loopJ j =
                  if j >= nx - 1 then ()
                  else (M.update (v, i, j,
                          2.0 * M.sub (cur, i, j) - M.sub (prev, i, j)
                          + c2 * lap2 (cur, i, j));
                        loopJ (j + 1))
            in loopJ 1 end
          ; loopI (i + 1) )
      val () = loopI 1
    in v end

  fun wave2dRun cfg steps { u0, u1 } =
    let fun go (k, prev, cur) =
          if k <= 0 then cur
          else go (k - 1, cur, wave2dStep cfg { prev = prev, cur = cur })
    in
      checkSteps "wave2dRun" steps;
      checkPair2 "wave2dRun" (u0, u1);
      go (steps, u0, u1)
    end

  (* ---------- diagnostics ---------- *)

  fun integral1d dx u =
    let
      val n = Array.length u
      fun go (i, s) =
        if i >= n - 1 then s
        else go (i + 1, s + Array.sub (u, i))
      val interior = go (1, 0.0)
    in
      if n = 0 then raise Pde "integral1d: empty field"
      else if n = 1 then 0.0
      else dx * (0.5 * Array.sub (u, 0) + interior + 0.5 * Array.sub (u, n - 1))
    end

  (* Real.max drops a NaN argument; a norm has to report it. *)
  fun maxNan (x, m) =
    if Real.isNan x then x else if Real.isNan m then m else Real.max (x, m)

  fun maxAbs1d u = Array.foldl (fn (x, m) => maxNan (Real.abs x, m)) 0.0 u

  fun maxAbs2d m =
    let
      val ny = M.rows m
      val nx = M.cols m
      fun go (i, j, acc) =
        if i >= ny then acc
        else if j >= nx then go (i + 1, 0, acc)
        else go (i, j + 1, maxNan (Real.abs (M.sub (m, i, j)), acc))
    in go (0, 0, 0.0) end

  (* ---------- ASCII heatmap ---------- *)

  val glyphs = " .:-=+*#%@"

  fun heatmap m =
    let
      val ny = M.rows m
      val nx = M.cols m
      val nlev = String.size glyphs
      fun bounds (i, j, lo, hi) =
        if i >= ny then (lo, hi)
        else if j >= nx then bounds (i + 1, 0, lo, hi)
        else
          let val x = M.sub (m, i, j)
          in
            if Real.isFinite x
            then bounds (i, j + 1, Real.min (lo, x), Real.max (hi, x))
            else bounds (i, j + 1, lo, hi)
          end
      val (lo, hi) = bounds (0, 0, Real.posInf, Real.negInf)
      (* halve everything if the span of finite values overflows *)
      val s = if Real.isFinite (hi - lo) then 1.0 else 0.5
      val span = s * hi - s * lo
      fun glyph x =
        if not (Real.isFinite x) then #"?" else
        let
          val t = if span <= 0.0 then 0.0 else (s * x - s * lo) / span
          val idx0 = Real.floor (t * real (nlev - 1) + 0.5)
          val idx = if idx0 < 0 then 0
                    else if idx0 >= nlev then nlev - 1 else idx0
        in String.sub (glyphs, idx) end
      fun rowStr i =
        CharVector.tabulate (nx, fn j => glyph (M.sub (m, i, j)))
      fun rows (i, acc) =
        if i >= ny then List.rev acc else rows (i + 1, rowStr i :: acc)
    in String.concatWith "\n" (rows (0, [])) end
end
