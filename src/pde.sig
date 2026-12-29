(* pde.sig

   Finite-difference solvers for the heat (diffusion) and wave equations on
   regular 1-D and 2-D grids, in pure Standard ML on top of the vendored
   `sml-matrix` (`structure Matrix`).

   - 1-D fields are `real array` of length nx.
   - 2-D fields are `Matrix.t` of shape ny x nx (row i, column j is the grid
     point (i, j)); the matrix doubles as the grid container.

   Schemes:
   - Heat, explicit FTCS:  u_i^{n+1} = u_i + alpha (u_{i-1} - 2u_i + u_{i+1}),
     alpha = D dt / dx^2.  Stable iff alpha <= 1/2 (1-D), alpha <= 1/4 (2-D).
   - Heat, Crank-Nicolson (implicit, unconditionally stable): the tridiagonal
     system (I - (alpha/2) L) u^{n+1} = (I + (alpha/2) L) u^n is assembled as a
     `Matrix.t` and solved with `Matrix.solve`.
   - Wave, explicit leapfrog: u^{n+1} = 2u^n - u^{n-1} + C2 (lap u^n),
     C2 = (c dt / dx)^2; stable iff C2 <= 1 (1-D).

   Boundary conditions: `Dirichlet v` fixes the boundary value to v; `Neumann g`
   fixes the outward gradient to g (g = 0 is an insulated / zero-flux wall),
   imposed via a reflected ghost node. 2-D and wave solvers hold their edges at
   the supplied boundary values (Dirichlet). *)

signature PDE =
sig
  datatype bc = Dirichlet of real | Neumann of real

  (* Raised by the solvers for a 1-D field of fewer than 2 points, a negative
     step count, or two time levels of different size, and by `integral1d` for
     an empty field. *)
  exception Pde of string

  (* ---------- 1-D heat ---------- *)
  type heat1d = { alpha : real, dx : real, left : bc, right : bc }

  val heat1dStep : heat1d -> real array -> real array
  val heat1dExplicit : heat1d -> int -> real array -> real array
  (* Crank-Nicolson; supports Dirichlet and Neumann ends. *)
  val heat1dCrankNicolson : heat1d -> int -> real array -> real array

  (* ---------- 2-D heat (explicit FTCS, Dirichlet edges) ---------- *)
  val heat2dStep : { alpha : real } -> Matrix.t -> Matrix.t
  val heat2dExplicit : { alpha : real } -> int -> Matrix.t -> Matrix.t

  (* ---------- 1-D wave (leapfrog, Dirichlet ends) ---------- *)
  (* c2 = (c dt / dx)^2. *)
  val wave1dInit : { c2 : real } -> real array -> real array  (* u1 from u0, u_t(0)=0 *)
  val wave1dStep : { c2 : real } -> { prev : real array, cur : real array } -> real array
  val wave1dRun  : { c2 : real } -> int -> { u0 : real array, u1 : real array } -> real array

  (* ---------- 2-D wave (leapfrog, Dirichlet edges) ---------- *)
  val wave2dInit : { c2 : real } -> Matrix.t -> Matrix.t
  val wave2dStep : { c2 : real } -> { prev : Matrix.t, cur : Matrix.t } -> Matrix.t
  val wave2dRun  : { c2 : real } -> int -> { u0 : Matrix.t, u1 : Matrix.t } -> Matrix.t

  (* ---------- diagnostics ---------- *)
  val integral1d : real -> real array -> real   (* dx * trapezoidal sum *)
  (* Largest absolute value; NaN if any cell is NaN. *)
  val maxAbs1d : real array -> real
  val maxAbs2d : Matrix.t -> real

  (* ---------- asset rendering ---------- *)
  (* ASCII heatmap of a 2-D field: each cell mapped to one of ten glyphs by its
     value relative to the min/max of the finite cells, or to '?' if it is NaN or
     infinite. Rows separated by newlines. *)
  val heatmap : Matrix.t -> string
end
