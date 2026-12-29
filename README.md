# sml-pde

[![CI](https://github.com/sjqtentacles/sml-pde/actions/workflows/ci.yml/badge.svg)](https://github.com/sjqtentacles/sml-pde/actions/workflows/ci.yml)

Finite-difference solvers for the **heat** (diffusion) and **wave** equations
on regular 1-D and 2-D grids, in pure Standard ML, built on
[`sml-matrix`](https://github.com/sjqtentacles/sml-matrix) for the implicit
(Crank-Nicolson) tridiagonal solve. Explicit FTCS and Crank-Nicolson for heat;
explicit leapfrog for waves; Dirichlet and Neumann boundary conditions. No FFI,
no RNG, and **deterministic**, byte-identically under both
[MLton](http://mlton.org/) and [Poly/ML](https://www.polyml.org/).

## Status

- 49 assertions, green on MLton and Poly/ML.
- Basis-library + vendored `sml-matrix` only (Layout B), so the repo builds
  standalone. Real-arithmetic heavy => CI Variant B (Poly/ML 5.9.1 from source).
- Vendors `sml-matrix` byte-identically under
  `lib/github.com/sjqtentacles/sml-matrix` (used by the Crank-Nicolson solve).

## Install

With [`smlpkg`](https://github.com/diku-dk/smlpkg):

```
smlpkg add github.com/sjqtentacles/sml-pde
smlpkg sync
```

Include the MLB from your own (it pulls in the vendored `sml-matrix`):

```
local
  $(SML_LIB)/basis/basis.mlb
  lib/github.com/sjqtentacles/sml-pde/... (via smlpkg)
in
  ...
end
```

This brings `structure Pde` (and the vendored `Matrix`) into scope.

## Quick start

```sml
(* 1-D heat: u(0)=0, u(1)=1 relaxes to the linear steady state u(x)=x *)
val n = 11
val u0 = Array.tabulate (n, fn i => if i = n - 1 then 1.0 else 0.0)
val cfg : Pde.heat1d =
  { alpha = 0.25, dx = 0.1, left = Pde.Dirichlet 0.0, right = Pde.Dirichlet 1.0 }
val steady = Pde.heat1dExplicit cfg 4000 u0      (* ~ [0, 0.1, 0.2, ..., 1.0] *)

(* unconditionally-stable implicit step (Crank-Nicolson, via sml-matrix) *)
val cfgCN : Pde.heat1d =
  { alpha = 1.0, dx = 0.1, left = Pde.Dirichlet 0.0, right = Pde.Dirichlet 1.0 }
val steadyCN = Pde.heat1dCrankNicolson cfgCN 2000 u0

(* insulated (Neumann) walls conserve the trapezoidal heat integral *)
val ins : Pde.heat1d =
  { alpha = 0.25, dx = 0.05, left = Pde.Neumann 0.0, right = Pde.Neumann 0.0 }
val total = Pde.integral1d 0.05 u0               (* conserved by `ins` steps *)

(* 1-D wave: standing wave sin(pi x), fixed ends, leapfrog *)
val nx = 21
val sx = Array.tabulate (nx, fn i => Math.sin (3.14159265 * real i * 0.05))
val w1 = Pde.wave1dInit { c2 = 0.25 } sx
val later = Pde.wave1dRun { c2 = 0.25 } 79 { u0 = sx, u1 = w1 }  (* ~ sx (one period) *)

(* 2-D heat on a Matrix grid, ASCII heatmap of the field *)
val grid = Matrix.zeros (31, 31)
val pic  = Pde.heatmap (Pde.heat2dExplicit { alpha = 0.2 } 100 grid)
```

## API (`signature PDE`)

```sml
datatype bc = Dirichlet of real | Neumann of real
exception Pde of string    (* bad field size, shape mismatch, steps < 0 *)

type heat1d = { alpha : real, dx : real, left : bc, right : bc }
val heat1dStep          : heat1d -> real array -> real array
val heat1dExplicit      : heat1d -> int -> real array -> real array
val heat1dCrankNicolson : heat1d -> int -> real array -> real array

val heat2dStep     : { alpha : real } -> Matrix.t -> Matrix.t
val heat2dExplicit : { alpha : real } -> int -> Matrix.t -> Matrix.t

val wave1dInit : { c2 : real } -> real array -> real array
val wave1dStep : { c2 : real } -> { prev : real array, cur : real array } -> real array
val wave1dRun  : { c2 : real } -> int -> { u0 : real array, u1 : real array } -> real array

val wave2dInit : { c2 : real } -> Matrix.t -> Matrix.t
val wave2dStep : { c2 : real } -> { prev : Matrix.t, cur : Matrix.t } -> Matrix.t
val wave2dRun  : { c2 : real } -> int -> { u0 : Matrix.t, u1 : Matrix.t } -> Matrix.t

val integral1d : real -> real array -> real    (* dx * trapezoidal sum *)
val maxAbs1d   : real array -> real             (* NaN if any cell is NaN *)
val maxAbs2d   : Matrix.t -> real
val heatmap    : Matrix.t -> string
```

### Conventions

- 1-D fields are `real array` (length nx); 2-D fields are `Matrix.t` of shape
  `ny x nx`, the matrix doubling as the grid.
- Heat, explicit FTCS: `u_i^{n+1} = u_i + alpha (u_{i-1} - 2u_i + u_{i+1})`,
  `alpha = D dt / dx^2`. Stable iff `alpha <= 1/2` (1-D), `alpha <= 1/4` (2-D).
- Heat, Crank-Nicolson: solves `(I - (alpha/2) L) u^{n+1} = (I + (alpha/2) L) u^n`
  by assembling the tridiagonal matrix as a `Matrix.t` and calling
  `Matrix.solve`; unconditionally stable, supports Dirichlet and Neumann ends.
- `Dirichlet v` pins the boundary value to `v`; `Neumann g` fixes the outward
  gradient to `g` (`g = 0` is an insulated, zero-flux wall) via a reflected
  ghost node. `integral1d` is the trapezoidal heat content, which insulated
  (Neumann-0) walls conserve **exactly**.
- Wave, explicit leapfrog: `u^{n+1} = 2u^n - u^{n-1} + C2 (lap u^n)`,
  `C2 = (c dt / dx)^2`; stable iff `C2 <= 1` (1-D). `wave1dInit`/`wave2dInit`
  build the first time level from `u0` assuming zero initial velocity.
- `heatmap` maps each cell to one of ten glyphs `" .:-=+*#%@"` by its value
  relative to the min/max of the finite cells, and NaN or infinite cells to
  `?`; the picture is byte-stable across compilers.
- 1-D fields need at least 2 points, step counts must not be negative, and two
  time levels must have the same size; otherwise `Pde` is raised.

## Build & test

```
make test        # MLton
make test-poly   # Poly/ML
make all-tests   # both
make example     # build + run examples/demo.sml (writes assets/heat-heatmap.txt)
make clean
```

Both compilers run the same strict-TDD suite, pinned to closed-form targets:
the 1-D Dirichlet steady state matches the analytic **linear** profile
(explicit FTCS and Crank-Nicolson agree); insulated Neumann walls **conserve**
the trapezoidal heat integral and relax to the spatial mean; the explicit
scheme is **bounded at the CFL limit** `alpha = 1/2` but blows up at
`alpha = 0.7`; a 2-D constant boundary forces a constant interior (discrete
maximum principle); and the wave leapfrog reproduces the **standing wave**
`sin(pi x) cos(pi t)` (half-period inversion, full-period recurrence), preserves
spatial symmetry exactly, and stays bounded for `C2 < 1`.

## Example

`make example` diffuses a hot square on a 31x31 grid with cold Dirichlet edges
and renders the field as a deterministic ASCII heatmap (byte-identical under
MLton and Poly/ML), also written to `assets/heat-heatmap.txt`:

```
=== sml-pde demo =============================================

2-D heat equation (explicit FTCS), 31x31 grid, alpha = 0.2
Hot square (100) diffusing into cold Dirichlet (0) edges,
shown after 120 time steps.

peak temperature = 14.9181
glyph ramp (low -> high):  " .:-=+*#%@"

                               
           .........           
      ...................      
    .......:::::::::.......    
   .....::::::---::::::.....   
   ....:::-----------:::....   
  ....:::---=======---:::....  
  ...::---===+++++===---::...  
  ..:::--==+++***+++==--:::..  
  ..::--==++*******++==--::..  
  ..:--==+***#####***+==--:..  
 ..::--=++*###%%%###*++=--::.. 
 ..::-==+**#%%%%%%%#**+==-::.. 
 ..::-=++*##%%@@@%%##*++=-::.. 
 ..:--=+**#%%@@@@@%%#**+=--:.. 
 ..:--=+**#%%@@@@@%%#**+=--:.. 
 ..:--=+**#%%@@@@@%%#**+=--:.. 
 ..::-=++*##%%@@@%%##*++=-::.. 
 ..::-==+**#%%%%%%%#**+==-::.. 
 ..::--=++*###%%%###*++=--::.. 
  ..:--==+***#####***+==--:..  
  ..::--==++*******++==--::..  
  ..:::--==+++***+++==--:::..  
  ...::---===+++++===---::...  
  ....:::---=======---:::....  
   ....:::-----------:::....   
   .....::::::---::::::.....   
    .......:::::::::.......    
      ...................      
           .........           
                               

=============================================================
```

### Poly/ML note

CI builds Poly/ML 5.9.1 from source rather than using the Ubuntu package
(Poly/ML 5.7.1), whose X86 code generator crashes (`asGenReg raised while
compiling`) on heavy real-arithmetic code. See `.github/workflows/ci.yml`.

## License

MIT — see [LICENSE](LICENSE).
