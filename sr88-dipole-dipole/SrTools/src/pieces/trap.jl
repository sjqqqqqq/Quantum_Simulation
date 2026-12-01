"""
    AbstractTrap <: AbstractPiece

Trapping and transport, e.g. the spin-dependent lin-θ-lin lattice. Each internal
level `m` sees its own potential, which moves in time through the control θ(t).

Required:
- `potential(trap, level::Symbol, R, t)`: V_m(R, t). `R` may be a number or an operator.
- `minima(trap, level::Symbol, site::Int, t)`: position of the well that holds `site`
  when the atom is in `level` (used for classical paths, drawing and harmonic expansion).

Optional:
- `trap_levels(trap)`: levels the trap distinguishes (default `[:0, :1]`).
"""
abstract type AbstractTrap <: AbstractPiece end

potential(trap::AbstractTrap, level::Symbol, R, t) = notimplemented(:potential, trap, level, R, t)
minima(trap::AbstractTrap, level::Symbol, site::Int, t) = notimplemented(:minima, trap, level, site, t)
trap_levels(::AbstractTrap) = [Symbol("0"), Symbol("1")]
