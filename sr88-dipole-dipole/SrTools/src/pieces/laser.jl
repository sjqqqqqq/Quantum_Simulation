"""
    AbstractLaser <: AbstractPiece

The entangling laser. Acts at the same time as the trap.

Required:
- `rabi(laser, t)`: complex Rabi frequency Ω₀(t) e^{iφ(t)} at the beam centre.
- `detuning(laser, t)`: Δ(t).
- `coupled_levels(laser)`: `(lower::Symbol, upper::Symbol)` the laser couples.

Optional:
- `wavevector(laser)`: k along the atom axis (default 0, no recoil).
- `beam_profile(laser, R)`: relative amplitude u(R) (default 1).
- `rabi(laser, R, t)`: position-dependent coupling, default Ω₀(t) e^{iφ(t)} e^{ikR} u(R).
"""
abstract type AbstractLaser <: AbstractPiece end

rabi(laser::AbstractLaser, t) = notimplemented(:rabi, laser, t)
detuning(laser::AbstractLaser, t) = notimplemented(:detuning, laser, t)
coupled_levels(laser::AbstractLaser) = notimplemented(:coupled_levels, laser)
wavevector(::AbstractLaser) = 0.0
beam_profile(::AbstractLaser, R) = one(R)

# Works for R::Real; quantum reps apply it to R̂ as a matrix function.
rabi(laser::AbstractLaser, R::Real, t) =
    rabi(laser, t) * cis(wavevector(laser) * R) * beam_profile(laser, R)
