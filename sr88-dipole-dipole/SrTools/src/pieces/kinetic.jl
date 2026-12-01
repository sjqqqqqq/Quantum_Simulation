"""
    KineticEnergy(mass) <: AbstractPiece

P̂²/2M. Only quantum motional representations use it; `ClassicalBO` ignores it
because the paths R_m(t) are prescribed.
"""
struct KineticEnergy <: AbstractPiece
    mass::Float64
end
