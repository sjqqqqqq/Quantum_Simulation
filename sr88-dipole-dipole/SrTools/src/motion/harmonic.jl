"""
    QuantumHarmonic(nmax)

Each atom's motion is a harmonic oscillator about a moving centre R₀(t), truncated
at `nmax` quanta: R̂ = R₀(t) + x_zpf(â + â†). Captures non-adiabatic excitation
during transport. Hilbert space: internal ⊗ Fock(nmax)^⊗nsites.
"""
struct QuantumHarmonic <: MotionalRep
    nmax::Int
end
