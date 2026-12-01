"""
    QuantumGrid(N, L)

Real-space grid of `N` points over length `L` per atom (1D for now). R̂ is diagonal,
P̂ is applied by FFT (split-operator). Captures anharmonicity and tunnelling in the
real lin-θ-lin potential. Hilbert space: internal ⊗ grid^⊗nsites.
"""
struct QuantumGrid <: MotionalRep
    N::Int
    L::Float64
end
