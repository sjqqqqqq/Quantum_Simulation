"""
    MotionalRep

How atom positions are treated. The choice decides the Hilbert space:

| rep                     | R                                   | space              |
|-------------------------|-------------------------------------|--------------------|
| `ClassicalBO`           | number on a path R_m(t) per branch  | internal only      |
| `QuantumHarmonic(nmax)` | R̂ = R₀(t) + x_zpf(â + â†)           | internal ⊗ Fock    |
| `QuantumGrid(N, L)`     | R̂ diagonal on a grid, P̂ by FFT      | internal ⊗ grid    |

Every rep implements the observer interface below, which is all that readout, metrics
and plots ever use. That is what makes plotting independent of the Hamiltonian.
Observers get `protocol` and `t` because positions (classical paths, moving frames)
depend on time.
"""
abstract type MotionalRep end

"""
    position(rep, layer, protocol, site, level, t)

R for `site` in internal `level`: a `Real` for `ClassicalBO`, an operator on the
motional space for the quantum reps. Pieces are evaluated on whatever this returns.
"""
position(rep::MotionalRep, layer, protocol, site::Int, level::Symbol, t) =
    notimplemented(:position, rep, layer, protocol, site, level, t)

# ---- observers: the only functions readout and plots rely on ----

"""
    internal_populations(rep, layer, protocol, ψ, t) -> Dict{String,Float64}

Population of every two-atom internal configuration (e.g. "01", "0e"), with the
motion traced out. `ψ` is a ket or density matrix in the layer's Hilbert space.
"""
internal_populations(rep::MotionalRep, layer, protocol, ψ, t) =
    notimplemented(:internal_populations, rep, layer, ψ)

"""
    amplitude(rep, layer, protocol, ψ, t, k) -> ComplexF64

Overlap ⟨k|ψ⟩ with computational input `k ∈ 1:4` as embedded by
`computational_embedding`. Used for the gate map and for phases.
"""
amplitude(rep::MotionalRep, layer, protocol, ψ, t, k::Int) =
    notimplemented(:amplitude, rep, layer, ψ, k)

"""
    mean_position(rep, layer, protocol, ψ, t, site, level) -> Float64

⟨R̂⟩ of `site` in internal `level` (the path itself for `ClassicalBO`).
"""
mean_position(rep::MotionalRep, layer, protocol, ψ, t, site::Int, level::Symbol) =
    notimplemented(:mean_position, rep, layer, ψ, site, level)

"""
    motional_density(rep, layer, protocol, ψ, t, site, level, xs) -> Vector{Float64}

|χ(x)|² of `site` in `level` on the points `xs`. `ClassicalBO` returns `nothing`
(the atom is a point, drawn as a dot at `mean_position`).
"""
motional_density(rep::MotionalRep, layer, protocol, ψ, t, site::Int, level::Symbol, xs) =
    notimplemented(:motional_density, rep, layer, ψ, site, level, xs)
