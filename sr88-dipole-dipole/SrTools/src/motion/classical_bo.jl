"""
    ClassicalBO()

Born–Oppenheimer with classical positions. Each internal branch `m` of each site
follows its own prescribed path R_m(t) = `minima(trap, m, site, t)`. The Hilbert space
is internal only, with two-atom configurations ordered (m₁, m₂) over
`levels(layer.internal)`, atom 2 fastest. `KineticEnergy` is ignored.

Caveat: when the laser couples two levels sitting in different potentials, a
classical R misses the motional overlap ⟨χ_m|χ_m′⟩ (Franck–Condon factors, recoil).
Comparing against a quantum rep measures exactly this.

Generic here (no physics): basis, observers, embedding, trap and interaction
operators, and closed-system propagation. Not yet: the laser operator, because where
the laser sees the atom (lower or upper branch path) is a physics choice still open.
"""
struct ClassicalBO <: MotionalRep end

# ---- basis ----

_configs(layer) = [(a, b) for a in levels(layer.internal) for b in levels(layer.internal)]
_label(c) = string(c[1], c[2])
const _COMP = ((Symbol("0"), Symbol("0")), (Symbol("0"), Symbol("1")),
               (Symbol("1"), Symbol("0")), (Symbol("1"), Symbol("1")))
_index(layer, c) = findfirst(==(c), _configs(layer))

function hilbert_space(layer::Layer{<:InternalModel, ClassicalBO}, protocol::GateProtocol)
    protocol.nsites == 2 || notimplemented(:hilbert_space_nsites, protocol.nsites)
    cs = _configs(layer)
    return (dim = length(cs), labels = _label.(cs))
end

function computational_embedding(layer::Layer{<:InternalModel, ClassicalBO}, protocol::GateProtocol, k::Int)
    ψ = zeros(ComplexF64, hilbert_space(layer, protocol).dim)
    ψ[_index(layer, _COMP[k])] = 1
    return ψ
end

# ---- positions: the trap's minima ----

function _trap(protocol)
    i = findfirst(x -> x isa AbstractTrap, pieces(protocol))
    i === nothing && throw(ArgumentError("ClassicalBO needs a trap to define the paths R_m(t)"))
    return pieces(protocol)[i]
end

position(::ClassicalBO, layer, protocol, site::Int, level::Symbol, t) =
    float(minima(_trap(protocol), level, site, t))

# ---- observers ----

_probs(ψ::AbstractVector) = abs2.(ψ)
_probs(ρ::AbstractMatrix) = real.(diag(ρ))

internal_populations(::ClassicalBO, layer, protocol, ψ, t) =
    Dict(zip(_label.(_configs(layer)), _probs(ψ)))

function amplitude(::ClassicalBO, layer, protocol, ψ, t, k::Int)
    i = _index(layer, _COMP[k])
    return ψ isa AbstractMatrix ? ComplexF64(ψ[i, i]) : ComplexF64(ψ[i])
end

mean_position(rep::ClassicalBO, layer, protocol, ψ, t, site::Int, level::Symbol) =
    position(rep, layer, protocol, site, level, t)

motional_density(::ClassicalBO, layer, protocol, ψ, t, site::Int, level::Symbol, xs) = nothing

# ---- operators (diagonal pieces only) ----

const _CBOLayer = Layer{<:InternalModel, ClassicalBO}

"Trap: diagonal, V_{m₁}(R₁) + V_{m₂}(R₂) evaluated on each branch's own path."
function represent(layer::_CBOLayer, protocol::GateProtocol, trap::AbstractTrap, t)
    rep = layer.motion
    d = [sum(real(potential(trap, m, position(rep, layer, protocol, s, m, t), t))
             for (s, m) in enumerate(c)) for c in _configs(layer)]
    return Matrix{ComplexF64}(Diagonal(d))
end

"Interaction: diagonal, V(R₁ − R₂) on the configurations listed by `interacting_levels`."
function represent(layer::_CBOLayer, protocol::GateProtocol, int::AbstractInteraction, t)
    rep = layer.motion
    on = Set(interacting_levels(int))
    d = [c in on ? real(interaction_energy(int, c,
                         position(rep, layer, protocol, 1, c[1], t),
                         position(rep, layer, protocol, 2, c[2], t))) : 0.0
         for c in _configs(layer)]
    return Matrix{ComplexF64}(Diagonal(d))
end

represent(layer::_CBOLayer, protocol::GateProtocol, ::KineticEnergy, t) =
    zeros(ComplexF64, hilbert_space(layer, protocol).dim, hilbert_space(layer, protocol).dim)

# ---- propagation ----

"""
    propagate(layer::Layer{_, ClassicalBO, Closed}, protocol; substeps = 20)

Piecewise-constant propagation, Û ≈ ∏ exp(−i Ĥ(t_mid) δt), with `substeps` steps
between consecutive saved times. ħ = 1.
"""
function propagate(layer::Layer{<:InternalModel, ClassicalBO, Closed}, protocol::GateProtocol;
                   substeps::Int = 20)
    ts = protocol.tsave
    states = ntuple(k -> [computational_embedding(layer, protocol, k)], 4)
    for i in 2:length(ts)
        δ = (ts[i] - ts[i-1]) / substeps
        U = Matrix{ComplexF64}(I, hilbert_space(layer, protocol).dim, hilbert_space(layer, protocol).dim)
        for j in 1:substeps
            tm = ts[i-1] + (j - 0.5) * δ
            U = exp(-im * δ * Hermitian(hamiltonian(layer, protocol, tm))) * U
        end
        for k in 1:4
            push!(states[k], U * states[k][end])
        end
    end
    return Trajectory(layer, protocol, copy(ts), states)
end
