using QuantumOptics
using RydbergUtils

function dynamic_phase(H_t::Vector, ψ_t::Vector, δt::Float64)
    E_t = [real(expect(H, ψ)) for (H, ψ) in zip(H_t, ψ_t)]
    traps = [δt*(Eᵢ+Eᵢ₊₁)/2 for (Eᵢ, Eᵢ₊₁) in zip(E_t, E_t[2:end])]
    return sum(traps)
end

for T in [0.1:0.1:2.0;]
    ts = range(0, T, 100*T)
end
