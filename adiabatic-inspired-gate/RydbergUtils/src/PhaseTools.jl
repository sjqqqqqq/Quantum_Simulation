using QuantumOptics
using RydbergUtils
using CairoMakie


function dynamic_phase(H_t::Vector, ψ_t::Vector, δt::Float64)
    E_t = [real(expect(H, ψ)) for (H, ψ) in zip(H_t, ψ_t)]
    traps = [δt*(Eᵢ+Eᵢ₊₁)/2 for (Eᵢ, Eᵢ₊₁) in zip(E_t, E_t[2:end])]
    return -sum(traps)
end

function dynamic_phase2(H_t::Vector, ψ_t::Vector, δt::Float64)
    E_t = [real(expect(H, ψ_t[1])) for (H, ψ) in zip(H_t, ψ_t)]
    traps = [δt*(Eᵢ+Eᵢ₊₁)/2 for (Eᵢ, Eᵢ₊₁) in zip(E_t, E_t[2:end])]
    return -sum(traps)
end

function total_phase(H_t::Vector, ψ_t::Vector, δt::Float64)
    return angle(ψ_t[1]'*ψ_t[end])
end

function geometric_phase(H_t::Vector, ψ_t::Vector, δt::Float64)
    return total_phase(H_t, ψ_t, δt) - dynamic_phase(H_t, ψ_t, δt)
end


Ts = [0.02:0.02:4.0;]
phases = Tuple{Float64, Float64, Float64, Float64, Float64, Float64,}[]
for T in Ts
    ts = range(0, T, 10000)
    δt = ts[2]-ts[1]
    H = general_iba_Hamiltonian(T=T)
    evolved_from_s01 = schroedingerTimeEvolve(s01, H, ts)
    evolved_from_s11 = schroedingerTimeEvolve(s11, H, ts)
    ϕ_D_01 = dynamic_phase(H.H_t.(ts), evolved_from_s01, δt)
    ϕ_G_01 = geometric_phase(H.H_t.(ts), evolved_from_s01, δt)
    ϕ_T_01 = total_phase(H.H_t.(ts), evolved_from_s01, δt)
    ϕ_D_11 = dynamic_phase(H.H_t.(ts), evolved_from_s11, δt)
    ϕ_G_11 = geometric_phase(H.H_t.(ts), evolved_from_s11, δt)
    ϕ_T_11 = total_phase(H.H_t.(ts), evolved_from_s11, δt)
    push!(phases, (ϕ_D_01, ϕ_G_01, ϕ_T_01, ϕ_D_11, ϕ_G_11, ϕ_T_11,))
end

# testing the run
fig = Figure()
ax = Axis(fig[1,1])
lines!(ax, Ts, sin.(getindex.(phases, 1)), label="Dynamic 01")
# lines!(ax, Ts, sin.(getindex.(phases, 2)), label="Geometric 01")
# lines!(ax, Ts, sin.(getindex.(phases, 3)), label="Total 01")
lines!(ax, Ts, sin.(getindex.(phases, 4)), label="Dynamic 11")
# lines!(ax, Ts, sin.(getindex.(phases, 5)), label="Geometric 11")
# lines!(ax, Ts, sin.(getindex.(phases, 6)), label="Total 11")
# axislegend(ax, position=:lt)
display(fig)
