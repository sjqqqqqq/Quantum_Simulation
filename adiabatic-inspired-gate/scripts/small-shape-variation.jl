using RydbergUtils
using Optim
using CairoMakie
using Printf


(Ω_max, C_Ω, F_Ω, Δ₀, Δ_min, C_Δ, F_Δ)=[
    3.806927933381587,   # Ω_max 
    0.07587876895380835, # C_Ω 
    0.8708899216559495,  # F_Ω 
    3.783943333991161,   # Δ₀ 
    0.9496338783098235,  # Δ_min 
    0.1946027878901747,  # C_Δ 
    0.3099871050545291   # F_Δ
];

ts = range(0, 1, 101)
Ω = pulse_generator(0, Ω_max, C_Ω, F_Ω, 1)
Δ = pulse_generator(Δ₀, Δ_min, C_Δ, F_Δ, 1)
Ωₜ = Ω.(ts)
Δₜ = Δ.(ts)

open("1um-pulse.csv", "w") do io
    println(io, "Ωᵢ (2π MHz),Δᵢ (2π MHz)")
    for (Ωᵢ,Δᵢ) in zip(Ωₜ,Δₜ)
        println(io, "$Ωᵢ,$Δᵢ")
    end
end

iba = general_iba_Hamiltonian(T=1, Ω_max=Ω_max, C_Ω=C_Ω, F_Ω=F_Ω, Δ₀=Δ₀, Δ_min=Δ_min, C_Δ=C_Δ, F_Δ=F_Δ, Γᵣ=1/100) 
trap_single = single_atom_trap()
trap = trap_single ⊗ trap_single

#### optimizing over Ω_max, Δ₀, Δ_min
struct MySimplexer <: Optim.Simplexer end
Optim.simplexer(S::MySimplexer, initial_x) = [rand(length(initial_x)) for i = 1:length(initial_x)+1]

# bounds = [Ω_max, Δ₀, Δ_min,] 
lower = [0.1, 0.5, 0.4,]
upper = [4, 1, 10,]

function box_penalty(X)
    return sum(max(lo - x, 0, x - hi)^2 for (x, lo, hi) in zip(X, lower, upper))
end

sweep_results = NamedTuple[]
sweep_guess = [Ω_max, Δ₀, Δ_min,]

# [δC_Ω, δF_Ω, δC_Δ, δF_Δ, Γᵣ,]
p1 = (0,0,0,0,0,)
p2 = (0.1,0,0,0,0,)
p3 = (0.2,0,0,0,0,)
p4 = (-0.1,0,0,0,0,)
p5 = (-0.2,0,0,0,0,)
parameters = [p1,p2,p3,p4,p5,]

for (δC_Ω, δF_Ω, δC_Δ, δF_Δ, Γᵣ) in parameters
    function f_at_T(X, T)
        pen = box_penalty(X)
        pen > 0 && return 1.0 + pen
        (Ω_max, Δ₀, Δ_min) = X
        iba = general_iba_Hamiltonian(T=T, Ω_max=Ω_max, C_Ω=C_Ω+δC_Ω, F_Ω=F_Ω+δF_Ω, Δ₀=Δ₀, Δ_min=Δ_min, C_Δ=C_Δ+δC_Δ, F_Δ=F_Δ+δF_Δ, Γᵣ=Γᵣ) 
        R = symmetricRamanLaserNineLevel([π, 0, 0], 1)
        trap_single = single_atom_trap()
        trap = trap_single ⊗ trap_single

        CZ_echo = CompositeHamiltonianTL([iba, trap, R, iba, trap, R])
        P_01, P_11, phase_accuracy, F, _, _ = test_entangling_gate(CZ_echo, upToSymmetricLocalOps=true)
        # P_01 > 0.95 && P_11 > 0.95 && return 1.0 + (P_01-0.95) + (P_11-0.95) # for population threshhold idea 
        # return 1 - phase_accuracy
        return 1 - F
    end
        
    @info "Running for T=$T and Γᵣ=$Γᵣ"
    res_T = Optim.optimize(X -> f_at_T(X, T), sweep_guess, NelderMead(), Optim.Options(iterations=1000, g_abstol=1e-5))
    x_opt = Optim.minimizer(res_T)
    F_opt = 1 - Optim.minimum(res_T)
    push!(sweep_results, (T=T, params_opt=x_opt, F=F_opt, Γᵣ=Γᵣ))
    sweep_guess = x_opt  # warm-start the next T from this T's optimum (continuation)
    @info "T=$T and Γᵣ=$Γᵣ -> F=$F_opt, (Ω_max, Δ₀, Δ_min,)=$x_opt"
end
