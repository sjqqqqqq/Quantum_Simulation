using Test, LinearAlgebra
using SrTools

include("toy_model.jl")

@testset "metrics on known maps" begin
    r = GateResult(CZ)
    @test fidelity(r) ≈ 1
    @test conditional_phase(r) ≈ π
    @test leakage(r) ≈ 0 atol = 1e-14

    # CZ dressed with local Z rotations and a global phase is still a perfect CZ
    D = Diagonal(cis.([0.0, 0.7, -1.1, -0.4])) * cis(0.3)
    r2 = GateResult(D * CZ)
    @test fidelity(r2) ≈ 1
    @test fidelity(r2; optimize_local_z = false) < 0.9
    @test conditional_phase(r2) ≈ π

    # identity vs CZ: best local Z (α = β = π/2) gives |Tr| = 2√2, so F = (4 + 8)/20
    @test fidelity(GateResult(Matrix{ComplexF64}(I, 4, 4))) ≈ 0.6
    r3 = GateResult(Diagonal([1, 1, 1, sqrt(0.5)]) * CZ)
    @test leakage(r3) ≈ 0.125
end

@testset "protocol piece selection" begin
    p = toy_protocol()
    @test length(pieces(without(p, AbstractInteraction))) == 2
    @test length(pieces(only_pieces(p, AbstractTrap))) == 1
    @test has_piece(p, AbstractTrap) && !has_piece(without(p, AbstractTrap), AbstractTrap)
end

@testset "unimplemented interfaces say what is missing" begin
    struct Bare <: AbstractLaser end
    err = try rabi(Bare(), 0.0) catch e e end
    @test err isa SrTools.NotImplemented
    @test occursin("rabi", sprint(showerror, err))
    lay = Layer(QubitOnly(), QuantumHarmonic(5))
    @test_throws SrTools.NotImplemented propagate(lay, toy_protocol())
end

@testset "ClassicalBO toy gate: phase equals ∫V dt" begin
    p = toy_protocol()
    layer = Layer(QubitOnly(), ClassicalBO(); name = :classical)
    r, traj = simulate(layer, p)
    @test leakage(r) ≈ 0 atol = 1e-10
    @test traj.t == p.tsave && length(traj.states[1]) == length(p.tsave)

    # conditional phase from the trap cancels; the |10⟩ interaction gives φ_c = +∫V dt
    dd = pieces(p)[2]; tr = pieces(p)[1]
    ts = range(0, p.T, length = 20001)
    V(t) = interaction_energy(dd, (L1, L0), minima(tr, L1, 1, t), minima(tr, L0, 2, t))
    φ = sum(V.(ts[1:end-1] .+ step(ts) / 2)) * step(ts)
    @test conditional_phase(r) ≈ mod2pi(φ) atol = 1e-6

    # tune C3 so φ_c = π: a perfect CZ up to local Z
    C3 = 0.05 * π / φ
    r_cz, _ = simulate(layer, toy_protocol(; C3))
    @test fidelity(r_cz) ≈ 1 atol = 1e-8

    # observers and scene context work without a plotting backend
    ctx = scene_context(traj, p.T / 2; input = 3)
    @test ctx.positions[(1, L1)] ≈ 1.35
    @test ctx.populations["10"] ≈ 1
    @test SrTools.site_population(ctx, 1, L1) ≈ 1

    # comparison table
    table, results, _ = compare([layer], p)
    @test table[1].layer == :classical
    @test table[1].leakage ≈ 0 atol = 1e-10
    sw = sweep([layer], c -> toy_protocol(; C3 = c), [0.01, 0.02])
    @test length(sw[:classical]) == 2
end
