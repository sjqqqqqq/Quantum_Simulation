# Metrics act only on a GateResult, never on a Hamiltonian, so they are the same for
# every layer. Basis order: |00⟩, |01⟩, |10⟩, |11⟩.

const COMPUTATIONAL_INPUTS = ("00", "01", "10", "11")

"Ideal CZ = diag(1, 1, 1, −1)."
const CZ = Matrix{ComplexF64}(Diagonal([1, 1, 1, -1]))

function _block(r::GateResult)
    r.kind == :block || notimplemented(:metrics_for_channel, r)
    size(r.M) == (4, 4) || throw(DimensionMismatch("expected a 4×4 map, got $(size(r.M))"))
    return r.M
end

"φ_ab = arg M_{ab,ab} for the four inputs."
diagonal_phases(r::GateResult) = angle.(diag(_block(r)))

"""
    conditional_phase(r) -> φ_c ∈ [0, 2π)

φ_c = φ₀₀ − φ₀₁ − φ₁₀ + φ₁₁. Equals π for CZ, independent of local Ẑ rotations.
"""
function conditional_phase(r::GateResult)
    φ = diagonal_phases(r)
    return mod2pi(φ[1] - φ[2] - φ[3] + φ[4])
end

"Leakage out of the computational space, L = 1 − Tr(M̂†M̂)/4."
leakage(r::GateResult) = 1 - real(tr(_block(r)' * _block(r))) / 4

# Tr(CZ† D(α,β) M) with D = diag(1, e^{iβ}, e^{iα}, e^{i(α+β)}) = R̂z ⊗ R̂z up to a global phase
_overlap(M, α, β) = M[1, 1] + cis(β) * M[2, 2] + cis(α) * M[3, 3] - cis(α + β) * M[4, 4]

"""
    optimal_local_z(M; target = CZ) -> (α, β, |Tr(target† D M)|)

Single-qubit Ẑ rotations (on qubit 1: α, on qubit 2: β) that bring M̂ closest to
`target`. Uses alternating exact maximisation from several starting points.
Only `target = CZ` is supported for now.
"""
function optimal_local_z(M::AbstractMatrix; target = CZ)
    target == CZ || notimplemented(:optimal_local_z_target, target)
    best = (0.0, 0.0, abs(_overlap(M, 0.0, 0.0)))
    for α0 in range(0, 2π, length = 9)[1:8]
        α, β = α0, 0.0
        for _ in 1:200
            # fix α: |A + e^{iβ} B| is maximal at β = arg A − arg B
            A = M[1, 1] + cis(α) * M[3, 3];  B = M[2, 2] - cis(α) * M[4, 4]
            β = angle(A) - angle(B)
            A = M[1, 1] + cis(β) * M[2, 2];  B = M[3, 3] - cis(β) * M[4, 4]
            αnew = angle(A) - angle(B)
            abs(cis(αnew) - cis(α)) < 1e-14 && (α = αnew; break)
            α = αnew
        end
        v = abs(_overlap(M, α, β))
        v > best[3] && (best = (mod2pi(α), mod2pi(β), v))
    end
    return best
end

"""
    fidelity(r; optimize_local_z = true) -> F_avg

Average gate fidelity to CZ (Pedersen, Møller, Mølmer 2007), d = 4:
F = [Tr(M̂M̂†) + |Tr(ĈZ† D̂ M̂)|²] / (d(d+1)), with D̂ the best local Ẑ rotations
(or the identity if `optimize_local_z = false`).
"""
function fidelity(r::GateResult; optimize_local_z::Bool = true)
    M = _block(r)
    ov = optimize_local_z ? optimal_local_z(M)[3] : abs(_overlap(M, 0.0, 0.0))
    return (real(tr(M * M')) + ov^2) / 20
end
