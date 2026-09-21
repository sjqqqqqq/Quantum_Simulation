using RydbergUtils
using CairoMakie

(Ω_max, C_Ω, F_Ω, Δ₀, Δ_min, C_Δ, F_Δ)=[3.9999107664659324, 0.2508090444758749, 0.8373119274347518, 4.255568723184688, 1.0529740948035629, 0.3475345709976516, 4.841061987669742e-5]

Ω = pulse_generator(0.0, Ω_max, C_Ω, F_Ω, 1)
Δ = pulse_generator(Δ₀, Δ_min, C_Δ, F_Δ, 1)
ts = range(0, 1, 101)


## plotting
fig = Figure(size=(1000, 400))
ax1 = Axis(fig[1,1])
ax2 = Axis(fig[1,2])

lines!(ax1, ts, Ω.(ts))
lines!(ax2, ts, Δ.(ts))

display(fig)