# The building blocks of appellf1 (src/appellf1/gamma.jl, taylor_ode.jl)
using SpecialFunctions: gamma
using SymJ.AppellF1Numeric: gamma_stirling, taylor_continue, taylor_step, shift_poly

@testset "gamma_stirling" begin
    for z in (0.3 + 1.7im, -2.6 + 0.4im, 5.0 - 3.0im, 0.5 + 0.001im, -0.5 - 9.0im)
        @test gamma_stirling(z) ≈ gamma(z) rtol = 1e-13
    end
    setprecision(BigFloat, 256) do
        T = BigFloat
        @test abs(gamma_stirling(Complex{T}(1 // 2)) - sqrt(T(pi))) < T(10)^-70
        @test abs(gamma_stirling(Complex{T}(7)) - 720) < T(10)^-70
        y = T(3) / 2                       # |Γ(iy)|² = π / (y sinh πy)
        @test abs(abs2(gamma_stirling(Complex{T}(0, y))) - T(pi) / (y * sinh(T(pi) * y))) < T(10)^-70
        z = Complex{T}(T(3) / 10, T(17) / 10)  # Γ(z + 1) = z Γ(z)
        @test abs(gamma_stirling(z + 1) / (z * gamma_stirling(z)) - 1) < T(10)^-70
    end
end

@testset "taylor_continue, $T" for (T, tol) in ((Float64, 1e-13), (BigFloat, big"1e-58"))
    setprecision(BigFloat, 256) do
        # z(1-z) y'' + (2 - 3z) y' - y = 0 has the solution y = -log(1 - z)/z
        f(z) = -log(1 - z) / z
        df(z) = 1 / (z * (1 - z)) + log(1 - z) / z^2
        P = [T[-1], T[2, -3], T[0, 1, -1]]
        za, zb = T(1) / 10, T(97) / 100
        Y = taylor_continue(P, [f(za), df(za)], za, zb; singular = (0, 1))
        @test abs(Y[1] / f(zb) - 1) < tol
        @test abs(Y[2] / df(zb) - 1) < 10tol
        @test_throws ArgumentError taylor_continue(P, [f(zb), df(zb)], zb, -T(8) / 10; singular = (0, 1))
        # y''' = y with y(0) = y'(0) = y''(0) = 1: exp
        P = [T[-1], T[], T[], T[1]]
        Y = taylor_continue(P, ones(T, 3), zero(T), T(5); maxstep = 1)
        @test abs(Y[1] / exp(T(5)) - 1) < tol
        # P₀ of higher degree than the other coefficients (a regression test: every Pₖ
        # must enter the recurrence): y = exp(z²) solves y'' - z y' - (2 + 2z²) y = 0
        P = [T[-2, 0, -2], T[0, -1], T[1]]
        Y = taylor_continue(P, T[1, 0], zero(T), T(3) / 2; maxstep = T(1) / 4)
        @test abs(Y[1] / exp(T(9) / 4) - 1) < tol
        @test abs(Y[2] / (3 * exp(T(9) / 4)) - 1) < tol
        # complex coefficients: y' = i y, y(0) = 1
        P = [Complex{T}[-im], Complex{T}[1]]
        Y = taylor_continue(P, [one(Complex{T})], zero(T), T(3); maxstep = 1)
        @test abs(Y[1] - cis(T(3))) < tol
    end
end
