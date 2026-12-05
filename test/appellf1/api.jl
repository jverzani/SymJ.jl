# appellf1 numerically (from the AppellF1 package's tests), against reference values
using SpecialFunctions: gamma

include(joinpath(@__DIR__, "refvalues.jl"))

# "3/10" -> exact T
function q(::Type{T}, s::AbstractString) where {T}
    parts = split(s, '/')
    r = length(parts) == 1 ? parse(BigInt, parts[1]) // 1 :
        parse(BigInt, parts[1]) // parse(BigInt, parts[2])
    T(r)
end

relerr(v, r) = abs(v - r) / abs(r)

@testset "AppellF1" begin
    @testset "real parameters, $T" for (T, tol) in ((Float64, 1e-12), (BigFloat, big"1e-60"))
        setprecision(BigFloat, 256) do
            for (a, b1, b2, c, x, y, ref) in REAL_CASES
                v = SymJ.appellf1(q(T, a), q(T, b1), q(T, b2), q(T, c), q(T, x), q(T, y))
                @test v isa T
                @test relerr(v, parse(BigFloat, ref)) < tol
            end
        end
    end

    @testset "complex parameters (paper, table 2), $T" for (T, tol) in ((Float64, 1e-12), (BigFloat, big"1e-60"))
        setprecision(BigFloat, 256) do
            a, b1, b2, c = complex(one(T)), Complex{T}(2, 1), Complex{T}(3 // 2, -1 // 2), complex(one(T))
            for (x, y, re, im) in COMPLEX_CASES
                v = SymJ.appellf1(a, b1, b2, c, q(T, x), q(T, y))
                @test v isa Complex{T}
                @test relerr(v, complex(parse(BigFloat, re), parse(BigFloat, im))) < tol
            end
        end
    end

    @testset "special and polynomial cases" begin
        # x == y reduces to 2F1(a, b1 + b2; c; x); x = 0 to 2F1(a, b2; c; y)
        @test SymJ.appellf1(0.3, 0.4, 0.5, 1.7, 0.2, 0.2) ≈ SymJ.appellf1(0.3, 0.9, 0.0, 1.7, 0.2, 0.7)
        # a = c: (1 - x)^(-b1) (1 - y)^(-b2)
        @test SymJ.appellf1(1.5, 0.3, 0.7, 1.5, -0.4, 0.6) ≈ 1.4^-0.3 * 0.4^-0.7
        # a = -2: a polynomial
        x, y = 0.3, -0.8
        a, b1, b2, c = -2, 0.5, 1.5, 2.5
        p = 1 + a * b1 / c * x + a * b2 / c * y +
            a * (a + 1) * b1 * (b1 + 1) / (c * (c + 1) * 2) * x^2 +
            a * (a + 1) * b1 * b2 / (c * (c + 1)) * x * y +
            a * (a + 1) * b2 * (b2 + 1) / (c * (c + 1) * 2) * y^2
        @test SymJ.appellf1(a, b1, b2, c, x, y) ≈ p
        # the polynomial case beyond the convergence region
        @test SymJ.appellf1(a, b1, b2, c, -7.0, 0.5) ≈ (
            1 + a * b1 / c * (-7) + a * b2 / c * 0.5 +
            a * (a + 1) * b1 * (b1 + 1) / (c * (c + 1) * 2) * 49 +
            a * (a + 1) * b1 * b2 / (c * (c + 1)) * (-3.5) +
            a * (a + 1) * b2 * (b2 + 1) / (c * (c + 1) * 2) * 0.25)
    end

    @testset "precision follows the arguments" begin
        setprecision(BigFloat, 512) do
            v = SymJ.appellf1(big(3) / 10, big(6) / 5, -big(7) / 10, big(5) / 2, -big(1) / 5, big(1) / 10)
            @test precision(v) == 512
            w = SymJ.appellf1(0.3, 1.2, -0.7, 2.5, -0.2, 0.1)
            @test abs(v - w) < 1e-14
        end
    end

    @testset "extended boundary, promotion, and pole checks" begin
        # 1. Boundary x = 1 and y = 1 (Float64 and 256-bit BigFloat), against
        #    F1(a; b1, b2; c; 1, y) = Γ(c)Γ(c-a-b1) / (Γ(c-a)Γ(c-b1)) * 2F1(a, b2; c-b1; y)
        #    with a, b1, b2, c, y = 3/10, 1/5, 1/2, 17/10, -2/5. The reference value was
        #    computed independently of this package at 512 bits: 2F1 by direct series
        #    summation, Γ from SpecialFunctions (MPFR).
        ref_x1 = "1.024023326424634231777276192167801209799818463149131141457420610134413"
        setprecision(BigFloat, 256) do
            # the same identity, built from SpecialFunctions.gamma and this package's 2F1
            a, b1, b2, c, y = big(3) / 10, big(1) / 5, big(1) / 2, big(17) / 10, -big(2) / 5
            @test relerr((gamma(c) * gamma(c - a - b1)) / (gamma(c - a) * gamma(c - b1)) *
                         SymJ.appellf1(a, zero(a), b2, c - b1, zero(a), y),
                         parse(BigFloat, ref_x1)) < big"1e-65"
            for T in (Float64, BigFloat)
                a, b1, b2, c, y = T(3) / 10, T(1) / 5, T(1) / 2, T(17) / 10, -T(2) / 5
                expected = parse(BigFloat, ref_x1)
                v_x1 = SymJ.appellf1(a, b1, b2, c, one(T), y)
                v_y1 = SymJ.appellf1(a, b2, b1, c, y, one(T))
                tol = T === Float64 ? 1e-13 : big"1e-65"
                @test v_x1 isa T
                @test relerr(v_x1, expected) < tol
                @test relerr(v_y1, expected) < tol
            end
        end

        # 2. x = 0 and y = 0 reductions beyond the unit disk (2F1 ODE continuation).
        #    Check against the closed form 2F1(1, 1; 2; z) = -log(1 - z) / z.
        setprecision(BigFloat, 256) do
            for (T, tol) in ((Float64, 1e-13), (BigFloat, big"1e-65"))
                z = -T(5) / 2
                expected = -log(1 - z) / z
                @test relerr(SymJ.appellf1(one(T), T(3) / 10, one(T), T(2), zero(T), z), expected) < tol
                @test relerr(SymJ.appellf1(one(T), one(T), T(3) / 10, T(2), z, zero(T)), expected) < tol
            end
        end
        # the two reductions agree
        @test SymJ.appellf1(0.4, 1.3, -0.6, 2.1, 0.0, -2.5) ≈ SymJ.appellf1(0.4, -0.6, 0.0, 2.1, -2.5, 0.0)

        # 3. Terminating polynomial in (b1, b2) = (-1, -1), non-integer a, outside the unit disk
        a, b1, b2, c, x, y = 0.7, -1, -1, 2.3, -4.5, 0.8
        p_b = 1 + (a * b1 / c) * x + (a * b2 / c) * y +
              (a * (a + 1) * b1 * b2 / (c * (c + 1))) * x * y
        @test SymJ.appellf1(a, b1, b2, c, x, y) ≈ p_b

        # 4. Integer and rational argument promotion
        @test SymJ.appellf1(-2, 1, 2, 3, -7, 0) isa Float64
        @test SymJ.appellf1(1 // 3, 1 // 2, 1 // 4, 5 // 2, -1 // 5, 1 // 10) isa Float64

        # 5. Poles at nonpositive integer c and boundary divergence at x = 1
        @test_throws DomainError SymJ.appellf1(0.5, 1.2, 0.3, 0.0, 0.2, 0.1)
        @test_throws DomainError SymJ.appellf1(0.5, 1.2, 0.3, -2.0, 0.2, 0.1)
        @test_throws DomainError SymJ.appellf1(0.8, 0.9, 0.3, 1.5, 1.0, 0.2) # c - a - b1 = -0.2 ≤ 0
        @test_throws DomainError SymJ.appellf1(0.8, 0.3, 0.9, 1.5, 0.2, 1.0) # c - a - b2 = -0.2 ≤ 0
    end

    @testset "complex arguments on the branch cut (x > 1 or y > 1, imag = 0), $T" for (T, tol) in
            ((Float64, 1e-11), (BigFloat, big"1e-65"))
        # Convention: IEEE signed zeros choose the side, x + 0.0im the limit from above,
        # F(x + i0). The closed forms take 1 - x with the zero's sign kept (om): one(S) - x
        # would give 1 - x + 0.0im, the other side.
        setprecision(BigFloat, 256) do
            C = Complex{T}
            o = one(C)
            om(z) = complex(1 - real(z), -imag(z))       # 1 - z, the sign of a zero kept
            a, b1, b2 = C(3) / 10, C(6) / 5, -C(7) / 10
            # a = c closed form (1 - x)^(-b1) (1 - y)^(-b2), forced through the ODE path
            # (the public appellf1 would take the a == c shortcut)
            for (x, y) in ((C(3) / 2, C(1) / 10), (C(1) / 10, C(3) / 2), (C(3) / 2, C(5) / 4)), s in (1, -1)
                x, y = complex(real(x), s * zero(T)), complex(real(y), s * zero(T))      # ±0.0im
                v = SymJ.AppellF1Numeric._appellf1_ray_ode(a, b1, b2, a, x, y)
                @test relerr(v, om(x)^(-b1) * om(y)^(-b2)) < tol
            end
            # 2F1(1, 1; 2; z) = -log(1 - z) / z, through the x = 0 reduction, either side
            for z in (complex(T(3) / 2, zero(T)), complex(T(3) / 2, -zero(T)))
                @test relerr(SymJ.appellf1(o, C(3) / 10, o, C(2), zero(C), z), -log(om(z)) / z) < tol
            end
        end
    end
    # on the cut, x + 0.0im is the limit from above and x - 0.0im from below (a real x
    # becomes x + 0.0im)
    vp = SymJ.appellf1(complex(0.3), 1.2, -0.7, 2.5, 1.5, 0.1)
    vm = SymJ.appellf1(complex(0.3), 1.2, -0.7, 2.5, complex(1.5, -0.0), 0.1)
    @test isapprox(vp, SymJ.appellf1(complex(0.3), 1.2, -0.7, 2.5, 1.5 + 1e-9im, 0.1); rtol = 1e-6)
    @test isapprox(vm, SymJ.appellf1(complex(0.3), 1.2, -0.7, 2.5, 1.5 - 1e-9im, 0.1); rtol = 1e-6)
    @test !isapprox(vp, vm; rtol = 1e-2)

    @test_throws DomainError SymJ.appellf1(0.3, 1.2, -0.7, 2.5, 1.5, 0.1)
    @test SymJ.appellf1(complex(0.3), 1.2, -0.7, 2.5, 1.5, 0.1) isa ComplexF64
end
