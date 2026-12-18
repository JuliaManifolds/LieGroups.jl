using LieGroups, Random, Test
using ManifoldsBase: ℂ, ℝ, is_flat
using Manifolds: Circle, Sphere
using StaticArrays

@testset "The Circle group" begin
    @testset "Complex Circle" begin
        C1 = CircleGroup()
        z1, z2, z3 = 1.0im, -1.0im, 1.0
        X1, X2, X3 = 1.0im, 0.0, -2.0im
        properties = Dict(
            :Name => "Array Points and Array Vectors",
            :Points => [fill(z1), fill(z2), fill(z3)],
            :Vectors => [fill(X1), fill(X2), fill(X3)],
            :Mutating => true,
            :Rng => Random.MersenneTwister(),
            :Functions => [
                compose,
                conjugate,
                diff_conjugate,
                diff_inv,
                diff_left_compose,
                diff_right_compose,
                exp,
                hat,
                inner,
                inv,
                inv_left_compose,
                inv_right_compose,
                is_flat,
                is_identity,
                lie_bracket,
                log,
                norm,
                rand,
                show,
                vee,
            ],
        )
        expectations = Dict(:repr => "CircleGroup()", :is_flat => true, :conjugate_default => true)
        LieGroups.Test.test_lie_group(C1, properties, expectations)
        # the Lie algebra is the imaginary axis; σ = 0 gives its zero
        X = rand(LieAlgebra(C1))
        @test X isa Complex && real(X) == 0
        @test rand(Random.MersenneTwister(1), LieAlgebra(C1); σ = 0.0) == 0
        # a number type gives the number that an array type gives with the same generator
        Y = rand(Random.MersenneTwister(1), LieAlgebra(C1), Array{ComplexF64, 0})
        @test rand(Random.MersenneTwister(1), LieAlgebra(C1), ComplexF64) === Y[]
        @test rand(LieAlgebra(C1), ComplexF64) isa ComplexF64

        properties[:Name] = "IsBit-representation of Points and Vectors"
        properties[:Mutating] = false
        properties[:Points] = [z1, z2, z3]
        properties[:Vectors] = [X1, X2, X3]
        LieGroups.Test.test_lie_group(C1, properties, expectations)
        # numbers in, numbers out: a zero-dimensional array is not equal to a number
        @test adjoint(C1, z2, X1) == X1
        @test hat(LieAlgebra(C1), [2.0], ComplexF64) == 2.0im
        # conjugation is the identity map on an Abelian group, so its Jacobian is 1
        @test jacobian_conjugate(C1, z2, z3) == ones(1, 1)
    end
    @testset "Real Circle" begin
        C2 = CircleGroup(Circle(ℝ))
        x1, x2, x3 = 1.0, -π, 0.0
        X1, X2, X3 = 1.0, 3.0, -123.0
        properties = Dict(
            :Name => "Array Points and Array Vectors",
            :Points => [fill(x1), fill(x2), fill(x3), [x1], [x2], [x3]],
            :Vectors => [fill(X1), fill(X2), fill(X3), [X1], [X2], [X3]],
            :Rng => Random.MersenneTwister(),
            :Mutating => true,
            :Functions => [
                compose,
                conjugate,
                diff_conjugate,
                diff_inv,
                diff_left_compose,
                diff_right_compose,
                exp,
                hat,
                inner,
                inv,
                inv_left_compose,
                inv_right_compose,
                is_flat,
                is_identity,
                lie_bracket,
                log,
                norm,
                rand,
                show,
                vee,
            ],
        )
        expectations = Dict(:repr => "CircleGroup(ℝ)", :is_flat => true, :conjugate_default => true)
        LieGroups.Test.test_lie_group(C2, properties, expectations)
        @test rand(LieAlgebra(C2)) isa Real
        @test rand(Random.MersenneTwister(1), LieAlgebra(C2); σ = 0.0) == 0
        @test rand(Random.MersenneTwister(1), LieAlgebra(C2), Float64) isa Float64
        @test rand(LieAlgebra(C2), Float64) isa Float64

        properties[:Name] = "IsBit-representation of Points and Vectors"
        properties[:Mutating] = false
        properties[:Points] = [x1, x2, x3]
        properties[:Vectors] = [X1, X2, X3]
        LieGroups.Test.test_lie_group(C2, properties, expectations)
        # numbers in, numbers out: a zero-dimensional array is not equal to a number
        @test adjoint(C2, x2, X1) == X1
        @test diff_right_compose(C2, x2, x3, X1) == X1
        @test hat(LieAlgebra(C2), [2.0], Float64) == 2.0
        @test jacobian_conjugate(C2, x2, x3) == ones(1, 1)

        @testset "Edge cases" begin
            @test compose(C2, 1.0, fill(1.0)) == 2.0
            @test compose(C2, fill(1.0), 1.0) == 2.0
            @test LieGroups.sym_rem(fill(Float64(π))) == fill(Float64(-π))
            a = -π + 0.1
            b = -0.2
            @test compose(C2, a, b) == LieGroups.sym_rem(a + b)
            @test compose(C2, fill(a), fill(b)) == fill(LieGroups.sym_rem(a + b))
            @test compose(C2, fill(a), b) == LieGroups.sym_rem(a + b)
            @test compose(C2, a, fill(b)) == LieGroups.sym_rem(a + b)
            @test compose(C2, [a], [b]) == [LieGroups.sym_rem(a + b)]
            @test compose(C2, [a], b) == [LieGroups.sym_rem(a + b)]
            c = [0.0]
            compose!(C2, c, a, b)
            @test c == [LieGroups.sym_rem(a + b)]
            compose!(C2, c, [a], b)
            @test c == [LieGroups.sym_rem(a + b)]
            compose!(C2, c, [a], [b])
            @test c == [LieGroups.sym_rem(a + b)]
            # inverting an array keeps the representative in [-π, π) as well
            @test inv(C2, fill(-π)) == fill(-π)
            @test inv!(C2, fill(0.0), fill(-π)) == fill(-π)
            # with the Identity as point the exponential map is the exponential function
            @test exp(C2, Identity(C2), 5.0) == exp(C2, 5.0)
            @test exp!(C2, [0.0], Identity(C2), [1.0]) == [1.0]
            # the representative lies in [-π, π) for every odd multiple of π
            @test exp(C2, 5π) == -π
            @test LieGroups.sym_rem(-3π) == -π
            @test exp(C2, π) == -π
            @test isapprox(exp(C2, big"4.0"), big"4.0" - 2 * big(π); atol = 1.0e-70)
        end
    end
    @testset "Planar Circle" begin
        C1 = CircleGroup(ℝ^2)
        z1, z2, z3 = [0.0, 1.0], [0.0, -1], [1.0, 0.0]
        X1, X2, X3 = [0.0, 1.0], [0.0, 0.0], [0.0, -2.0]
        properties = Dict(
            :Name => "Planar Circle",
            :Points => [z1, z2, z3],
            :Vectors => [X1, X2, X3],
            :Mutating => true,
            :Rng => Random.MersenneTwister(),
            :Functions => [
                compose,
                conjugate,
                diff_conjugate,
                diff_inv,
                diff_left_compose,
                diff_right_compose,
                exp,
                hat,
                inner,
                inv,
                inv_left_compose,
                inv_right_compose,
                is_flat,
                is_identity,
                lie_bracket,
                log,
                norm,
                rand,
                show,
                vee,
            ],
        )
        expectations = Dict(:repr => "CircleGroup(Sphere(1))", :is_flat => true, :conjugate_default => true)
        LieGroups.Test.test_lie_group(C1, properties, expectations)
        @test jacobian_conjugate(C1, z1, z2) == ones(1, 1)
        @test identity_element(C1) == [1.0, 0.0]
    end

    @testset "StaticArrays.jl specializations" begin
        C = CircleGroup(Circle(ℝ))
        a = LieGroups.get_vector_lie(
            LieAlgebra(C), SA[2.0], DefaultLieAlgebraOrthogonalBasis(), SVector{1}
        )
        # the Lie algebra is the real line, so the static form is a zero-dimensional array
        @test a === SArray{Tuple{}}((2.0,))
        @test is_point(LieAlgebra(C), a)
        @test hat(LieAlgebra(C), [2.0], SArray{Tuple{}, Float64, 0, 1}) === SArray{Tuple{}}((2.0,))
        @test compose(C, SA[0], SA[π]) == SA[-π]
    end

    @testset "issue #94" begin
        M = CircleGroup()
        @test inv(M, [1.0im]) == [-1.0im]
    end

    @testset "push forward and pull back" begin
        # the tangent vector of the manifold at g is the Lie algebra element turned by g
        C1 = CircleGroup()
        @test push_forward_tangent(C1, cis(0.4), 0.3im) ≈ 0.3im * cis(0.4)
        @test pull_back_tangent(C1, cis(0.4), 0.3im * cis(0.4)) ≈ 0.3im
        g1 = fill(cis(0.4))
        @test pull_back_tangent(C1, g1, push_forward_tangent(C1, g1, fill(0.3im))) ≈ fill(0.3im)
        C2 = CircleGroup(Circle(ℝ))
        @test push_forward_tangent(C2, 0.4, 0.3) == 0.3
        @test pull_back_tangent(C2, 0.4, 0.3) == 0.3
        C3 = CircleGroup(ℝ^2)
        g3 = [cos(0.4), sin(0.4)]
        @test push_forward_tangent(C3, g3, [0.0, 0.3]) ≈ [-0.3 * sin(0.4), 0.3 * cos(0.4)]
        @test pull_back_tangent(C3, g3, [-0.3 * sin(0.4), 0.3 * cos(0.4)]) ≈ [0.0, 0.3]
    end

    @testset "conjugate with the Identity" begin
        # c_g(e) = e, so the in-place variants write the identity element
        C1 = CircleGroup()
        @test conjugate!(C1, fill(0.0im), fill(1.0im), Identity(C1)) == fill(1.0 + 0.0im)
        C2 = CircleGroup(Circle(ℝ))
        @test conjugate!(C2, fill(3.0), fill(0.5), Identity(C2)) == fill(0.0)
    end

    @testset "injectivity radius" begin
        # exp is injective exactly on the open interval (-π, π) of the Lie algebra
        @test injectivity_radius(CircleGroup()) == π
        @test injectivity_radius(CircleGroup(ℝ)) == π
        @test injectivity_radius(CircleGroup(ℝ^2)) == π
    end
end
