using LieGroups, Random, Test
using ManifoldsBase: ℂ, ℝ, is_flat
using Manifolds: Circle, Sphere
using StaticArrays

@testset "The Circle group" begin
    @testset "Complex Circle" begin
        C1 = CircleGroup()
        z1, z2, z3 = 1.0, 1.0im, -1.0im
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
        expectations = Dict(:repr => "CircleGroup()", :is_flat => true)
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
        # conjugation is the identity map on an Abelian group, so its Jacobian is 1
        @test jacobian_conjugate(C1, z2, z3) == ones(1, 1)
    end
    @testset "Real Circle" begin
        C2 = CircleGroup(Circle(ℝ))
        x1, x2, x3 = 0.0, 1.0, -π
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
                inv,
                inv_left_compose,
                inv_right_compose,
                is_flat,
                is_identity,
                lie_bracket,
                log,
                rand,
                show,
                vee,
            ],
        )
        expectations = Dict(:repr => "CircleGroup(ℝ)", :is_flat => true)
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
            @test compose(C2, [a], [b]) == [LieGroups.sym_rem(a + b)]
            c = [0.0]
            compose!(C2, c, a, b)
            @test c == [LieGroups.sym_rem(a + b)]
            compose!(C2, c, [a], b)
            @test c == [LieGroups.sym_rem(a + b)]
            compose!(C2, c, [a], [b])
            @test c == [LieGroups.sym_rem(a + b)]
        end
    end
    @testset "Planar Circle" begin
        C1 = CircleGroup(ℝ^2)
        z1, z2, z3 = [1.0, 0.0], [0.0, 1.0], [0.0, -1]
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
                inv,
                inv_left_compose,
                inv_right_compose,
                is_flat,
                is_identity,
                lie_bracket,
                log,
                rand,
                show,
                vee,
            ],
        )
        expectations = Dict(:repr => "CircleGroup(Sphere(1))", :is_flat => true)
        LieGroups.Test.test_lie_group(C1, properties, expectations)
        @test jacobian_conjugate(C1, z1, z2) == ones(1, 1)
        @test identity_element(C1) == [1.0, 0.0]
    end

    @testset "StaticArrays.jl specializations" begin
        C = CircleGroup(Circle(ℝ))
        a = LieGroups.get_vector_lie(
            LieAlgebra(C), SA[2.0], DefaultLieAlgebraOrthogonalBasis(), SVector{1}
        )
        @test a === SA[2.0]
        @test compose(C, SA[0], SA[π]) == SA[-π]
    end

    @testset "issue #94" begin
        M = CircleGroup()
        @test inv(M, [1.0im]) == [-1.0im]
    end

    @testset "injectivity radius" begin
        # exp is injective exactly on the open interval (-π, π) of the Lie algebra
        @test injectivity_radius(CircleGroup()) == π
        @test injectivity_radius(CircleGroup(ℝ)) == π
        @test injectivity_radius(CircleGroup(ℝ^2)) == π
    end
end
