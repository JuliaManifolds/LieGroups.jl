using LieGroups, ManifoldsBase, Random, Test, RecursiveArrayTools

using LieGroups: MetricLieGroup
using Manifolds

struct CustomTranslationMetric <: ManifoldsBase.AbstractMetric end

function ManifoldsBase.exp!(
        ::MetricLieGroup{ℝ, AdditionGroupOperation, <:Euclidean, <:TranslationGroup, CustomTranslationMetric},
        q,
        p,
        X,
    )
    return q .= p .+ 2 .* X
end

@testset "MetricLieGroup: A metric decorator for LieGroups" begin

    @testset "Pass through with a dummy metric" begin
        SO2 = SpecialOrthogonalGroup(2)
        @test metric(SO2) === DefaultMetric()
        G = MetricLieGroup(SO2, LieGroups.Test.DummyMetric())
        @test metric(G) === LieGroups.Test.DummyMetric()
        @test base_lie_group(G) === SO2

        g1 = 1 / sqrt(2) * [1.0 1.0; -1.0 1.0]
        g2 = [0.0 -1.0; 1.0 0.0]
        g3 = [1.0 0.0; 0.0 1.0]
        X1, X2, X3 = [0.0 0.1; -0.1 0.0], [0.0 -0.2; 0.2 0.0], [0.0 0.0; 0.0 0.0]
        properties = Dict(
            :Name => "The special orthogonal group SO(2) with a dummy metric",
            :Points => [g1, g2, g3],
            :Vectors => [X1, X2, X3],
            :Rng => Random.MersenneTwister(),
            :Functions => [
                adjoint,
                compose,
                conjugate,
                diff_conjugate,
                diff_inv,
                diff_left_compose,
                diff_right_compose,
                identity_element,
                inv,
                inv_left_compose,
                inv_right_compose,
                is_identity,
                lie_bracket,
                rand,
                show,
            ],
        )
        expectations = Dict(:repr => "MetricLieGroup(SpecialOrthogonalGroup(2), LieGroups.Test.DummyMetric())")
        LieGroups.Test.test_lie_group(G, properties, expectations)
        # the same through a validation group, which admits every AbstractLieGroup
        LieGroups.Test.test_lie_group(ValidationLieGroup(G), properties, Dict())
        rm = BaseManifoldRetraction(ExponentialRetraction())
        @test retract(G, g2, X1, rm) == retract(SO2, g2, X1, rm)
        @test pull_back_tangent(G, g2, X1) == pull_back_tangent(SO2, g2, X1)
        # SO(2) is Abelian, so conjugation is the identity map
        @test jacobian_conjugate(G, g1, g2) ≈ ones(1, 1)
    end
    @testset "Passthrough for index access" begin
        SE2 = SpecialEuclideanGroup(2)
        se2 = LieAlgebra(SE2)
        G = MetricLieGroup(SE2, LieGroups.Test.DummyMetric())
        𝔤 = LieAlgebra(G)
        g = [1.0 0.0 2.0; 0.0 1.0 3.0; 0.0 0.0 1.0]
        X = [0.0 -0.1 0.5; 0.1 0.0 1.0; 0.0 0.0 0.0]
        @test g[SE2, :Rotation] === g[G, :Rotation]
        @test g[SE2, :Translation] === g[G, :Translation]
        @test X[se2, :Rotation] === X[𝔤, :Rotation]
        @test X[se2, :Translation] === X[𝔤, :Translation]
        gT = SpecialEuclideanMatrixPoint(g)
        XT = SpecialEuclideanMatrixTangentVector(X)
        @test gT[SE2, :Rotation] == gT[G, :Rotation]
        @test gT[SE2, :Translation] == gT[G, :Translation]
        @test XT[se2, :Rotation] == XT[𝔤, :Rotation]
        @test XT[se2, :Translation] == XT[𝔤, :Translation]
        # a typed vector of Lie groups that starts with a metric group
        @test AbstractLieGroup[G, SE2] == [G, SE2]
        @test Identity(G)[G, :Rotation] === Identity(SE2)[SE2, :Rotation]
    end
    @testset "An element of a type the group does not use is not in the Lie algebra" begin
        G = MetricLieGroup(SpecialOrthogonalGroup(2), LieGroups.Test.DummyMetric())
        @test !is_point(LieAlgebra(G), [1.0])
        @test is_point(LieAlgebra(G), [0.0 -1.0; 1.0 0.0])
    end
    @testset "Testing that correct defaults for metric functions are used" begin
        T2 = TranslationGroup(2)
        G = MetricLieGroup(T2, CustomTranslationMetric())
        p = [0.0, 2.0]
        X = [1.0, -2.0]
        @test exp(G, p, X) == [2.0, -2.0]
    end
end
