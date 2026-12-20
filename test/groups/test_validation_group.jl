using LieGroups, Random, Test, ManifoldsBase, RecursiveArrayTools
using Manifolds: flat

@testset "Validation Lie group" begin
    G = TranslationGroup(3)
    g1, g2, g3 = [1.0, 0.0, 0.0], [0.0, 3.0, 0.0], [1.1, 1.2, 3.3]
    X1, X2, X3 = [0.0, 1.0, 0.0], [2.0, 0.0, 0.0], [0.1, 0.2, 0.3]
    VG = ValidationLieGroup(G)
    vg1, vg2, vg3 = ValidationMPoint.([g1, g2, g3])
    vX1, vX2, vX3 = ValidationLieAlgebraTangentVector.([X1, X2, X3])
    fcts = [
        adjoint,
        compose, conjugate,
        diff_conjugate, diff_inv, diff_left_compose, diff_right_compose,
        exp,
        hat,
        identity_element, inner, inv, inv_left_compose, inv_right_compose, is_identity,
        lie_bracket,
        jacobian_conjugate, jacobian_exp,
        log,
        rand,
        show,
        vee,
    ]
    properties = Dict(
        :Name => "Validation of Translation group",
        :Points => [g1, g2, g3],
        :Vectors => [X1, X2, X3],
        :Rng => Random.MersenneTwister(),
        # the suite's test of push-forward and pull-back needs plain points
        :Functions => [fcts..., push_forward_tangent, pull_back_tangent],
    )
    expectations = Dict(
        :repr => "ValidationLieGroup of TranslationGroup(3; field=ℝ)\n    * mode = :error\n",
        :diff_inv => -X1,
        :diff_left_compose => X1,
        :diff_right_compose => X1,
        :lie_bracket => zero(X1),
    )
    LieGroups.Test.test_lie_group(VG, properties, expectations)

    properties = Dict(
        :Name => "Validation of Translation group with types points/vectors",
        :Points => [vg1, vg2, vg3],
        :Vectors => [vX1, vX2, vX3],
        :Rng => Random.MersenneTwister(),
        :Functions => fcts,
    )
    expectations = Dict(
        :repr => "ValidationLieGroup of TranslationGroup(3; field=ℝ)\n    * mode = :error\n",
        :diff_left_compose => X1,
        :diff_right_compose => X1,
        :lie_bracket => zero(X1),
    )
    LieGroups.Test.test_lie_group(VG, properties, expectations)
    @testset "Constructors and corner cases" begin
        # the Lie group is stored as given
        @test ValidationLieGroup(G).lie_group === G
        # the ignored contexts are shown under the name of their field
        @test repr(ValidationLieGroup(G; ignore_contexts = [:Input])) ==
            "ValidationLieGroup of TranslationGroup(3; field=ℝ)\n    * mode = :error\n    * ignore_contexts = [:Input]\n"
        # the Lie algebra tangent vectors do not “double wrap”
        @test LieGroups.ValidationLieAlgebraTangentVector(vX1) === vX1
        # unwrap works also in ManifoldsBase
        @test ManifoldsBase.internal_value(vX1) === X1
        # coordinates to a Lie algebra element, allocating and in-place
        @test get_vector(LieAlgebra(VG), [1.0, 2.0, 3.0]) isa ValidationLieAlgebraTangentVector
        @test get_vector(LieAlgebra(VG), [1.0, 2.0, 3.0]).value == [1.0, 2.0, 3.0]
        Xd = ValidationLieAlgebraTangentVector(zeros(3))
        @test get_vector!(LieAlgebra(VG), Xd, [1.0, 2.0, 3.0]) === Xd
        @test Xd.value == [1.0, 2.0, 3.0]
        # non-typed default hat
        @test hat(LieAlgebra(VG), [1.0, 2.0, 3.0]).value == [1.0, 2.0, 3.0]
        # the in-place vee returns the coordinates
        c1 = zeros(3)
        @test vee!(LieAlgebra(VG), c1, X3) === c1
        @test c1 == X3
        # the coordinates of a translation are its entries
        @test get_coordinates(LieAlgebra(VG), vX3, DefaultLieAlgebraOrthogonalBasis()) == X3
        @test get_coordinates!(LieAlgebra(VG), zeros(3), vX3, DefaultLieAlgebraOrthogonalBasis()) == X3
        e = ones(3)
        # check inplace disambiguation
        @test identity_element!(VG, e) == zeros(3)
        # the in-place exponential map returns the point it computed
        h1 = zeros(3)
        @test exp!(VG, h1, g1, X1) === h1
        @test h1 == g1 + X1
        @test is_vector(VG, Identity(VG), X1)
        # Lie algebra results of allocating functions carry the Lie algebra wrapper
        @test diff_inv(VG, vg1, vX1) isa ValidationLieAlgebraTangentVector
        @test diff_inv(VG, vg1, vX1).value == -X1
        @test log(VG, vg1, vg2) isa ValidationLieAlgebraTangentVector
        @test log(VG, vg1, vg2).value == g2 - g1
        @test is_vector(VG, Identity(VG), vX1)
        # is_identity checks like is_point, reporting in the mode of the group
        @test is_identity(VG, zeros(3))
        @test is_identity(VG, [1.0e-9, 0.0, 0.0]; atol = 1.0e-8)
        @test_throws DomainError is_identity(VG, g1)
        @test !is_identity(VG, g1; error = :none)
        @test_throws DomainError is_identity(VG, Identity(MatrixMultiplicationGroupOperation()))
        # the in-place logarithm at the identity returns its argument
        X4 = ones(3)
        @test log!(VG, X4, Identity(VG)) === X4
        @test X4 == zeros(3)
        # fallback on Real fails here since X=2.0 is not a tangent vector
        @test_throws DomainError norm(LieAlgebra(VG), 2.0)
        # both arguments of the Lie bracket are validated
        @test_throws DomainError lie_bracket(LieAlgebra(VG), X1, [1.0, 2.0])
        @test_throws DomainError lie_bracket!(LieAlgebra(VG), zeros(3), X1, [1.0, 2.0])
        # Deactivate test
        VG2 = ValidationLieGroup(G; ignore_contexts = [:Input])
        # a single context is stored as a vector and acts like it
        VG3 = ValidationLieGroup(G; ignore_contexts = :Input)
        @test VG3.ignore_contexts == [:Input]
        @test norm(LieAlgebra(VG3), 2.0) == norm(LieAlgebra(VG2), 2.0)
        @test norm(LieAlgebra(VG2), 2.0) isa Number
        # the result of the in-place logarithm is checked as an output
        @test_throws DomainError log!(VG2, zeros(2), [1.0, 2.0])
        @test_throws DomainError log!(VG2, zeros(2), [1.0, 2.0], [0.0, 1.0])
        # pass through
        @test representation_size(VG) == (3,)
        # rand accepts a wrapped base point and passes σ to rand only
        @test is_point(LieAlgebra(G), rand(VG; vector_at = vg1))
        SO3 = SpecialOrthogonalGroup(3)
        VS = ValidationLieGroup(SO3)
        @test is_point(SO3, rand(Random.MersenneTwister(1), VS; σ = 0.5))
        @test is_point(SO3, rand!(VS, zeros(3, 3); σ = 0.5))
        # rand passes σ on only when it was given: a product group takes none, a given one arrives
        VP = ValidationLieGroup(SO3 × TranslationGroup(3))
        @test is_point(VP, rand(VP))
        @test is_point(VP, rand!(VP, rand(VP)))
        @test rand(Random.Xoshiro(1), VG; σ = 0.5) ≈ 0.5 * rand(Random.Xoshiro(1), VG)
        # every form of rand returns what the wrapped group returns
        SE3 = SpecialEuclideanGroup(3)
        VSE = ValidationLieGroup(SE3)
        @test rand(Random.Xoshiro(1), VSE) == rand(Random.Xoshiro(1), SE3)
        @test rand(Random.Xoshiro(1), VSE, Matrix{Float64}) == rand(Random.Xoshiro(1), SE3, Matrix{Float64})
        @test rand(VSE, Matrix{Float64}) isa Matrix{Float64}
        C = CircleGroup()
        VC = ValidationLieGroup(C)
        @test rand(Random.Xoshiro(1), LieAlgebra(VC)).value == rand(Random.Xoshiro(1), LieAlgebra(C))
        @test rand(Random.Xoshiro(1), LieAlgebra(VC), ComplexF64) == rand(Random.Xoshiro(1), LieAlgebra(C), ComplexF64)
        @test rand(LieAlgebra(VC)) isa ValidationLieAlgebraTangentVector{ComplexF64}
        @test rand(LieAlgebra(VC), ComplexF64) isa ComplexF64
        Y = zero_vector(LieAlgebra(VG))
        @test Y isa ValidationLieAlgebraTangentVector
        @test Y.value == zeros(3)
        # the in-place zero vector overwrites its argument
        X5 = [1.0, 2.0, 3.0]
        @test zero_vector!(LieAlgebra(VG), X5) === X5
        @test X5 == zeros(3)
        # the inner product of the wrapped Lie algebra: tr(ΩᵀΩ) for rotations,
        # tr(ΩᵀΩ) + |v|² for rigid motions
        VR = ValidationLieGroup(SpecialOrthogonalGroup(2))
        R1 = ValidationLieAlgebraTangentVector([0.0 -0.3; 0.3 0.0])
        @test inner(LieAlgebra(VR), R1, R1) ≈ 0.18
        VE = ValidationLieGroup(SpecialEuclideanGroup(2))
        E1 = ValidationLieAlgebraTangentVector([0.0 -0.3 1.0; 0.3 0.0 2.0; 0.0 0.0 0.0])
        @test inner(LieAlgebra(VE), E1, E1) ≈ 5.18
    end
    @testset "_msg defaults w/strings" begin
        @test_logs (:warn, "msg") LieGroups._msg(VG, "msg"; error = :warn)
        @test_logs (:info, "msg") LieGroups._msg(VG, "msg"; error = :info)
        @test LieGroups._msg(VG, "msg"; error = :nothing) === nothing
        @test_logs LieGroups._msg(VG, "msg"; error = :none)
        @test_throws ErrorException("msg") LieGroups._msg(VG, "msg"; error = :error)
        # same with error
        @test_logs (:warn,) LieGroups._msg(VG, DomainError("msg"); error = :warn)
        @test_logs (:info,) LieGroups._msg(VG, DomainError("msg"); error = :info)
        @test LieGroups._msg(VG, DomainError("msg"); error = :nothing) === nothing
        @test_logs LieGroups._msg(VG, DomainError("msg"); error = :none)
        @test_throws DomainError LieGroups._msg(VG, DomainError("msg"); error = :error)
    end
    @testset "Retractions through the underlying manifold" begin
        # on the translations both maps are the identity, so these are exp and log
        m = BaseManifoldRetraction(ExponentialRetraction())
        @test retract(VG, g1, X1, m) == g1 + X1
        mi = BaseManifoldInverseRetraction(LogarithmicInverseRetraction())
        @test inverse_retract(VG, g1, g1 + X1, mi).value == X1
    end
    @testset "_vlc responses when to exclude certain functions or contexts" begin
        VG1 = ValidationLieGroup(G; ignore_functions = Dict(exp => :All))
        VG2 = ValidationLieGroup(G; ignore_functions = Dict(exp => :Input))
        VG3 = ValidationLieGroup(G; ignore_contexts = [:Input])
        # VG1: checks disabled for all of exp
        @test !LieGroups._vLc(VG1, exp, :Input)
        @test !LieGroups._vLc(VG1, exp, :Output)
        # but others are not
        @test LieGroups._vLc(VG1, log, :Input)
        @test LieGroups._vLc(VG1, log, :Output)
        @test LieGroups._vLc(VG1, nothing, :Output)
        # VG2: checks disabled for input of exp, but not :Output
        @test !LieGroups._vLc(VG2, exp, :Input)
        @test LieGroups._vLc(VG2, exp, :Output)
        # VG3: checks disabled for all Inputs
        @test !LieGroups._vLc(VG3, exp, :Input)
        @test LieGroups._vLc(VG3, exp, :Output)
        @test !LieGroups._vLc(VG3, log, :Input)
        @test LieGroups._vLc(VG3, log, :Output)
        @test LieGroups._vLc(VG3, log, (:Output, :Point))
        @test !LieGroups._vLc(VG3, log, (:Output, :Input))
        @test LieGroups._vLc(VG3, nothing, :Output)
        # generic fallbacks
        @test LieGroups._vLc(:a, :b)
        @test !LieGroups._vLc((:a, :b), :b)
        @test LieGroups._vLc((:a, :c), :b)
    end
    @testset "isapprox passthrough" begin
        e = Identity(G)
        e2 = Identity(LieGroups.MatrixMultiplicationGroupOperation)
        @test !isapprox(VG, e2, e)
        @test !isapprox(VG, e, e2)
        @test isapprox(VG, e, e)
        # cotangent vectors of Manifolds.jl reach its method without an ambiguity
        @test isapprox(VG, flat(VG, g1, X1), flat(VG, g1, X1))
        @test !isapprox(VG, flat(VG, g1, X1), flat(VG, g1, X2))
        @test isapprox(LieAlgebra(VG), flat(LieAlgebra(VG), X1, X1), flat(LieAlgebra(VG), X1, X1))
        @test !isapprox(LieAlgebra(VG), flat(LieAlgebra(VG), X1, X1), flat(LieAlgebra(VG), X1, X2))
        @test_throws DomainError isapprox(VG, e2, e2)
        @test_throws DomainError isapprox(VG, e2, g1)
        @test_throws DomainError isapprox(VG, g1, e2)
        # on a Lie algebra whose check compares matrices
        VS = ValidationLieGroup(SpecialOrthogonalGroup(3))
        Xs = [0.0 -0.3 0.2; 0.3 0.0 -0.1; -0.2 0.1 0.0]
        @test isapprox(LieAlgebra(VS), Xs, Xs)
        @test !isapprox(LieAlgebra(VS), Xs, 2 .* Xs)
        # the check follows the mode of the validation group
        @test_throws DomainError isapprox(LieAlgebra(VG), [1.0, 2.0], [1.0, 2.0])
    end
    @testset "is_flat and injectivity_radius passthrough" begin
        # SE(2) is flat, SE(3) is not, the Heisenberg exponential is a diffeomorphism
        @test is_flat(ValidationLieGroup(SpecialEuclideanGroup(2)))
        @test !is_flat(ValidationLieGroup(SpecialEuclideanGroup(3)))
        @test injectivity_radius(ValidationLieGroup(HeisenbergGroup(1))) == Inf
    end
    @testset "Jacobian of the conjugation in a given basis" begin
        SO3 = SpecialOrthogonalGroup(3)
        VS = ValidationLieGroup(SO3)
        𝔰 = LieAlgebra(SO3)
        # the orthonormal basis of the Lie algebra with its first two vectors swapped
        E = [hat(𝔰, [0.0, 1.0, 0.0]), hat(𝔰, [1.0, 0.0, 0.0]), hat(𝔰, [0.0, 0.0, 1.0])]
        B = CachedBasis(DefaultOrthonormalBasis(), E ./ sqrt(2))
        # conjugation by a quarter turn about the z-axis is Ad(g) = [0 -1 0; 1 0 0; 0 0 1]
        # in the default basis; swapping the first two basis vectors swaps rows and columns
        g = [0.0 -1.0 0.0; 1.0 0.0 0.0; 0.0 0.0 1.0]
        J = [0.0 1.0 0.0; -1.0 0.0 0.0; 0.0 0.0 1.0]
        @test jacobian_conjugate(VS, g, g, B) ≈ J
        @test jacobian_conjugate(VS, g, g, B; X = zeros(3, 3)) ≈ J
        @test jacobian_conjugate!(VS, zeros(3, 3), g, g, B; X = zeros(3, 3)) ≈ J
    end
end
