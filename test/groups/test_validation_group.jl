using LieGroups, Random, Test, ManifoldsBase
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
        :Functions => fcts,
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
        :Name => "ValidationLieGroup of TranslationGroup(3; field=ℝ)\n    * mode = :error\n",
        :diff_left_compose => X1,
        :diff_right_compose => X1,
        :lie_bracket => zero(X1),
    )
    LieGroups.Test.test_lie_group(VG, properties, expectations)
    @testset "Constructors and corner cases" begin
        # Constructor that does not also wrap the manifold
        @test ValidationLieGroup(G, false).lie_group isa TranslationGroup
        # the Lie algebra tangent vectors do not “double wrap”
        @test LieGroups.ValidationLieAlgebraTangentVector(vX1) === vX1
        # unwrap works also in ManifoldsBase
        ManifoldsBase.internal_value(vX1) === X1
        # coordinates to a Lie algebra element, allocating and in-place
        @test get_vector(LieAlgebra(VG), [1.0, 2.0, 3.0]) isa ValidationLieAlgebraTangentVector
        @test get_vector(LieAlgebra(VG), [1.0, 2.0, 3.0]).value == [1.0, 2.0, 3.0]
        Xd = ValidationLieAlgebraTangentVector(zeros(3))
        @test get_vector!(LieAlgebra(VG), Xd, [1.0, 2.0, 3.0]) === Xd
        @test Xd.value == [1.0, 2.0, 3.0]
        # non-typed default hat
        @test hat(LieAlgebra(VG), [1.0, 2.0, 3.0]).value == [1.0, 2.0, 3.0]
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
        @test is_vector(VG, Identity(VG), vX1)
        # fallback on Real fails here since X=2.0 is not a tangent vector
        @test_throws DomainError norm(LieAlgebra(VG), 2.0)
        # both arguments of the Lie bracket are validated
        @test_throws DomainError lie_bracket(LieAlgebra(VG), X1, [1.0, 2.0])
        @test_throws DomainError lie_bracket!(LieAlgebra(VG), zeros(3), X1, [1.0, 2.0])
        # Deactivate test
        VG2 = ValidationLieGroup(G; ignore_contexts = [:Input])
        @test norm(LieAlgebra(VG2), 2.0) isa Number
        # pass through
        @test representation_size(VG) == (3,)
        Y = zero_vector(LieAlgebra(VG))
        @test Y isa ValidationLieAlgebraTangentVector
        @test Y.value == zeros(3)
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
        @test_throws ErrorException LieGroup._msg(VG, "msg"; error = :error)
        # same with error
        @test_logs (:warn,) LieGroups._msg(VG, DomainError("msg"); error = :warn)
        @test_logs (:info,) LieGroups._msg(VG, DomainError("msg"); error = :info)
        @test LieGroups._msg(VG, DomainError("msg"); error = :nothing) === nothing
        @test_logs LieGroups._msg(VG, DomainError("msg"); error = :none)
        @test_throws DomainError LieGroups._msg(VG, DomainError("msg"); error = :error)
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
