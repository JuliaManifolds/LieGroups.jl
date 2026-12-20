using LieGroups, Test

@testset "Utility functions" begin
    # `log_safe!`
    Y = zeros(2, 2)
    # Neg eigenvalues not allowed neither Hermitian nor `triu` nor else
    @test_throws DomainError LieGroups.log_safe!(Y, [-1.0 0.0; 0.0 -1.0])
    @test_throws DomainError LieGroups.log_safe!(Y, [-1.0 1.0; 0.0 -1.0])
    @test_throws DomainError LieGroups.log_safe!(Y, [-1.0 1.0; 0.5 -1.0])
    # Check `triu` case is approx the same as normal log
    @test LieGroups.log_safe!(Y, [1.0 0.5; 0.0 1.0]) ≈ log([1.0 0.5; 0.0 1.0])
    # Check Schur `triu` case is approx the same as normal log
    @test LieGroups.log_safe!(Y, [1.0 0.5; 0.4 1.0]) ≈ log([1.0 0.5; 0.4 1.0])
    # Default: Complex, use log
    Y2 = zeros(ComplexF64, 2, 2)
    @test LieGroups.log_safe!(Y2, [1.0 0.5; 0.4 1.0im]) ≈ log([1.0 0.5; 0.4 1.0im])
    # Special cases of the safe `usinc`
    @test LieGroups.usinc_from_cos(-1.004) == 0
    @test LieGroups.usinc_from_cos(1.004) == 1.0
    # a set definition without a size
    @test LieGroups._tex(:SetDef, "x", "y") == raw"\{ x\ |\ y \}"
    # a glossary entry with a description stands for its symbol and keeps the description
    @test LieGroups._math(:SO) == LieGroups._math(:SO, :symbol) == raw"\mathrm{SO}"
    @test LieGroups._math(:SO, :description) == "the special orthogonal group"
    # accuracy near θ = 0, compared with the formula evaluated in BigFloat
    x = cos(1.0e-4)
    θ = acos(big(x))
    @test LieGroups.usinc_from_cos(x) ≈ sin(θ) / θ rtol = 4 * eps()
    # an isoclinic element of 𝔰𝔬(4): X^2 = -0.27I, so both angles are √0.27
    X = [0.0 -0.3 0.3 -0.3; 0.3 0.0 -0.3 -0.3; -0.3 0.3 0.0 -0.3; 0.3 0.3 0.3 0.0]
    @test all(LieGroups.angles_4d_skew_sym_matrix(X) .≈ sqrt(0.27))
end
