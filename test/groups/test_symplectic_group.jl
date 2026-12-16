using LieGroups, Random, Test

@testset "The symplectic group" begin
    G = SymplecticGroup(2)
    # on Sp(2) points are the matrices [a b; c d] with ad-bc=1, here symmetric ones [a c; c b]
    g1 = [1.0 2.0; 2.0 5.0]
    g2 = [2.0 3.0; 3.0 5.0]
    g3 = [4.0 5.0; 5.0 6.5]
    # to be tangent at id we need [a b; c -a]
    X1 = [0.0 1.0; 1.0 0.0]
    X2 = [2.0 1.0; 1.0 -2.0]
    X3 = [1.0 2.0; 3.0 -1.0]
    properties = Dict(
        :Name => "The symplectic group",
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
            exp,
            #hat,
            identity_element,
            inv,
            inv_left_compose,
            inv_right_compose,
            is_identity,
            lie_bracket,
            log,
            rand,
            show,
            #vee,
        ],
    )
    expectations = Dict(
        :atols => Dict(rand => 1.0e-8, log => 1.0e-10), :repr => "SymplecticGroup(2, ℝ)"
    )
    LieGroups.Test.test_lie_group(G, properties, expectations)
    # the same tests with the size stored in a field
    properties[:Name] = "The symplectic group with parameter = :field"
    expectations[:repr] = "SymplecticGroup(2, ℝ; parameter=:field)"
    LieGroups.Test.test_lie_group(SymplecticGroup(2; parameter = :field), properties, expectations)
    # Test second show variant
    @test repr(SymplecticGroup(2; parameter = :field)) ==
        "SymplecticGroup(2, ℝ; parameter=:field)"
end
