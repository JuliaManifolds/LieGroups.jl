# Changelog

All notable Changes to the Julia package `LieGroups.jl` will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.1.13] 2026-12-20

Most of this version is based on an LLM-based code analysis, so the following list is also
a bit long-ish to cover all detail.

### Added

* [DocumenterCodeBlocks.jl](https://fredrikekre.github.io/DocumenterCodeBlocks.jl/stable/) plugin added to the documentation
* [DocumenterLandingPage.jl](https://csvance.github.io/DocumenterLandingPage.jl/) enhances the start page with a short teaser for the package now.
* `GeneralLinearGroup(n, field)` with the field as second positional argument.
* `push_forward_tangent` and `pull_back_tangent` for `ProductLieGroup` and `PowerLieGroup`.
* `is_flat` and `injectivity_radius` for `ProductLieGroup`, `PowerLieGroup`, and `ValidationLieGroup`, computed from the factors or the wrapped Lie group.
* `push_forward_tangent` and `pull_back_tangent` for `OrthogonalGroup`, `UnitaryGroup` and `SpecialUnitaryGroup`.
* `injectivity_radius` for the `TranslationGroup` and the three representations of the `CircleGroup`.
* `is_flat` for the `TranslationGroup` and the three representations of the `CircleGroup`.
* `diff_conjugate` on the `SpecialGalileanGroup`. With it `adjoint` and `jacobian_conjugate` work there.
* `LieGroups.Test.test_inv_compose` tests aliased input, controlled by a `test_aliased` keyword.
* `diff_conjugate` and `diff_inv` on the `SpecialEuclideanGroup`. With them `adjoint` and `jacobian_conjugate` work there.
* `diff_apply` and `diff_apply!` for `LeftMultiplicationGroupAction`.
* `diff_group_apply` and `diff_group_apply!` at the identity for row-wise left multiplication.
* `LieGroups.Test.test_conjugate` tests aliased input, controlled by a `test_aliased` keyword.
* `LieGroups.Test.test_lie_group` checks that all given points and vectors are valid.
* the test suite runs [JET.jl](https://github.com/aviatesk/JET.jl) on the whole package and both extensions, in its own environment `test/jet` and its own CI job, on released Julia versions from 1.12 on.

### Changed

* `LieGroups.Test.test_inv` also checks `inv!` with the identity element given as an array.
* `LieGroups.Test.test_identity(G)` is renamed to `LieGroups.Test.test_is_identity(G)`, after the function `is_identity` it tests. The old name is deprecated and still works.
* the documentation glossary uses [Glossaries.jl](https://github.com/JuliaManifolds/Glossaries.jl), as in Manopt.jl.

### Fixed

* `push_forward_tangent` works on Lie groups with an `AdditionGroupOperation`, such as the `TranslationGroup`.
* `identity_element(G, T)` for the `AbelianMultiplicationGroupOperation` accepts zero-dimensional array types `T`.
* `identity_element(G, T)` for the `AdditionGroupOperation` returns an array with the element type of `T`.
* `Identity(MatrixMultiplicationGroupOperation()) * v` returns `v` for a vector `v`, so the in-place `apply!` of the `LeftMultiplicationGroupAction` accepts the `Identity`.
* `push_forward_tangent` and `pull_back_tangent` on a `MetricLieGroup` call the wrapped Lie group.
* `jacobian_conjugate` allocates on a `MetricLieGroup`.
* The index access `g[G, i]` on a `MetricLieGroup` is defined for arrays, `AbstractManifoldPoint`s, and the `Identity`, and `X[𝔤, i]` on its Lie algebra for arrays and `AbstractTangentVector`s, which resolves ambiguities with other `getindex` methods.
* A `PowerLieGroup` in the default array representation, for example `SpecialOrthogonalGroup(3)^2`, and a nested power of a Lie group without a representation size, for example of `SpecialEuclideanGroup(2)`, compute `compose`, `inv`, `exp`, `log`, `identity_element`, and the other element-wise functions on each factor.
* The in-place functions of a `PowerLieGroup` accept the `Identity` as a group element, for example `exp!(G, h, Identity(G), X)` and `log!(G, X, Identity(G), h)`.
* `hat`, `vee`, `get_vector`, and `get_coordinates` on the Lie algebra of a `PowerLieGroup` use the Lie algebra basis of each factor.
* `G^(args...)` of a Lie group `G` now also works for tuples of integers.
* `diff_left_compose!` and `diff_right_compose!` on a `PowerLieGroup` pass the identity of the single Lie group at the `Identity`.
* `show` of a `PowerLieGroup` fixed.
* `exp`, `exp!`, and `log!` on the `HeisenbergGroup` accept the `Identity` as a point.
* `exp!` and `log!` on the `HeisenbergGroup` are correct when the output shares memory with an input.
* `hat!` and `get_vector!` on the Lie algebra of the `SpecialEuclideanGroup` set the last row of the matrix to zero.
* `show` of a semidirect product Lie group prints its `action_on` keyword.
* `conjugate!`, `exp!`, and `log!` on a `ProductLieGroup` accept the `Identity` as a group element.
* `show` of a `ProductLieGroup` prints its factor Lie groups.
* `check_size` on a `ProductLieGroup` returns a `DomainError` for the `Identity` of another group operation.
* `exp` on `OrthogonalGroup(2)` and `SpecialOrthogonalGroup(2)` for static matrices fixed to the formula used in the default implementation.
* `log` on `OrthogonalGroup(3)` throws a `DomainError` for a matrix with negative determinant.
* `log` on `OrthogonalGroup(3)` and `SpecialOrthogonalGroup(3)` fixed for rotation angles close to π.
* `log` on `OrthogonalGroup(4)` and `SpecialOrthogonalGroup(4)` fixed for rotations in one plane by an angle close to π.
* `jacobian_exp` works on `OrthogonalGroup(2)` and `OrthogonalGroup(3)`.
* `exp` on `SpecialOrthogonalGroup(4)` and `OrthogonalGroup(4)` works for Lie algebra elements with two equal rotation angles.
* `exp!` on `OrthogonalGroup(3)` and `SpecialOrthogonalGroup(3)` accepts an output that shares memory with the Lie algebra element.
* `exp` on `OrthogonalGroup(3)` and `SpecialOrthogonalGroup(3)` keeps the precision of `BigFloat` and is finite for tiny rotation angles.
* `show` of `OrthogonalGroup`, `SpecialOrthogonalGroup`, and `SpecialUnitaryGroup` prints `parameter=:field` when the size is stored in a field.
* `jacobian_exp` on `SpecialOrthogonalGroup(3)` is accurate to machine precision also for small rotation angles.
* `log` on `SpecialOrthogonalGroup(3)` and `OrthogonalGroup(3)` is accurate to machine precision for small rotation angles.
* `log!(G, X, g, h)` returns `X`.
* `vector_transport_to` with a `BaseManifoldVectorTransportMethod` returns the transported vector, pulled back to the Lie algebra at the target point.
* `conjugate!`, `inv_left_compose!`, and `inv_right_compose!` are correct when the output shares memory with an input.
* `get_vector(G, Identity(G), c, B)` returns the Lie algebra vector with coordinates `c`.
* `is_vector(G, Identity(G), X, true)` checks `X` on the Lie algebra like `is_vector(G, Identity(G), X)`.
* `show` of `TranslationGroup` and `GeneralLinearGroup` prints `parameter=:field` when the size is stored in a field.
* `identity_element` and `hat` on the `SpecialGalileanGroup` accept the type `ArrayPartition` and return the nested representation.
* `log!` on `SpecialGalileanGroup(3)` is correct when the result shares memory with the group element.
* `identity_element(SpecialGalileanGroup(n), StaticArray)` returns the identity of dimension `n`.
* `lie_bracket!` on `SpecialGalileanGroup(3)` and on the `SpecialEuclideanGroup` in `ArrayPartition` form is correct when the result shares memory with an argument.
* The `RotationBoostAction` accepts the `Identity` as group element.
* The `RotationBoostAction` accepts elements of `SpecialOrthogonalGroup(n) ⋉ TranslationGroup(n)` in matrix form.
* `show` of `SpecialGalileanGroup(n)` prints `SpecialGalileanGroup(n)`.
* The allocating `exp`, `log`, and `inv` on the `SpecialGalileanGroup` return the array types of their argument.
* `exp` and `log` on `SpecialGalileanGroup(3)` are accurate for small rotation angles and keep the element type of their argument.
* `hat` on `SpecialGalileanGroup(3)` returns the requested array type for static and for ordinary coordinates.
* `jacobian_conjugate` on a Lie group with an Abelian operation, such as the `CircleGroup`, returns the identity matrix.
* The allocating functions accept the `Identity` as a point, for example `exp(G, Identity(G), X)`, `log(G, g, Identity(G))`, and `adjoint(G, Identity(G), X)`.
* `is_point` on a Lie group and on its Lie algebra also checks the element in the embedding of the underlying manifold. For example a complex matrix is no point of `GeneralLinearGroup(2)`.
* The six method ambiguities of `isapprox` between Manifolds.jl and a Lie group, a `ValidationLieGroup`, and its Lie algebra are resolved.
* `rand` on the Lie algebra of the complex and the real `CircleGroup` returns a number, also when a number type is requested.
* `jacobian_conjugate` accepts the keyword `X` like `jacobian_conjugate!`.
* `jacobian_exp` on a Lie group that does not implement it throws a `MethodError`.
* `jacobian_exp!(G, J, X)` uses the default basis `DefaultLieAlgebraOrthogonalBasis()`.
* `sym_rem` and `exp` on the real `CircleGroup` return a representative in `[-π, π)` for every angle, keep the precision of `BigFloat`, and accept `π`.
* `conjugate` and `conjugate!` on the `CircleGroup` and for the `AbelianMultiplicationGroupOperation` return `h`, since ``c_g(h) = h`` on an Abelian group.
* `exp(G, Identity(G), X)` and `exp!(G, h, Identity(G), X)` on the real `CircleGroup` return the Lie group exponential of `X`.
* `push_forward_tangent` and `pull_back_tangent` work on the three representations of the `CircleGroup`.
* `adjoint` on the complex and the real `CircleGroup`, `diff_right_compose` on the real `CircleGroup`, and `adjoint`, `diff_conjugate`, `diff_left_compose`, `diff_right_compose`, `inv_left_compose`, `inv_right_compose`, and `lie_bracket` on `UnitaryGroup(1, ℍ)` return a number for numbers; `hat` and `get_vector` on the Lie algebra of the complex and the real `CircleGroup` return a number when a number type is requested.
* `hat` and `get_vector` on the Lie algebra of the real `CircleGroup` return a zero-dimensional static array for a static array type.
* `inv` and `inv!` of an array point on the real `CircleGroup` return a representative in `[-π, π)`.
* `inv_left_compose!` and `inv_right_compose!` on the planar `CircleGroup` are correct when the output shares memory with an input.
* `rand` and `rand!` on a `LieAlgebra` accept the keyword `σ`, and `rand(𝔤, n)` returns `n` Lie algebra elements in the representation of the group.
* `is_point(𝔤, X, true)` on a `LieAlgebra` throws for an invalid `X`, as on a manifold, and `is_point` returns `false` for a value of a type without an identity element of the Lie group, or reports it according to `error`.
* `get_vector` and `get_vector!` on a Lie group accept coordinates without a point, as documented, and return the element of the Lie algebra.
* `inner` on a `LieAlgebra` falls back to the inner product of the underlying manifold at the identity element.
* `exp!` and `log!` on `SpecialEuclideanGroup(2)` and `SpecialEuclideanGroup(3)`, and `exp!` on `SpecialGalileanGroup(3)`, are correct when the output shares memory with the input.
* `hat` and `get_vector` in the `DefaultLieAlgebraOrthogonalBasis` keep an element type of the coordinates that is wider than that of the group, for example `BigFloat`.
* `log` on `SpecialEuclideanGroup(3)` fixed for rotations by π and for rotation angles close to π.
* The action of the `SpecialEuclideanGroup` on `Euclidean` accepts all point representations and the `Identity`, and `apply!` and `diff_apply!` may write into their input.
* `apply` of `ColumnwiseGroupAction(LeftMultiplicationGroupAction())` with a `SpecialEuclideanGroup` moves each column by the rotation and the translation.
* `log` on `SpecialEuclideanGroup` throws a `DomainError` at a rotation by π, where the logarithm is not unique, instead of an `InexactError`.
* `diff_left_compose!` on the `SpecialEuclideanGroup` accepts the `Identity` as its second point.
* `show` of the `SpecialEuclideanGroup` prints `parameter=:field` for the field variant.
* `zero_vector!` on the Lie algebra of the `SpecialEuclideanGroup` accepts a `SpecialEuclideanMatrixTangentVector` and a `SpecialEuclideanProductTangentVector`.
* `exp` and `log` on the `SpecialEuclideanGroup` accept `ArrayPartition` elements in every dimension and with `parameter=:field`.
* `g[G, i]` with an integer `i` on the `SpecialEuclideanGroup` and its Lie algebra returns the `i`-th factor also for matrices, the point and tangent vector types, and the `Identity`.
* `jacobian_exp` on `SpecialEuclideanGroup(2)` keeps its accuracy for rotation angles just above 10⁻⁴.
* `jacobian_exp` on `SpecialEuclideanGroup(3)` uses the correct small-angle expansion and keeps its accuracy for rotation angles around 10⁻⁴.
* `exp` on `SpecialEuclideanGroup(2)` and `SpecialEuclideanGroup(3)` keeps full precision for small rotation angles, keeps the precision of `BigFloat`, and is finite for tiny rotation angles.
* `exp!(G, h, g, X)` on a `ValidationLieGroup` returns `h`.
* `get_coordinates` and `get_coordinates!` on the Lie algebra of a `ValidationLieGroup` accept wrapped Lie algebra elements.
* `get_vector` and `get_vector!` on the Lie algebra of a `ValidationLieGroup` accept, check and return wrapped Lie algebra elements.
* `inner` on the Lie algebra of a `ValidationLieGroup` validates its arguments and returns the inner product of the wrapped Lie group.
* `isapprox` on the Lie algebra of a `ValidationLieGroup` works for every group and respects the mode and the ignored contexts.
* `jacobian_conjugate` and `jacobian_conjugate!` on a `ValidationLieGroup` use the given basis and accept the keyword `X`.
* `jacobian_exp` and `jacobian_exp!` work on a `ValidationLieGroup`.
* `lie_bracket` and `lie_bracket!` on a `ValidationLieGroup` check both arguments and the result.
* `vee!` on the Lie algebra of a `ValidationLieGroup` returns the coordinates it filled.
* `zero_vector!` on the Lie algebra of a `ValidationLieGroup` overwrites and returns its argument.
* `rand` and `rand!` on a `ValidationLieGroup` accept the keyword `σ` and a wrapped `vector_at`.
* `log!` on a `ValidationLieGroup` checks its result as an output.
* `diff_inv` and `log(G, g, h)` on a `ValidationLieGroup` return a `ValidationLieAlgebraTangentVector`.
* `pull_back_tangent`, `push_forward_tangent`, and the retractions, inverse retractions, and vector transports through the underlying manifold work on a `ValidationLieGroup`.
* `log!(G, X, e)` on a `ValidationLieGroup` returns `X`.
* `ValidationLieGroup` accepts a single `Symbol` for `ignore_contexts`.
* `is_identity` on a `ValidationLieGroup` takes the keywords of `is_point`, passes the others on, and reports a point that is not the identity in the mode of the group.
* `ValidationLieGroup` accepts every `AbstractLieGroup`, for example a `MetricLieGroup`.
* The `ValidationLieGroup` constructor no longer builds a `ValidationManifold` it never used, and its argument `check_manifold` is removed.
* `apply` and `apply!` of an `AdditionGroupAction` accept the `Identity`.
* `InverseRightGroupOperationAction` now applies `g` to `h` as `h ∘ inv(g)`.
* Row-wise left multiplication agrees with `apply!` for complex matrices.
* Row-wise and column-wise actions now support other inner actions that implement `apply!` on the corresponding slices.
* `AdditionGroupAction` and `RotationAroundAxisAction` now accept the identity element.
* `diff_group_apply` at the identity no longer defaults to `Float64`.
* `show` for `GroupOperationAction` now prints the action type as a positional argument.
* `LieGroups.Test.test_lie_group` applies a tolerance given for `inv` in `:atols` to the test of `inv` only.
* `LieGroups.Test.test_lie_group` compares the norm with the expectation `:norm`.
* `LieGroups.Test.test_compose` checks that composing with the identity returns the other argument.
* `LieGroups.Test.test_diff_group_apply` checks the differential as a tangent vector of the manifold the group acts on and takes an `atol` keyword that `LieGroups.Test.test_group_action` fills from `:atol`.
* `LieGroups.Test.test_group_action` passes the expectation `:atol` to `test_apply` and `test_diff_apply`, which take an `atol` keyword.
* `rand` on a `ValidationLieGroup` and on its Lie algebra asks the wrapped Lie group also when called with a random number generator or a type: it returns a matrix on the `SpecialEuclideanGroup` and works on the Lie algebra of the `CircleGroup`.
* `get_vector(G, g, c, B)` accounts for the coordinate scalar type when inferring the tangent vector type from an array point.
* `get_vector` and `get_coordinates` support homogeneous matrices on `SpecialEuclideanGroup` with `DefaultOrthogonalBasis` and `DefaultOrthonormalBasis`.

## [0.1.12] 2026-08-24

### Added

* `jacobian_exp` for the `TranslationGroup` (identity), the `SpecialEuclideanGroup` in both variants and dimensions 2 and 3, and the `SpecialGalileanGroup(3)` (closed form from Kelly, arXiv:2312.07555, section 8). All closed forms fall back to numerically robust expansions near zero rotation angles.
* `jacobian_exp` for a (direct) `ProductLieGroup`, assembled block-diagonally from the `jacobian_exp` of its factors.

### Changed

* `jacobian_exp(G, g, X, b)` and `jacobian_exp!(G, J, g, X, b)` no longer take the base point `g`, since the Jacobian of the group exponential map does not depend on it: use `jacobian_exp(G, X, b)` and `jacobian_exp!(G, J, X, b)` instead. The old signatures are deprecated and still work.

### Fixed

* Fixed ambiguities with `ZeroVector` and `Identity{AdditionGroupOperation}` in addition operations. `ZeroVector` was introduced in ManifoldsBase v2.5.

## [0.1.11] 2026-05-05

### Added

* Compatibility with `RecursiveArrayTools.jl` v4.

### Fixed

* Fixed allocations in the `SpecialEuclideanGroup` constructor.

## [0.1.10] 2026-04-18

### Fixed

* Fixed `inv(CircleGroup(), [1.0])` (#94) to return the correct result instead of throwing an error.

### Added

* There is now a [JuliaCon proceedings paper](https://doi.org/10.21105/jcon.00195) about `LieGroups.jl`, see the citation in the Readme.md.
* add a link to the JuliaCon 2025 presentation video to the Readme.md

## [0.1.9] 2025-11-27

### Changed

* the formerly internal `LieGroupsTestSuite` module inside tests is now available as `LieGroups.Test` as soon as `Test.jl` is loaded.
* refactored the Project.toml to use a `[workspace]`
* moved the test dependencies into a separate `test/Project.toml`

## [0.1.8] 2025-10-31

### Added

* a `MetricLieGroup` as a meta type to be able to change the metric imposed on the Lie algebra and its effects e.g. on the coordinates, inner product and the exponential and logarithmic map.
* `diff_left_compose` and `diff_right_compose` for the special Euclidean group.
* `submanifold_components` now works with `Identity{<:ProductGroupOperation}`.
* `zero_vector(G, Identity(G))` returns the zero vector in default representation.

### Fixed

* fixed the contributing.md to mention runic as the code formatter.
* `diff_left_compose` correctly allocates when `g` is `Identity`.
* `init_constants!` fixed for `SpecialEuclideanMatrixTangentVector` and `SpecialEuclideanMatrixPoint`.

## [0.1.7] 2025-10-28

### Added

* `NestedPowerRepresentation` and `NestedReplacingPowerRepresentation` are now re-exported from `ManifoldsBase.jl`.
* `getindex` access to parts of a point of tangent vector represented by a matrix with `:Rotation` and `:Translation` as indices. For example, when `g` is a point on any variant of the special euclidean group, `g[G, :Translation]` will return the translation part of `g` regardless of whether `G` is the left or right semidirect product even when `g` is a matrix.

### Fixed

* Zenodo metadata.

## [0.1.6] 2025-10-10

### Fixed

* `diff_group_apply` has corrected documentation and works with `g` equal to `Identity`.

## [0.1.5] 2025-10-09

### Changed

* `LieGroups.jl` now requires `ManifoldsBase.jl` v2.0 and `Manifolds.jl` v0.11.

## [0.1.4] 2025-10-02

### Added

* mention `adjoint_matrix` in the transition documentation (#52)
* introduce `jacobian_exp` for the Jacobian of the exponential function.
* Introduce a `AbstractActionActsOnType` to distinguish, what previously was called “side”,
  i.e. whether an action acts on the left (`ActionActsOnLeft`) or right (`ActionActsOnRight`)
* Introduce `_inv` and `_inv!` functions for the inverse operation to work the same way as `_compose` and `_compose!`, respectively.
* introduce a `LeftMultiplicationGroupAction` to represent left multiplication actions on Lie groups. While this is a bit more of a technical
  name, it replaces the old `ComplexPlanarRotation`, `QuaternionRotation`, and `RotationAction`, since in the `GroupAction` this type is coupled with a group and a manifold anyway.
* further methods for the `LeftMultiplicationGroupAction` to cover the previous functionality of e.g.
  * `RotationTranslationActionOnVector`
* Add the Special Galilean Group (#60)

### Fixed

* Fixed an issue where internally the product manifold in a `SemidirectProductLieGroup` was accidentally splashed
* make `×` and `ProductLieGroup` behave the same way as `×` and `ProductManifold` do
* Fixed an issue, where `exp!(G, h, g, X)` would return a wrong result if the input `g` and the output `h` are aliased (#63).
* Fixed issues with the documentation of `diff_left_compose` and `diff_right_compose` that were inconsistent
* fixed `push_forward_tangent` and `pull_back_tangent` which on general Lie groups provided a wrong default.
* fixes an allocation bug for `apply` and `diff_apply` (#52)


## [0.1.3] 2025-08-04

### Added

* introduce `push_forward_tangent` and `pull_back_tangent` to combine the differential of left compose and its inverse to “move” from the Lie algebra to a certain tangent space and back, but also takes care of adapting the representation, for the case where the representation on the manifold is different from the one on the Lie group / Lie algebra.
* introduce a `BaseManifoldRetraction` to be able to use retractions on the underlying manifold also as a retraction on the Lie group, cf. (#43) and (#47). This feature assumes that the representation of points and tangent vectors on Lie group and the underlying manifold are the same (so it doesn't work with special Euclidean group with homogeneous coordinates).

### Changed

* Switch to using [Runic.jl](https://github.com/fredrikekre/Runic.jl) as code formatter

### Fixed

* Fixed a typo, where `within` was misspelled as `widthin` which caused errors in a few places.
* fix `default_basis` for `LieGroup` to return a `DefaultLieAlgebraOrthogonalBasis` also when providing a point type. That way `get_vector` falls back to the manifold when called with a Lie group and a point, though this is merely a historical format and the Lie algebra approach is the recommended one.
* mention `get_coordinates`, `get_vector`, `hat`, and `vee` in the transition documentation since it moved to using the `LieAlgebra` instead of the Lie group and a point.
* Fixed `RightGroupOperationAction` to be a subtype of `AbstractRightGroupActionType`
* Add `lie_bracket` for the SpecialEuclideanGroup.
* For the CircleGroup(ℝ), fixed compose StackOverflowError and a bug where result could be outside [-π,π), see (#62) for detail.

## [0.1.2] 2025-06-24

### Added

* `is_flat` for `SpecialEuclideanGroup`
* `inner` and `norm` for `LieAlgebra` to compute the inner product and norm on the Lie algebra.
* a test suite function for `identity_element`.
* New StaticArrays.jl specializations for multiple functions, including:
  * `exp` and `log` on the orthogonal and special orthogonal group in 2 and 3 dimensions.
  * `get_coordinates` and `get_vector` on the orthogonal and special orthogonal group in 2 and 3 dimensions, for `DefaultLieAlgebraOrthogonalBasis`.
* More generic implementation of non-mutating `get_vector_lie` on `AbstractProductGroupOperation` groups.

### Changed

* `identity_element` on `UnitaryGroup(1, ℍ)` now returns by default a 1x1 `Matrix` instead of a number to be consistent with higher-dimensional unitary quaternionic groups. Use `identity_element(UnitaryGroup(1, ℍ), QuaternionF64)` to get a number corresponding to the identity.

### Fixed

* `get_vector` on `SpecialEuclideanGroup` with `ArrayPartition` point type.
* `identity_element` and `zero_vector` are now all using a type as second argument and
  respect this type more thoroughly.
* fixes (#44) (accuracy of `log` on SE(2) and SE(3) for small angles).

## [0.1.1] 2025-05-05

### Added

* `identity_element` on `TranslationGroup` supports now `StaticArrays.jl` types.
* introduce `get_vector` in legacy form to work on Lie groups, but they pass on to their Lie algebra.
* adapt to the new `default_basis` from ManifoldsBase.jl 1.1.

### Changed

* the tutorials are now rendered with `quarto` using the [`QuartoNotebookRunner.jl`](https://github.com/PumasAI/QuartoNotebookRunner.jl) and are hence purely julia based.

### Fixed

* `identity_element` on `TranslationGroup` no longer accepts a number as a second argument (it accepts number type instead).

## [0.1.0] 2025-04-22

Everything denoted by “formerly” refers to the previous name in [`Manifolds.jl`](https://juliamanifolds.github.io/Manifolds.jl/stable/).
Several structs have been changed from the pre-release, so these are breaking.

### Added

* `LieAlgebra`
* `LieGroup` (formerly `GroupManifold`) as well as the concrete groups
  * `TranslationGroup`
  * `SpecialEuclideanGroup` (formerly `SpecialEuclidean`) including
    * `SpecialEuclideanMatrixPoint` and `SpecialEuclideanMatrixTangentVector` when representing the points as affine (abstract) matrices
    * `SpecialEuclideanProductPoint` and `SpecialEuclideanProductTangentVector` when representing them in a product structure, that is as an `ArrayPartition` from [`RecursiveArrayTools`](https://github.com/SciML/RecursiveArrayTools.jl).
    * neither of those types is necessary, besides for conversion between both. The product representation differs for the left and right semidirect product, while the affine matrix variant does not.
  * `SpecialOrthogonalGroup` (formerly `SpecialOrthogonal`)
  * `SpecialUnitaryGroup` (formerly `SpecialUnitary`)
  * `OrthogonalGroup` (formerly `Orthogonal`)
  * `UnitaryGroup` (formerly `Unitary`) also for quaternions.
  * `GeneralLinearGroup` (formerly `GeneralLinear`)
  * `HeisenbergGroup`
  * `LeftSemidirectProductLieGroup` (formerly `SemidirectProductGroup`)
  * `⋉` (constructs a `LeftSemidirectProductLieGroup` when a `default_left_action(G,H)` is defined for the two groups)
  * `PowerLieGroup` (formerly `PowerGroup`)
  * `PowerGroupOperation` to internally avoid ambiguities. Since the constructor always expects a Lie group, this is only necessary internally
  * `ProductLieGroup` (formerly `ProductGroup`)
  * `RightSemidirectProductLieGroup`
  * `SpecialLinearGroup` (formerly `SpecialLinear`)
  * `SymplecticGroup`
  * `CircleGroup` now with even three representations: Real line (mod 2π), Complex and plane circle
  * `⋊` (constructs a `RightSemidirectProductLieGroup` when a `default_right_action(G,H)` is defined for the two groups)
  * a `ValidationLieGroup` verifying input and output of all interface functions, similar to the [`ValidationManifold`](https://juliamanifolds.github.io/ManifoldsBase.jl/stable/manifolds/#A-manifold-for-validation) which can also be used internally.
* `AbstractGroupOperation` as well as its concrete subtypes
  * `AdditionGroupOperation` (formerly `AdditionOperation`)
  * `MatrixMultiplicationGroupOperation` (formerly `MultiplicationOperation`)
  * `PowerGroupOperation` (formerly the Lie group was stored inside a power manifold)
  * `ProductGroupOperation` (formerly the Lie groups were stored inside a product manifold)
  * `LeftSemidirectProductGroupOperation` (this was formerly only implicitly stored in the `SemidirectProductGroup`)
  * `RightSemidirectProductGroupOperation`
* `AbstractGroupActionType` with its 2 specific (new) abstract subtypes
  * `AbstractLeftGroupActionType`
  * `AbstractRightGroupActionType`
* For the group operation actions there are now
  * `LeftGroupOperationAction` (formerly `LeftForwardAction`)
  * `RightGroupOperationAction` (formerly `RightBackwardAction`)
  * `InverseLeftGroupOperationAction` (formerly `RightForwardAction`)
  * `InverseRightGroupOperationAction` (formerly `LeftBackwardAction`)
* `DefaultLieAlgebraOrthogonalBasis` (replaces `VeeOrthogonalBasis`, which is still available in `ManifoldsBase.jl`)
* `AbstractLieGroupPoint` and `AbstractLieAlgebraTangentVector` as abstract types to introduce point and Lie algebra tangent vector representations
* `Identity`
* `apply` and `apply!`
* `base_manifold` to access the manifold within a Lie group
* `compose` and `compose!`
* `conjugate` and `conjugate!`
* `diff_apply`, `diff_apply!`, `diff_group_apply`, and `diff_group_apply!` (formerly `apply_diff_[group][!]`)
* `diff_conjugate` and `diff_conjugate!`
* `diff_left_compose`, `diff_left_compose!`, `diff_right_compose`, `diff_right_compose!` (formerly `translate_diff` with different sides)
* `exp(G::LieGroup, g, X)` and `exp!(G::LieGroup, h, g, X)` (formerly `exp_inv` and `exp_inv!`)
* `exp(G::LieGroup, X)` and `exp!(G::LieGroup, h, X)` (formerly `exp_lie` and `exp_lie!`)
* `hat` and `hat!`, with slightly different signatures, since the base point is omitted.
* `identity_element` and `identity_element!`
* `inv` and `inv!` (`inv(::GroupAction)` was formerly `switch_direction`)
* `inv_left_compose`, `inv_left_compose!` and `inv_right_compose`, `inv_right_compose!` (these functions correspond to `inverse_translate` with corresponding direction and side)
* `is_identity`
* `lie_bracket` and `lie_bracket!`
* `jacobian_conjugate` (formerly `adjoint_matrix`, which is now a special case of this)
* `log(G::LieGroup, g, h)` and `log!(G::LieGroup, X, g, h)` (formerly `log_inv` and `log_inv!`)
* `log(G::LieGroup, g)` and `log!(G::LieGroup, X, g)` (formerly `log_lie` and `log_lie!`)
* `switch` (formerly `switch_direction_and_side` of a `GroupOperationAction`)
* `vee` and `vee!`, with slightly different signatures, since the base point is omitted.

Compared to `Manifolds.jl`
* all `translate` functions are not implemented here, since you can just use `compose`. The differentials are implemented as listed above with respect to both left and right argument of compose
* all `inverse_apply` functions are not implemented here, since it is recommended to use `apply(inv(A), g, p)` as a replacement.

## [0.0.3] – 2025-02-19


### Added

* Finishes most of the work on the interface for the `LieGroup` type and the new `LieAlgebra` type.
* Finishes a generic implementation of a `SemidirectProductGroupOperation`
* All details will be detailed in the next release

## Old Changelog pre 0.0.3

__Two previous releases were done by Yueh-Hua Tu in 2022 before he was so kind to transfer the development to the JuliaManifolds GitHub organization.__

All notable changes to this project will be documented in this file.

### [0.0.2]

* fix SE{3} and add jacobian
* define dof and dim for Lie algebra and jacobian of inv
* add action for SE{N}
* add se3_location example
