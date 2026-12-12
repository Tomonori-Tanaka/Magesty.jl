using Test
using LinearAlgebra
using Random
using TOML
using Magesty

const _canonicalize_eigenspace = Magesty.SALCBases._canonicalize_eigenspace
const _canonical_salc_vectors = Magesty.SALCBases._canonical_salc_vectors
const _salc_canonical_basis! = Magesty.SALCBases._salc_canonical_basis!

# `_canonicalize_eigenspace(V)` is the gauge-fix used inside SALC build to
# collapse the LAPACK-implementation-dependent choice of eigenbasis within
# a degenerate eigenspace. The contract:
#   - the output `W` has orthonormal columns,
#   - `W` spans the same subspace as `V` (projectors agree),
#   - any orthonormal basis of the same subspace produces the same `W`
#     up to round-off: `W` is the Q factor (positive diagonal of R) of the QR
#     factorization of the first linearly independent columns of `P = V Vᵀ`,
#     taken in axis order (twice-applied classical Gram-Schmidt on `P eⱼ`),
#   - a residual between round-off and a genuine new direction (the gray
#     zone) raises instead of being decided either way.

@testset "SALCBases _canonicalize_eigenspace" begin
    @testset "orthonormality and subspace preservation (2D in R^4)" begin
        V = [1.0  0.0;
             0.0  1.0;
             1.0  0.0;
             0.0  1.0] ./ sqrt(2)
        W = _canonicalize_eigenspace(V)
        @test size(W) == size(V)
        @test isapprox(W' * W, I(2); atol = 1e-12)
        @test isapprox(W * W', V * V'; atol = 1e-12)
    end

    @testset "gauge invariance under right-multiplication by O(d)" begin
        V = [1.0  0.0;
             0.0  1.0;
             1.0  0.0;
             0.0  1.0] ./ sqrt(2)
        # Rotate within the column space by an arbitrary angle.
        θ = 0.37
        Q = [cos(θ) -sin(θ); sin(θ) cos(θ)]
        W1 = _canonicalize_eigenspace(V)
        W2 = _canonicalize_eigenspace(V * Q)
        @test isapprox(W1, W2; atol = 1e-12)

        # A reflection (det Q = -1) also leaves the subspace invariant.
        R = [1.0 0.0; 0.0 -1.0]
        W3 = _canonicalize_eigenspace(V * R)
        @test isapprox(W1, W3; atol = 1e-12)
    end

    @testset "axis-aligned subspace yields the axis basis" begin
        # S = span(e1, e2) in R^4, with V rotated within S by 30 degrees.
        θ = π / 6
        V = [cos(θ) -sin(θ);
             sin(θ)  cos(θ);
             0.0     0.0;
             0.0     0.0]
        W = _canonicalize_eigenspace(V)
        @test isapprox(W, [1.0 0.0; 0.0 1.0; 0.0 0.0; 0.0 0.0]; atol = 1e-12)
    end

    @testset "axis-order pivoting skips axes orthogonal to S" begin
        # S = span(e2, e3); e1 and e4 are orthogonal to S, so P*e1 and
        # P*e4 vanish and the canonical basis falls back to (e2, e3).
        V = [0.0       0.0;
             1.0       1.0;
             1.0      -1.0;
             0.0       0.0] ./ sqrt(2)
        W = _canonicalize_eigenspace(V)
        expected = [0.0 0.0; 1.0 0.0; 0.0 1.0; 0.0 0.0]
        @test isapprox(W, expected; atol = 1e-12)
    end

    @testset "1D subspace: sign pinned by first nonzero axis component" begin
        V_pos = reshape([3.0 / 5, 4.0 / 5, 0.0], 3, 1)
        @test isapprox(_canonicalize_eigenspace(V_pos),
                       reshape([3.0 / 5, 4.0 / 5, 0.0], 3, 1);
                       atol = 1e-12)

        # Sign-flipped input describes the same subspace, so the output
        # must be identical to the positive case.
        V_neg = reshape([-3.0 / 5, -4.0 / 5, 0.0], 3, 1)
        @test isapprox(_canonicalize_eigenspace(V_neg),
                       reshape([3.0 / 5, 4.0 / 5, 0.0], 3, 1);
                       atol = 1e-12)
    end

    @testset "tol failure raises when no axis projection is large enough" begin
        V = reshape([0.6, 0.8, 0.0], 3, 1)
        # Maximum axis projection norm is 0.8 < tol = 1.5, so no column
        # survives Gram-Schmidt and the helper must error.
        @test_throws ErrorException _canonicalize_eigenspace(V; tol = 1.5)
    end

    @testset "non-orthonormal input is rejected" begin
        V = [1.0 0.0; 0.0 1.0; 0.0 1.0]   # second column has norm sqrt(2)
        @test_throws ErrorException _canonicalize_eigenspace(V)
    end

    @testset "residual in the gray zone raises" begin
        # S = span(e1, u) in R^3 with u = (δ e2 + e3) / sqrt(1 + δ²). Axis e1 is
        # accepted (residual 1); P e2 = (u ⋅ e2) u has residual δ / sqrt(1 + δ²)
        # (worked out by hand), which for δ = 1e-5 lies between round-off and a
        # genuine new direction, so the routine must refuse to decide.
        for (δ, raises) in ((1e-5, true), (1e-1, false))
            u = [0.0, δ, 1.0] ./ sqrt(1 + δ^2)
            V = hcat([1.0, 0.0, 0.0], u)
            if raises
                @test_throws ErrorException _canonicalize_eigenspace(V)
            else
                # Well-separated residual: e1 and e2 are the pivots, and the
                # second column is the normalized component of P e2, i.e. u.
                @test isapprox(_canonicalize_eigenspace(V), V; atol = 1e-12)
            end
        end
    end
end

# Realistic degenerate eigenspaces: the three-body key groups of the FeGe B20
# 2x2x2 cell with first-shell (3.0 Angstrom) two- and three-body cutoffs and
# lsum = 4. These are the eigenspaces (dimension up to 45 in up to 540
# coordinates) whose canonical basis used to change between BLAS/LAPACK builds:
# the eigenvectors were rounded before the rank decisions, which put the residual
# of dependent axes at ~1e-8, right at the old threshold.
#
# Oracle: the canonical basis is a function of the eigenspace only, so the same
# space presented through different orthonormal bases must give the same output.
# Presentations: the LAPACK eigenvectors; two random orthogonal mixings of them
# with 1e-12 of added noise; and two near-identity rotations exp(ε(A - Aᵀ)),
# ε = 1e-9 and 1e-7. The last kind models how two eigensolver outputs can differ:
# entries of size ~ε appear where another basis has zeros, and the
# pre-fix pipeline (zero entries below 1e-8 and round to 10 digits, then decide
# ranks at 1e-8) turned them into ~1e-8 residuals on either side of its
# threshold. Expected spread: the mixings change the input at ~1e-12, which
# moves the unrounded canonical basis by about as much; the stored coefficients
# are rounded to 10 digits, so an entry within that spread of a rounding
# boundary can move by one unit, 1e-10. Measured on Julia 1.13.5 / arm64 (38
# eigenspaces, 898 vectors, 2026-12-11): unrounded spread 7.2e-12, stored spread
# 9.9e-11 (one last-digit move), orthonormality error 1.1e-15, span error
# against the projection matrix 5.6e-16, span error of the stored vectors
# 4.1e-11. The tolerances below leave at least one
# decade above those and are far below the O(0.1) differences a flipped rank
# decision produces. Scope: this testset feeds unrounded eigenvectors to the
# canonicalizer, so it guards the canonicalizer and not the pre-processing of
# the production path; a production path that rounds the eigenvectors first is
# caught by the QR-oracle testset below, not here. For reference (same date),
# pushing these presentations through the pre-fix pipeline (round, then
# canonicalize at 1e-8) changes 567 of the 4 x 898 (presentation, vector) pairs
# by more than 1e-3, by up to 0.58 (all from the near-identity rotations; the
# dense mixings alone move the stored vectors by 3.6e-9).
function _fege_three_body_light_eigenspaces()
    toml = joinpath(@__DIR__, "..", "integration", "fege_2x2x2", "input.toml")
    input = TOML.parsefile(toml)
    shell = Dict("Fe-Fe" => 3.0, "Fe-Ge" => 3.0, "Ge-Ge" => 3.0)
    input["interaction"] = Dict(
        "nbody" => 3,
        "body1" => Dict("lmax" => Dict("Fe" => 2, "Ge" => 2)),
        "body2" => Dict("cutoff" => shell, "lsum" => 4),
        "body3" => Dict("cutoff" => shell, "lsum" => 4),
    )
    system, interaction, options = Magesty.InputSpecs.parse_toml_inputs(input)
    structure = Magesty.Structures.Structure(system; verbosity = false)
    symmetry = Magesty.Symmetries.Symmetry(structure, options; verbosity = false)
    cluster = Magesty.Clusters.Cluster(structure, symmetry, interaction; verbosity = false)
    _SALC = Magesty.SALCBases
    classified = _SALC._filter_basisdict(
        _SALC._construct_and_classify_coupled_basislist(
            structure, symmetry, cluster, interaction.body1_lmax,
            interaction.bodyn_lsum, interaction.nbody; isotropy = options.isotropy,
        ),
        symmetry,
    )
    # (eigenvectors, projection matrix, key group) of each degenerate eigenspace
    spaces = NamedTuple{(:V, :P, :group)}[]
    for key in sort(collect(keys(classified)))
        group = classified[key]
        length(group[1].atoms) == 3 || continue
        P = _SALC._projection_matrix_coupled_basis(group, symmetry)
        F = eigen(Hermitian(P))
        V = F.vectors[:, findall(x -> isapprox(x, 1.0; atol = 1e-6), F.values)]
        size(V, 2) ≥ 2 && push!(spaces, (; V, P, group))
    end
    return spaces, symmetry
end

const _FEGE3_SPACES, _FEGE3_SYMMETRY = _fege_three_body_light_eigenspaces()

@testset "SALC canonical basis depends on the eigenspace only (three-body FeGe)" begin
    spaces = _FEGE3_SPACES
    # Guard against a vacuous run: the set must contain the large degenerate
    # eigenspaces that exposed the defect (38 spaces, up to 45 in 540 at the
    # time of writing).
    @test length(spaces) ≥ 30
    @test maximum(size(sp.V, 1) for sp in spaces) ≥ 500
    @test maximum(size(sp.V, 2) for sp in spaces) ≥ 40

    rng = Xoshiro(20261211)
    worst_unrounded = 0.0
    worst_stored = 0.0
    worst_orth = 0.0
    worst_span = 0.0
    worst_stored_span = 0.0
    n_vectors = 0
    for (; V, P) in spaces
        n, d = size(V)
        presentations = Matrix{Float64}[]
        for _ = 1:2
            Q = Matrix(qr(randn(rng, d, d)).Q)     # random orthogonal mixing
            push!(presentations, V * Q .+ 1e-12 .* randn(rng, n, d))
        end
        for ε in (1e-9, 1e-7)
            A = randn(rng, d, d)
            push!(presentations, V * exp(ε .* (A - A')))   # near-identity rotation
        end
        W = _canonicalize_eigenspace(V)
        S = _canonical_salc_vectors(V)
        for U in presentations
            worst_unrounded = max(worst_unrounded,
                                  maximum(abs, _canonicalize_eigenspace(U) - W))
            worst_stored = max(worst_stored, maximum(abs, _canonical_salc_vectors(U) - S))
        end
        # Orthonormality, and span preservation against the projection matrix
        # itself (independent of the eigensolver output).
        worst_orth = max(worst_orth, maximum(abs, W' * W - I))
        worst_span = max(worst_span, maximum(abs, W * W' - P))
        worst_stored_span = max(worst_stored_span, maximum(abs, S * S' - P))
        n_vectors += d
    end
    @test n_vectors ≥ 800
    # Unrounded canonical basis: presentations differ by ~1e-12.
    @test worst_unrounded ≤ 1e-9
    # Stored (10-digit) coefficients: at most a last-digit move, 1e-10.
    @test worst_stored ≤ 1e-9
    # Round-off level for an orthonormal basis built from unrounded input.
    @test worst_orth ≤ 1e-12
    @test worst_span ≤ 1e-12
    # Rounding to 10 digits perturbs each entry by <= 5e-11.
    @test worst_stored_span ≤ 1e-8
end

# Independent oracle for the canonical form and a regression test of the
# production path (projection matrix -> eigensolver -> canonical basis -> stored
# coefficients). `_salc_canonical_basis!` is the step where the eigenvectors were
# once rounded before the rank decisions.
#
# Oracle: the canonical basis is the Q factor, with positive diagonal of R, of
# the Householder QR factorization of P[:, pivots], where `pivots` are the first
# linearly independent columns of the projection matrix P in axis order. The
# pivots are found below by a plain Gram-Schmidt scan of P's columns and
# certified for the largest key by singular values: rank(P[:, 1:pₖ]) = k and
# rank(P[:, 1:pₖ - 1]) = k - 1. Expected spread: round-off of two different
# orthogonalizations, measured 4.7e-15 (Julia 1.13.5 / arm64, 2026-12-11; the
# stored coefficients matched exactly), so the bound 1e-13 leaves a factor 20.
# Mutation check (same date): rounding the eigenvectors to 12 digits inside
# `_salc_canonical_basis!` moves the result by 2.2e-12 and fails this bound;
# the pre-fix 10-digit rounding trips the orthonormality self-check (2.3e-10).
# Singular values for the pivot certification: genuine >= 0.29, noise
# <= 2.1e-15. The stored coefficients from `_compute_salc_groups` are compared
# with the oracle rounded the same way, at the last-digit tolerance of the
# property test above.
function _independent_pivots(P::AbstractMatrix{Float64}, d::Int)::Vector{Int}
    pivots = Int[]
    Q = zeros(size(P, 1), 0)
    for j in axes(P, 2)
        length(pivots) == d && break
        r = P[:, j] - Q * (Q' * P[:, j])
        r -= Q * (Q' * r)
        if norm(r) > 1e-6
            push!(pivots, j)
            Q = hcat(Q, r / norm(r))
        end
    end
    return pivots
end

function _householder_canonical(P::AbstractMatrix{Float64}, pivots::Vector{Int})
    F = qr(P[:, pivots])
    return Matrix(F.Q) .* sign.(diag(F.R))'
end

@testset "SALC canonical basis: QR oracle and production path (three-body FeGe)" begin
    _SALC = Magesty.SALCBases
    worst_oracle = 0.0
    worst_production = 0.0
    worst_stored = 0.0
    largest = argmax(sp -> size(sp.V, 1), _FEGE3_SPACES)
    for (; V, P, group) in _FEGE3_SPACES
        d = size(V, 2)
        pivots = _independent_pivots(P, d)
        @test length(pivots) == d
        Qref = _householder_canonical(P, pivots)
        # Canonical form vs the oracle, from the test's own eigenvectors.
        worst_oracle = max(worst_oracle, maximum(abs, _canonicalize_eigenspace(V) - Qref))
        # Production path from the projection matrix (eigen! inside).
        W = _salc_canonical_basis!(copy(P))
        worst_production = max(worst_production, maximum(abs, W - Qref))
        # Stored coefficients of the full key-group construction.
        Lf = group[1].Lf
        m = 2Lf + 1
        index = Dict((cb.atoms, cb.ls, cb.Lseq) => i for (i, cb) in enumerate(group))
        salcs = _SALC._compute_salc_groups(group, _FEGE3_SYMMETRY)
        @test length(salcs) == d
        A = zeros(size(P, 1), length(salcs))
        for (col, salc) in enumerate(salcs), cbc in salc
            i = index[(cbc.atoms, cbc.ls, cbc.Lseq)]
            A[(i - 1) * m + 1:i * m, col] .= cbc.coefficient
        end
        # Compared with the unrounded oracle itself: the stored vectors differ
        # from it by the 10-digit rounding (<= 5e-11 per entry) and the
        # renormalization that follows (~1e-10), hence the 1e-9 bound below.
        worst_stored = max(worst_stored, maximum(abs, A - Qref))
        # Sign convention, checked without the implementation: the first
        # nonzero stored entry of every SALC is positive.
        @test all(col -> col[findfirst(!iszero, col)] > 0, eachcol(A))
    end
    @test worst_oracle ≤ 1e-13
    @test worst_production ≤ 1e-13
    @test worst_stored ≤ 1e-9

    # Certify the pivot rule independently of Gram-Schmidt (largest key).
    P = largest.P
    pivots = _independent_pivots(P, size(largest.V, 2))
    numrank(M) = count(>(1e-8), svdvals(M))
    @test all(eachindex(pivots)) do k
        numrank(P[:, 1:pivots[k]]) == k && numrank(P[:, 1:pivots[k] - 1]) == k - 1
    end
end
