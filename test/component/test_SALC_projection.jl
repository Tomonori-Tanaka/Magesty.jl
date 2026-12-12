using Test
using DelimitedFiles
using LinearAlgebra
using TOML
using Magesty

# Direct access to the projection-side primitives. `Cluster` is exported
# through `Magesty.Clusters`; everything else here is internal and
# reached through qualified module names.
const _SALC = Magesty.SALCBases
const _CB = Magesty.CoupledBases
const _IS_ZERO = _SALC._is_obviously_zero_coupled_basis_product
const _PROJECTION = _SALC._projection_matrix_coupled_basis

# Build a CoupledBasis whose metadata matches what the predicate looks
# at. The coefficient tensor is filled with zeros because
# `_is_obviously_zero_coupled_basis_product` only inspects `(Lf, ls,
# atoms)`; the tensor never enters the cheap check.
function _make_cb(; ls::Vector{Int}, Lf::Int, atoms::Vector{Int})
    N = length(ls)
    @assert N == length(atoms)
    Lseq = N > 2 ? zeros(Int, N - 2) : Int[]
    site_dims = ntuple(i -> 2 * ls[i] + 1, N)
    tensor_dims = (site_dims..., 2 * Lf + 1)
    tensor = zeros(Float64, tensor_dims)
    return _CB.CoupledBasis(ls, Lf, Lseq, atoms, tensor)
end

@testset "SALCBases projection layer" begin
    # ---- _is_obviously_zero_coupled_basis_product: pure metadata predicate

    @testset "_is_obviously_zero_coupled_basis_product" begin
        base = _make_cb(ls = [1, 1], Lf = 0, atoms = [1, 2])

        # Matching metadata: the predicate is conservative — the actual
        # product may still be zero, but the cheap predicate must not
        # declare it zero up front.
        same = _make_cb(ls = [1, 1], Lf = 0, atoms = [1, 2])
        @test _IS_ZERO(base, same) == false
        @test _IS_ZERO(same, base) == false  # symmetric

        # A change in any of the three metadata fields short-circuits to
        # `true`. Each is independent, so test each in isolation.
        diff_Lf = _make_cb(ls = [1, 1], Lf = 2, atoms = [1, 2])
        @test _IS_ZERO(base, diff_Lf) == true
        @test _IS_ZERO(diff_Lf, base) == true

        diff_ls = _make_cb(ls = [1, 2], Lf = 0, atoms = [1, 2])
        @test _IS_ZERO(base, diff_ls) == true
        @test _IS_ZERO(diff_ls, base) == true

        diff_atoms = _make_cb(ls = [1, 1], Lf = 0, atoms = [1, 3])
        @test _IS_ZERO(base, diff_atoms) == true
        @test _IS_ZERO(diff_atoms, base) == true
    end

    # ---- _projection_matrix_coupled_basis: invariants on a real fixture

    @testset "projection_matrix invariants (dimer fixture)" begin
        # Re-run the pipeline up to coupled-basis classification so we can
        # call `_projection_matrix_coupled_basis` directly on each group.
        toml = joinpath(@__DIR__, "..", "integration", "dimer", "input.toml")
        input = TOML.parsefile(toml)
        system, interaction, options = Magesty.InputSpecs.parse_toml_inputs(input)
        structure = Magesty.Structures.Structure(system; verbosity = false)
        symmetry = Magesty.Symmetries.Symmetry(structure, options; verbosity = false)
        cluster = Magesty.Clusters.Cluster(
            structure, symmetry, interaction; verbosity = false,
        )

        classified = _SALC._construct_and_classify_coupled_basislist(
            structure, symmetry, cluster,
            interaction.body1_lmax, interaction.bodyn_lsum, interaction.nbody;
            isotropy = options.isotropy,
        )
        classified = _SALC._filter_basisdict(classified, symmetry)

        # Sanity: the dimer test fixture produces at least one non-empty
        # group; otherwise the assertions below would all be vacuous.
        @test !isempty(classified)

        for (key, group) in classified
            P = _PROJECTION(group, symmetry)
            d = size(P, 1)

            # (1) Symmetric. The matrix is built as the average of real
            # representation matrices, then accumulated to itself in the
            # inner loop. After the loop, it must satisfy P = P^T at
            # machine precision.
            @test isapprox(P, P'; atol = 1e-12)

            # (2) Idempotent: P^2 = P. The fundamental invariant of a
            # projector — `_salc_canonical_basis!` relies on it when it
            # rounds the eigenvalues at `digits = 6` and asserts they
            # are 0 or 1.
            @test isapprox(P * P, P; atol = 1e-10)

            # (3) Tolerance sweep on the idempotence error. Each
            # tolerance is satisfied by Float64 round-off in a properly
            # normalised projector; failing the tighter one signals an
            # accumulating numerical error in the averaging step.
            err = opnorm(P * P - P)
            @test err < 1e-6
            @test err < 1e-8
            @test err < 1e-10

            # (4) Eigenvalues lie at 0 or 1 (the only spectrum a
            # projector can have). `1e-6` is loose enough to absorb the
            # `digits = 6` rounding `_salc_canonical_basis!` applies
            # downstream.
            eigvals_P = real.(eigen(Symmetric(P)).values)
            for ev in eigvals_P
                @test isapprox(ev, 0.0; atol = 1e-6) ||
                      isapprox(ev, 1.0; atol = 1e-6)
            end

            # (5) Trace equals the rank (number of unit eigenvalues),
            # rounded to the nearest integer. Trace deviation pinpoints
            # a normalisation slip even when the eigenvalues round
            # cleanly to {0, 1}.
            rank_from_eigs = count(ev -> isapprox(ev, 1.0; atol = 1e-6), eigvals_P)
            @test isapprox(tr(P), rank_from_eigs; atol = 1e-8)
            @test 0 <= rank_from_eigs <= d
        end
    end

    # ---- _projection_matrix_coupled_basis: value regression vs baseline

    @testset "projection_matrix vs committed baseline (fege_2x2x2)" begin
        # Regression pin (change detector, not a correctness oracle).
        # Guards the projection values themselves against silent drift
        # (the invariant checks above would pass for any valid projector,
        # including a subtly wrong one). Baselines cover one group per
        # distinct matrix dimension of the fege_2x2x2 fixture. Comparison
        # is isapprox, not `==`: the Wigner rotation matrices go through
        # trig functions whose last-bit rounding differs across libm
        # implementations and architectures, so byte equality would be
        # flaky on CI (same tolerance convention as the fresh-build
        # baseline test in test_save_load.jl).
        toml = joinpath(@__DIR__, "..", "integration", "fege_2x2x2", "input.toml")
        input = TOML.parsefile(toml)
        system, interaction, options = Magesty.InputSpecs.parse_toml_inputs(input)
        structure = Magesty.Structures.Structure(system; verbosity = false)
        symmetry = Magesty.Symmetries.Symmetry(structure, options; verbosity = false)
        cluster = Magesty.Clusters.Cluster(
            structure, symmetry, interaction; verbosity = false,
        )

        classified = _SALC._construct_and_classify_coupled_basislist(
            structure, symmetry, cluster,
            interaction.body1_lmax, interaction.bodyn_lsum, interaction.nbody;
            isotropy = options.isotropy,
        )
        classified = _SALC._filter_basisdict(classified, symmetry)

        # (group key => matrix dimension) at baseline-capture time. A key
        # or dimension mismatch means the classification labeling changed;
        # regenerate the baselines deliberately rather than papering over.
        # To regenerate: run the pipeline above on the fege_2x2x2 fixture,
        # then for each entry of `baseline_groups`
        #     P = _PROJECTION(classified[key], symmetry)
        #     writedlm(joinpath(baseline_dir,
        #                       "fege_projection_group$(key).txt"), P, ' ')
        # and update `baseline_groups` if keys or dimensions moved.
        # The keys were renumbered once, when the key-group order was made
        # independent of the Julia version (orbits visited by ascending
        # orbit index); the matrices themselves were unchanged by that.
        baseline_groups = Dict(12 => 12, 13 => 60, 44 => 36, 19 => 4, 21 => 20)
        baseline_dir = joinpath(@__DIR__, "baselines")
        for (key, dim) in sort(collect(baseline_groups))
            @testset "group $key (dim $dim)" begin
                has_key = haskey(classified, key)
                @test has_key
                if has_key
                    P = _PROJECTION(classified[key], symmetry)
                    @test size(P) == (dim, dim)
                    B = readdlm(
                        joinpath(baseline_dir, "fege_projection_group$(key).txt"),
                    )
                    @test isapprox(P, B; atol = 1e-8)
                end
            end
        end
    end

    # ---- key-group labels must not depend on hash-container iteration order

    @testset "classification independent of orbit-dict iteration order" begin
        # The key-group order fixes the design-matrix columns and the meaning
        # of `jphi`. It once followed the iteration order of the per-body
        # orbit `Dict`, i.e. hash order, so it changed with the Julia version.
        # Oracle: the labelling is a function of the orbit *contents*, so
        # rebuilding the orbit dictionaries with a different iteration order
        # must leave every label and every group unchanged.
        toml = joinpath(
            @__DIR__, "..", "integration", "fept_tetragonal_2x2x2", "input.toml",
        )
        input = TOML.parsefile(toml)
        system, interaction, options = Magesty.InputSpecs.parse_toml_inputs(input)
        structure = Magesty.Structures.Structure(system; verbosity = false)
        symmetry = Magesty.Symmetries.Symmetry(structure, options; verbosity = false)
        cluster = Magesty.Clusters.Cluster(
            structure, symmetry, interaction; verbosity = false,
        )
        classify() = _SALC._filter_basisdict(
            _SALC._construct_and_classify_coupled_basislist(
                structure, symmetry, cluster,
                interaction.body1_lmax, interaction.bodyn_lsum, interaction.nbody;
                isotropy = options.isotropy,
            ),
            symmetry,
        )
        signature(groups) = Dict(
            key => [(cb.atoms, cb.ls, cb.Lseq, cb.Lf, g.counts[cb]) for cb in g]
            for (key, g) in groups
        )
        reference = signature(classify())

        # Rebuild each per-body orbit dictionary with keys inserted in
        # descending order into a larger hash table, trying a few table sizes
        # until the iteration order actually differs from the original one.
        orbits = cluster.cluster_orbits_dict
        @test any(length(d) > 1 for d in values(orbits))  # else the test is vacuous
        reordered = false
        for body in collect(keys(orbits))
            original = orbits[body]
            length(original) > 1 || continue
            for capacity in (64, 256, 1024, 4096) .* length(original)
                rebuilt = Dict{Int, Vector{Vector{Int}}}()
                sizehint!(rebuilt, capacity)
                for orbit_index in sort!(collect(keys(original)); rev = true)
                    rebuilt[orbit_index] = original[orbit_index]
                end
                if collect(keys(rebuilt)) != collect(keys(original))
                    orbits[body] = rebuilt
                    reordered = true
                    break
                end
            end
        end
        @test reordered  # the precondition that makes the check below meaningful

        @test signature(classify()) == reference
    end

    @testset "angular_momentum_couplings in sorted (ls, Lf) order" begin
        # The couplings are written to the XML `<AngularMomentumCouplings>`
        # block in this order. They used to follow `Set` iteration (hash)
        # order. Property check: the documented order is ascending `ls`,
        # then ascending `Lf`. The dimer below has 11 distinct `ls`
        # combinations, so a hash order is very unlikely to look sorted.
        basis = SCEBasis(;
            lattice = [3.0 0.0 0.0; 0.0 3.0 0.0; 0.0 0.0 3.0],
            kd = [:X], kd_list = [1, 1],
            positions = [[0.0, 0.0, 0.0], [0.0, 0.0, 0.4]],
            periodicity = (false, false, false),
            interaction = (body1 = (lmax = Dict(:X => 4),),
                           body2 = (lsum = 6, cutoff = Dict((:X, :X) => -1.0))),
            verbosity = false,
        )
        amcs = basis.salcbasis.angular_momentum_couplings
        @test length(unique(a.ls for a in amcs)) > 2  # else the test is vacuous
        @test issorted([(a.ls, a.Lf) for a in amcs])
    end
end
