# Reduced Hartree-Fock ground state of rocksalt LiH with DFTK, in floats. ../PLAN.md says what is run and why.
#
#     julia --project=experiments/rhflih/dftk -e 'using Pkg; Pkg.instantiate()'
#     julia --project=experiments/rhflih/dftk experiments/rhflih/dftk/run.jl
#
# Results go to results.toml after every run; runs that are already there are skipped. Everything written is in Ry; DFTK
# works in Hartree. V_0 and the Hartree term at G = 0 are zero in DFTK as in our code, so energies and levels compare without
# a shift. The Ewald energy and the correction for G = 0 are left out.

using DFTK, LinearAlgebra, PseudoPotentialData, TOML

setup_threading(; n_fft=1, n_blas=1, n_DFTK=1)
const OUT = joinpath(@__DIR__, "results.toml")
const RY = 2.0  # Ry per Hartree
results = isfile(OUT) ? TOML.parsefile(OUT) : Dict{String,Any}()
save() = open(io -> TOML.print(io, results; sorted=true), OUT, "w")

const a = 7.72
lattice = a / 2 * [0.0 1 1; 1 0 1; 1 1 0]
const PARAMETERS = Dict(:H => (1, 0.2, [-4.18023680, 0.72507482]),
                        :Li => (3, 0.4, [-14.03486849, 9.55347627, -1.76648817, 0.08436998]))
psp(s) = PspHgh(PARAMETERS[s]..., Float64[], Matrix{Float64}[]; description="$s GTH-PADE")
# (a/2)(1, 1, 1) is the middle of the primitive cell
lih() = Model(lattice, [ElementPsp(:H, psp(:H)), ElementPsp(:Li, psp(:Li))], [zeros(3), fill(1/2, 3)];
              terms=[Kinetic(), AtomicLocal(), Hartree()], temperature=0.0, spin_polarization=:none)

# k-points in units of 2 pi / a
const POINTS = ["Gamma" => [0, 0, 0], "X" => [1, 0, 0], "L" => [1/2, 1/2, 1/2], "W" => [1, 1/2, 0]]

function check_model()
    model = lih()
    out = Dict{String,Any}("volume_bohr3" => model.unit_cell_volume, "electrons" => model.n_electrons,
                           "symmetries" => length(model.symmetries))
    family = PseudoFamily("cp2k.nc.sr.lda.v0_1.semicore.gth")
    for s in (:H, :Li)
        shipped, (Z, r, C) = load_psp(family, s), PARAMETERS[s]
        out["$(s)_shipped_equals_ours"] = shipped.Zion == Z && shipped.rloc == r &&
            collect(shipped.cloc)[1:length(C)] == C && all(iszero, collect(shipped.cloc)[length(C)+1:end])
        out["$(s)_shipped_projectors"] = sum(h -> size(h, 1), shipped.h; init=0)
    end
    results["model"] = out
    results["versions"] = Dict("Julia" => string(VERSION), "DFTK" => string(pkgversion(DFTK)),
                               "PseudoPotentialData" => string(pkgversion(PseudoPotentialData)))
    save()
end

function run(name, n, Ecut)
    haskey(results, name) && return
    seconds = @elapsed begin
        basis = PlaneWaveBasis(lih(); Ecut, kgrid=MonkhorstPack([n, n, n]))
        scf = self_consistent_field(basis; tol=1e-9, callback=identity, nbandsalg=FixedBands(; n_bands_converge=4))
        ks = [lattice' * p / a for (_, p) in POINTS]
        bands = compute_bands(scf, ExplicitKpoints(ks); n_bands=4, tol=1e-7)
    end
    level(i, f) = RY * f(e[i] for e in scf.eigenvalues)
    out = Dict{String,Any}(
        "k_grid" => n, "Ecut_Ry" => RY * Ecut, "k_points" => length(basis.kpoints),
        "plane_waves" => maximum(k -> length(G_vectors(basis, k)), basis.kpoints),
        "converged" => scf.converged, "energy" => RY * scf.energies.total,
        "band1" => [level(1, minimum), level(1, maximum)], "band2" => [level(2, minimum), level(2, maximum)],
        "band3_min" => level(3, minimum), "indirect_gap" => level(3, minimum) - level(2, maximum),
        "direct_gap" => RY * minimum(e[3] - e[2] for e in scf.eigenvalues),
        "k_of_band2_max" => collect(Float64, a / 2π * basis.model.recip_lattice *
                                    basis.kpoints[argmax([e[2] for e in scf.eigenvalues])].coordinate),
        "k_of_band3_min" => collect(Float64, a / 2π * basis.model.recip_lattice *
                                    basis.kpoints[argmin([e[3] for e in scf.eigenvalues])].coordinate),
        "seconds" => round(seconds; digits=1))
    for ((label, _), e) in zip(POINTS, bands.eigenvalues)
        out["levels_$label"] = RY * e[1:4]
    end
    results[name] = out
    save()
    println(name, ": E ", out["energy"], ", gap ", out["indirect_gap"], ", ", out["seconds"], " s")
    flush(stdout)
end

check_model()
for Ecut in (50, 75, 100, 150, 200)
    run("k4_E$(2Ecut)", 4, Ecut)
end
for n in (2, 8, 12)
    run("k$(n)_E200", n, 100)
end
