# The energy per cell of the helium model of notes/rhf-local-psp.md, section 1, with DFTK, in floats.
# PLAN.md says what is run and why; README.md how. Results go to results.toml after every run,
# and runs that are already there are skipped. Everything written is in Ry; DFTK works in Hartree.

using DFTK, LinearAlgebra, PseudoPotentialData, TOML

setup_threading(; n_fft=1, n_blas=1, n_DFTK=1)
const OUT = joinpath(@__DIR__, "results.toml")
const RY = 2.0  # Ry per Hartree
results = isfile(OUT) ? TOML.parsefile(OUT) : Dict{String,Any}()
save() = open(io -> TOML.print(io, results; sorted=true), OUT, "w")

# ---- the model, from section 1 of the note
const a = 7.4
const Z, rloc, C1, C2 = 2, 0.2, -9.11202340, 1.69836797
lattice = a / 2 * [0.0 1 1; 1 0 1; 1 1 0]
psp = PspHgh(Z, rloc, [C1, C2], Float64[], Matrix{Float64}[]; description="He GTH-PADE-q2")
helium(hartree=1.0) = Model(lattice, [ElementPsp(:He, psp)], [zeros(3)];
                            terms=[Kinetic(), AtomicLocal(), Hartree(; scaling_factor=hartree)],
                            temperature=0.0, spin_polarization=:none)

function check_model()
    model = helium()
    shipped = load_psp(PseudoFamily("cp2k.nc.sr.lda.v0_1.semicore.gth"), :He)
    Ω = model.unit_cell_volume
    formula1(K) = (x = K * rloc; 2 / Ω * exp(-x^2 / 2) *
                   (-4π * Z / K^2 + (2π)^1.5 * rloc^3 * (C1 + C2 * (3 - x^2))))
    Ks = range(1.0, 30.0; length=200)
    ours = formula1.(Ks)
    theirs = RY / Ω .* DFTK.eval_psp_local_fourier.(Ref(psp), Ks)
    results["model"] = Dict(
        "volume_bohr3" => Ω, "electrons" => model.n_electrons,
        "symmetries" => length(model.symmetries),
        "shipped_Z" => shipped.Zion, "shipped_rloc" => shipped.rloc,
        "shipped_cloc_Ha" => collect(Float64, shipped.cloc),
        "shipped_projectors" => sum(h -> size(h, 1), shipped.h; init=0),
        "shipped_equals_note" => (shipped.Zion == Z && shipped.rloc == rloc &&
                                  shipped.cloc == [C1, C2, 0, 0] && all(isempty, shipped.h)),
        "largest_difference_from_formula_1" => maximum(abs, theirs - ours),
        "V_at_G_0" => DFTK.eval_psp_local_fourier(psp, 0.0),
        "PspCorrection" => RY * DFTK.energy_psp_correction(model),
        "Ewald" => RY * DFTK.energy_forces_ewald(model.lattice, [Z], model.positions).energy)
    results["versions"] = Dict("Julia" => string(VERSION), "DFTK" => string(pkgversion(DFTK)),
                               "PseudoPotentialData" => string(pkgversion(PseudoPotentialData)))
    save()
end

function scf_run(name, n, Ecut; shift=0, hartree=1.0, levels=false)
    haskey(results, name) && return
    seconds = @elapsed begin
        basis = PlaneWaveBasis(helium(hartree); Ecut, kgrid=MonkhorstPack([n, n, n]; kshift=fill(shift, 3)))
        scf = self_consistent_field(basis; tol=1e-10, callback=identity)
    end
    out = Dict{String,Any}(
        "k_grid" => n, "shift" => Float64(shift), "Ecut_Ha" => Ecut, "hartree_factor" => hartree,
        "k_points" => length(basis.kpoints), "fft_size" => collect(basis.fft_size),
        "plane_waves" => maximum(k -> length(G_vectors(basis, k)), basis.kpoints),
        "converged" => scf.converged, "iterations" => scf.n_iter,
        "density_change" => scf.history_Δρ[end],
        "energy_change" => RY * (scf.history_Etot[end] - scf.history_Etot[end-1]),
        "energy" => RY * scf.energies.total)
    for term in ("Kinetic", "AtomicLocal", "Hartree")
        out[term] = RY * scf.energies[term]
    end
    if levels
        # k-points of the note, in units of 2 pi / a, to DFTK's reduced coordinates
        points = [[1, 1/2, 0], [1/2, 1/2, 1/2]]
        ks = [lattice' * p / a for p in points]
        bands = compute_bands(scf, ExplicitKpoints(ks); n_bands=2, tol=1e-8)
        out["levels_at_1_half_0"] = RY * bands.eigenvalues[1][1:2]
        out["levels_at_L"] = RY * bands.eigenvalues[2][1:2]
    end
    out["seconds"] = round(seconds; digits=1)
    out["peak_memory_GB"] = round(Sys.maxrss() / 1e9; digits=2)
    results[name] = out
    save()
    println(name, ": ", out["energy"], " Ry, ", out["seconds"], " s, ", out["peak_memory_GB"], " GB")
    flush(stdout)
end

check_model()
stop = isempty(ARGS) ? Inf : parse(Float64, ARGS[1])  # optional: only cutoffs up to this, Ha
for Ecut in (100, 150, 200, 250, 300, 350)
    Ecut <= stop && scf_run("k4_E$Ecut", 4, Ecut)
end
if stop == Inf
    for n in (2, 6, 8)
        scf_run("k$(n)_E300", n, 300)
    end
    scf_run("k6shifted_E300", 6, 300; shift=1/2)
    scf_run("k8_E350", 8, 350; levels=true)
    scf_run("control_half_hartree_k4_E300", 4, 300; hartree=0.5)
end
