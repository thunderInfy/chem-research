# The energy per cell of the hcp helium model of notes/rhf-local-psp.md (section 1) and notes/nband-zone.md
# (section 1.2) with DFTK, in floats. PLAN.md says what is run and why; README.md how. Results go to results.toml
# after every run, and runs that are already there are skipped. Everything written is in Ry; DFTK works in Hartree.
#
#   julia run.jl        all runs            julia run.jl setup   only the checks of the setup, no energy

using DFTK, LinearAlgebra, PseudoPotentialData, TOML

setup_threading(; n_fft=1, n_blas=1, n_DFTK=1)
const OUT = joinpath(@__DIR__, "results.toml")
const RY = 2.0  # Ry per Hartree
results = isfile(OUT) ? TOML.parsefile(OUT) : Dict{String,Any}()
save() = open(io -> TOML.print(io, results; sorted=true), OUT, "w")
cpu() = ccall(:clock, Clong, ()) / 1e6  # CPU seconds of this process

# ---- the model, from the notes
const a = sqrt(27.38)
const c = a * sqrt(8 / 3)
const Z, rloc, C1, C2 = 2, 0.2, -9.11202340, 1.69836797
lattice = [a -a/2 0; 0 a*sqrt(3)/2 0; 0 0 c]  # columns a_1, a_2 at 120 degrees, a_3
positions = [[1/3, 2/3, 1/4], -[1/3, 2/3, 1/4]]
psp = PspHgh(Z, rloc, [C1, C2], Float64[], Matrix{Float64}[]; description="He GTH-PADE-q2")
helium(hartree=1.0) = Model(lattice, fill(ElementPsp(:He, psp), 2), positions;
                            terms=[Kinetic(), AtomicLocal(), Hartree(; scaling_factor=hartree)],
                            temperature=0.0, spin_polarization=:none)

# the four points of the brief, in units of (1/21, 1/21, 1/13)
const POINTS = [(0, 0, 0), (0, 3, 2), (5, 5, 1), (2, 9, 4)]
reduced(p) = [p[1] / 21, p[2] / 21, p[3] / 13]
label(p) = join(p, "_")

function check_model()
    model = helium()
    shipped = load_psp(PseudoFamily("cp2k.nc.sr.lda.v0_1.semicore.gth"), :He)
    Ω = model.unit_cell_volume
    formula1(K) = (x = K * rloc; 2 / Ω * exp(-x^2 / 2) *
                   (-4π * Z / K^2 + (2π)^1.5 * rloc^3 * (C1 + C2 * (3 - x^2))))
    Ks = range(1.0, 30.0; length=200)
    distances = [norm(lattice * (positions[j] - positions[1] + [x, y, z]))
                 for j in 1:2, x in -2:2, y in -2:2, z in -2:2]
    results["model"] = Dict(
        "volume_bohr3" => Ω, "electrons" => model.n_electrons, "symmetries" => length(model.symmetries),
        "nearest_distance_squared" => minimum(d for d in distances if d > 1e-6)^2,
        "neighbours_at_a" => count(d -> abs(d - a) < 1e-9, distances),
        "shipped_equals_note" => (shipped.Zion == Z && shipped.rloc == rloc &&
                                  shipped.cloc == [C1, C2, 0, 0] && all(isempty, shipped.h)),
        "largest_difference_from_formula_1" =>
            maximum(abs, RY / Ω .* DFTK.eval_psp_local_fourier.(Ref(psp), Ks) - formula1.(Ks)),
        "V_at_G_0" => DFTK.eval_psp_local_fourier(psp, 0.0),
        "PspCorrection_left_out" => RY * DFTK.energy_psp_correction(model),
        "Ewald_left_out" => RY * DFTK.energy_forces_ewald(model.lattice, [Z, Z], model.positions).energy)
    results["versions"] = Dict("Julia" => string(VERSION), "DFTK" => string(pkgversion(DFTK)),
                               "PseudoPotentialData" => string(pkgversion(PseudoPotentialData)))
    save()
    foreach(p -> println(p[1], " = ", p[2]), sort(collect(results["model"]); by=first))
end

"Bands 1 to 3 at the given points (reduced coordinates), in Ry, with the largest residual norm in Ha."
function levels(scf, ks)
    bands = compute_bands(scf, ExplicitKpoints(ks); n_bands=3, tol=1e-7)
    residual = 0.0
    for (ik, ham) in enumerate(Hamiltonian(bands.basis; bands.ρ).blocks)
        ψ = bands.ψ[ik][:, 1:3]
        residual = max(residual, maximum(norm, eachcol(ham * ψ - ψ * Diagonal(bands.eigenvalues[ik][1:3]))))
    end
    [RY * e[1:3] for e in bands.eigenvalues], residual
end

"The irreducible points of a Gamma-centred grid."
irreducible(model, grid) =
    [k.coordinate for k in PlaneWaveBasis(model; Ecut=5, kgrid=MonkhorstPack(grid)).kpoints]

function extrema_of(energies, ks)
    i = argmax([e[2] for e in energies])
    j = argmin([e[3] for e in energies])
    Dict{String,Any}("band_2_highest" => energies[i][2], "band_2_highest_at" => collect(Float64, ks[i]),
                     "band_3_lowest" => energies[j][3], "band_3_lowest_at" => collect(Float64, ks[j]))
end

function sweep(scf, name, grid)
    haskey(results, name) && return
    t = cpu()
    ks = irreducible(scf.basis.model, grid)
    energies, residual = Vector{Float64}[], 0.0
    for part in Iterators.partition(ks, 8)  # a few at a time, to keep the memory small
        e, r = levels(scf, collect(part))
        append!(energies, e)
        residual = max(residual, r)
    end
    out = extrema_of(energies, ks)
    merge!(out, Dict("grid" => collect(grid), "k_points" => length(ks), "largest_residual_Ha" => residual,
                     "Ecut_Ha" => scf.basis.Ecut, "cpu_seconds" => round(cpu() - t; digits=1)))
    results[name] = out
    save()
    println(name, ": ", out)
    flush(stdout)
end

function scf_run(name, grid, Ecut; hartree=1.0, with_levels=false, after=identity)
    haskey(results, name) && return
    t, wall = cpu(), time()
    basis = PlaneWaveBasis(helium(hartree); Ecut, kgrid=MonkhorstPack(collect(grid)))
    scf = self_consistent_field(basis; tol=1e-10, callback=identity)
    out = Dict{String,Any}(
        "k_grid" => collect(grid), "Ecut_Ha" => Ecut, "hartree_factor" => hartree,
        "k_points" => length(basis.kpoints), "fft_size" => collect(basis.fft_size),
        "plane_waves" => maximum(k -> length(G_vectors(basis, k)), basis.kpoints),
        "converged" => scf.converged, "iterations" => scf.n_iter,
        "density_change" => scf.history_Δρ[end],
        "energy_change" => RY * (scf.history_Etot[end] - scf.history_Etot[end-1]),
        "energy" => RY * scf.energies.total)
    for term in ("Kinetic", "AtomicLocal", "Hartree")
        out[term] = RY * scf.energies[term]
    end
    out["cpu_seconds"] = round(cpu() - t; digits=1)
    if with_levels
        t = cpu()
        energies, residual = levels(scf, reduced.(POINTS))
        out["levels"] = Dict(label(p) => e for (p, e) in zip(POINTS, energies))
        out["two_level_sums"] = Dict(label(p) => e[1] + e[2] for (p, e) in zip(POINTS, energies))
        out["levels_largest_residual_Ha"] = residual
        out["levels_cpu_seconds"] = round(cpu() - t; digits=1)
    end
    out["wall_seconds"] = round(time() - wall; digits=1)
    out["peak_memory_GB"] = round(Sys.maxrss() / 1e9; digits=2)
    after(scf)  # before the run is stored, so that a stopped run is made again as a whole
    results[name] = out
    save()
    println(name, ": ", out["energy"], " Ry, ", out["cpu_seconds"], " CPU s, ", out["peak_memory_GB"], " GB")
    flush(stdout)
end

"The error estimate of PLAN.md, from the stored runs."
function summary()
    E(name) = results[name]["energy"]
    cutoffs = [E("k443_E$x") for x in (100, 150, 200, 250, 300, 350)]
    steps = abs.(diff(cutoffs))
    last = "k885_E$FINAL"
    before = FINAL == 350 ? 300 : 250
    errors = Dict(
        "cutoff" => abs(E("k443_E$FINAL") - E("k443_E$before")),
        "k_grid" => maximum(abs(E("k885_E200") - E("k$(g)_E200")) for g in ("664", "665", "884")),
        "self_consistency" => abs(results[last]["energy_change"]),
        "additivity" => abs(E(last) - E("k885_E200") - E("k443_E$FINAL") + E("k443_E200")))
    sums(name) = results[name]["two_level_sums"]
    results["summary"] = Dict(
        "energy" => E(last), "error_estimate" => sum(values(errors)), "errors" => errors,
        "cutoff_steps_at_least_halve" => all(steps[2:end] .<= steps[1:end-1] / 2),
        "two_level_sums" => sums(last),
        "two_level_sum_errors" => Dict(
            p => abs(sums("k443_E$FINAL")[p] - sums("k443_E$before")[p]) +
                 abs(sums("k885_E200")[p] - sums("k664_E200")[p]) for p in label.(POINTS)),
        "control_moves_energy_by" => E("control_half_hartree_k443_E200") - E("k443_E200"),
        "cpu_seconds_all_runs" => sum(get(r, "cpu_seconds", 0.0) + get(r, "levels_cpu_seconds", 0.0)
                                      for r in values(results) if r isa Dict))
    save()
    foreach(p -> println(p[1], " = ", p[2]), sort(collect(results["summary"]); by=first))
end

const FINAL = 350  # Ha, cutoff of the combined run
check_model()
if isempty(ARGS)
    for Ecut in (100, 150, 200, 250, 300, 350)
        scf_run("k443_E$Ecut", (4, 4, 3), Ecut; with_levels=Ecut >= 250)
    end
    scf_run("control_half_hartree_k443_E200", (4, 4, 3), 200; hartree=0.5)
    scf_run("k664_E200", (6, 6, 4), 200; with_levels=true)
    scf_run("k665_E200", (6, 6, 5), 200)
    scf_run("k884_E200", (8, 8, 4), 200)
    scf_run("k885_E200", (8, 8, 5), 200; with_levels=true,
            after=scf -> sweep(scf, "bands_21_21_13_E200", (21, 21, 13)))
    scf_run("k885_E$FINAL", (8, 8, 5), FINAL; with_levels=true, after=function (scf)
        haskey(results, "extrema_E$FINAL") && return
        found = results["bands_21_21_13_E200"]
        ks = [found["band_2_highest_at"], found["band_3_lowest_at"]]
        energies, residual = levels(scf, ks)
        results["extrema_E$FINAL"] = Dict(
            "band_2_highest" => energies[1][2], "band_2_highest_at" => ks[1],
            "band_3_lowest" => energies[2][3], "band_3_lowest_at" => ks[2], "largest_residual_Ha" => residual)
        save()
        sweep(scf, "bands_8_8_5_E$FINAL", (8, 8, 5))
    end)
    summary()
end
