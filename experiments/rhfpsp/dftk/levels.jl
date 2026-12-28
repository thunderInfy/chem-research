# lambda_1 at (1, 1/2, 0) and L with DFTK, for our W and for the W of DFTK's own run. PLAN-levels.md says what is run and why.
# Needs cache/levels-input.toml from levels_input.py. Results go to levels.toml, in Ry; runs that are there are skipped.
# Without an argument everything is run in turn. The arguments `scf` and `certificate` stop after one of the two independent parts, so
# that they can run side by side: `scf` writes only the density to cache/, `certificate` makes the runs with our density.

using DFTK, LinearAlgebra, Serialization, TOML

setup_threading(; n_fft=1, n_blas=1, n_DFTK=1)
const OUT = joinpath(@__DIR__, "levels.toml")
const SCF = joinpath(@__DIR__, "cache", "scf-density.jls")
const RY = 2.0  # Ry per Hartree
input = TOML.parsefile(joinpath(@__DIR__, "cache", "levels-input.toml"))
results = isfile(OUT) ? TOML.parsefile(OUT) : Dict{String,Any}()
save() = open(io -> TOML.print(io, results; sorted=true), OUT, "w")

# ---- the model, as in run.jl
const a = 7.4
lattice = a / 2 * [0.0 1 1; 1 0 1; 1 1 0]
psp = PspHgh(2, 0.2, [-9.11202340, 1.69836797], Float64[], Matrix{Float64}[]; description="He GTH-PADE-q2")
helium(hartree=1.0) = Model(lattice, [ElementPsp(:He, psp)], [zeros(3)];
                            terms=[Kinetic(), AtomicLocal(), Hartree(; scaling_factor=hartree)],
                            temperature=0.0, spin_polarization=:none)
ks = ExplicitKpoints([lattice' * p / a for p in ([1, 1/2, 0], [1/2, 1/2, 1/2])])

# ---- coefficients on DFTK's grid. Ours: f(r) = sum of f_G exp(iGr); DFTK's basis functions carry a factor 1/sqrt(volume).
cartesian(g) = (-g[1] + g[2] + g[3], g[1] - g[2] + g[3], g[1] + g[2] - g[3])  # reduced to units of 2 pi/a
orbit(G) = Tuple(sort(collect(abs.(G)); rev=true))
coefficients(basis, f) = fft(basis, f) ./ sqrt(basis.model.unit_cell_volume)
values_on_grid(basis, c) = irfft(basis, complex(c) .* sqrt(basis.model.unit_cell_volume))
Gs(basis) = cartesian.(G_vectors(basis))
const ORBITS = [Tuple(G) for G in input["G"]]

function certificate_density(basis)
    rho = Dict(zip(ORBITS, input["rho"]))
    rho[(0, 0, 0)] = 2.0
    c = [get(rho, orbit(G), 0.0) for G in Gs(basis)] ./ basis.model.unit_cell_volume
    reshape(values_on_grid(basis, c), basis.fft_size..., 1)
end

"The sum of DFTK's terms AtomicLocal and Hartree for the density rho, on the grid, in Ha; cut: without |G|^2 > g2."
function potential(basis, rho; cut, hartree=1.0)
    b = PlaneWaveBasis(helium(hartree); basis.Ecut, basis.fft_size, kgrid=ks)
    V = DFTK.total_local_potential(Hamiltonian(b; ρ=rho))[:, :, :, 1]
    cut || return V
    c = coefficients(b, V)
    values_on_grid(b, [sum(abs2, G) <= input["g2"] ? x : zero(x) for (G, x) in zip(Gs(b), c)])
end

"The coefficients of V against the W of kpoint.py, over the whole grid."
function compare(basis, V)
    ours = Dict(zip(ORBITS, input["W"]))
    G, c = Gs(basis), RY .* coefficients(basis, V)
    differences = [abs(x - get(ours, orbit(g), 0.0)) for (g, x) in zip(G, c)]
    Dict("largest_difference" => maximum(differences), "sum_of_differences" => sum(differences),
         "at_G_0" => real(c[1]), "coefficients" => count(g -> haskey(ours, orbit(g)), G),
         "largest_in_DFTK_beyond_cutoff" => maximum(abs(x) for (g, x) in zip(G, c) if sum(abs2, g) > input["g2"]))
end

function levels(name, basis, V; more...)
    haskey(results, name) && return
    b = PlaneWaveBasis(Model(lattice; n_electrons=2, terms=[Kinetic(), DFTK.ExternalFromValues(V)], spin_polarization=:none);
                       basis.Ecut, basis.fft_size, kgrid=ks)
    seconds = @elapsed bands = compute_bands(b, ks; n_bands=2, tol=1e-10, maxiter=300, ρ=zeros(b.fft_size..., 1))
    solver = only(bands.diagonalization)
    # The residual norms in `solver` are 0 for a vector that converged some steps before the last one, so we compute them here.
    H = Hamiltonian(bands.basis; ρ=zeros(b.fft_size..., 1))
    residuals = [norm(H[i] * ψ[:, 1:1] - bands.eigenvalues[i][1] * ψ[:, 1:1]) for (i, ψ) in enumerate(bands.ψ)]
    width(k, i) = (index = [G[i] for G in G_vectors(b, k)]; maximum(index) - minimum(index))
    spread = maximum(width(k, i) for k in bands.basis.kpoints for i in 1:3)
    results[name] = Dict{String,Any}(
        "Ecut_Ha" => basis.Ecut, "fft_size" => collect(b.fft_size), "largest_index_difference" => spread,
        "plane_waves" => [length(G_vectors(b, k)) for k in bands.basis.kpoints],
        "at_1_half_0" => RY * bands.eigenvalues[1][1], "at_L" => RY * bands.eigenvalues[2][1],
        "residuals_Ha" => residuals, "iterations" => solver.n_iter,
        "converged" => solver.converged, "seconds" => round(seconds; digits=1), (String(k) => v for (k, v) in more)...)
    save()
    println(name, ": ", results[name]["at_1_half_0"], "  ", results[name]["at_L"], "  residuals ", results[name]["residuals_Ha"])
    flush(stdout)
end

# ---- DFTK's density: the run k8_E350 of run.jl again
const FULL = PlaneWaveBasis(helium(); Ecut=350, kgrid=MonkhorstPack([8, 8, 8]))
if ARGS != ["certificate"] && !isfile(SCF)
    scf = self_consistent_field(FULL; tol=1e-10, callback=identity)
    serialize(SCF, (rho=scf.ρ, summary=Dict("energy" => RY * scf.energies.total, "converged" => scf.converged,
                                            "density_change" => scf.history_Δρ[end])))
    println("SCF: ", RY * scf.energies.total, "  peak memory ", round(Sys.maxrss() / 1e9; digits=2), " GB")
end
ARGS == ["scf"] && exit()

# ---- our density
results["intervals"] = Dict("at_1_half_0" => input["interval_at_1_half_0"], "at_L" => input["interval_at_L"])
results["versions"] = Dict("Julia" => string(VERSION), "DFTK" => string(pkgversion(DFTK)))
for Ecut in (300, 350)
    basis = PlaneWaveBasis(helium(); Ecut, kgrid=ks)
    rho = certificate_density(basis)
    A = potential(basis, rho; cut=true)
    levels("A_E$Ecut", basis, A; W=compare(basis, A))
    levels("B_E$Ecut", basis, potential(basis, rho; cut=false))
    if Ecut == 350
        levels("control_W0", basis, A .- 1e-6 / RY; change="W_0 = -1e-6 Ry")
        levels("control_hartree", basis, potential(basis, rho; cut=true, hartree=1 + 1e-5); change="Hartree part times 1 + 1e-5")
    end
end
ARGS == ["certificate"] && exit()

# ---- the runs with DFTK's density
scf = deserialize(SCF)
results["scf"] = scf.summary
levels("C_E350", FULL, potential(FULL, scf.rho; cut=true))
levels("D_E350", FULL, potential(FULL, scf.rho; cut=false))
println("peak memory ", round(Sys.maxrss() / 1e9; digits=2), " GB")
