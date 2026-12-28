# The levels at the three k-points with DFTK, at the W of kpoint.py. Independent of our code: lattice, plane waves, kinetic energy, FFTs, eigensolver.
# Also DFTK's own AtomicLocal + Hartree for our density against that W: structure factor, volume, pseudopotential, Hartree factor.
#
#     uv run experiments/rhfhcp/levels_input.py
#     julia --project=experiments/rhflih/dftk experiments/rhfhcp/levels.jl 700        # cutoff in Ry; 700 and 900 are independent
#
# Results in Ry go to levels-<cutoff>.toml.

using DFTK, LinearAlgebra, TOML

setup_threading(; n_fft=1, n_blas=1, n_DFTK=1)
const RY = 2.0
const G2 = 711.0                                                              # cutoff of W, in units of (2 pi/a)^2
ecut = parse(Int, ARGS[1])

a = 7.4 / sqrt(2)
lattice = [a -a/2 0; 0 sqrt(3)/2*a 0; 0 0 sqrt(8/3)*a]
psp = PspHgh(2, 0.2, [-9.11202340, 1.69836797], Float64[], Matrix{Float64}[]; description="He GTH-PADE-q2")
atoms, site = fill(ElementPsp(:He, psp), 2), [1/3, 2/3, 1/4]
ks = ExplicitKpoints([[0, 0, 0], [10/41, 10/41, 0], [13/41, 7/41, 5/24]])

W, rho = Dict{NTuple{3,Int},Float64}(), Dict{NTuple{3,Int},Float64}()
for line in eachline(joinpath(@__DIR__, "..", "..", "cache", "rhfhcp-operator.txt"))
    x = split(line)
    G = Tuple(parse.(Int, x[1:3]))
    W[G], rho[G] = parse(Float64, x[4]), parse(Float64, x[5])
end

# f(r) = sum of f_G exp(iGr); DFTK's basis functions carry a factor 1/sqrt(volume)
on_grid(basis, f) = irfft(basis, complex([f(Tuple(G)) for G in G_vectors(basis)]) .* sqrt(basis.model.unit_cell_volume))
coefficients(basis, V) = fft(basis, V) ./ sqrt(basis.model.unit_cell_volume)

# --- DFTK's potential for our density
full = Model(lattice, atoms, [site, -site]; terms=[Kinetic(), AtomicLocal(), Hartree()], temperature=0.0, spin_polarization=:none)
basis = PlaneWaveBasis(full; Ecut=ecut / RY, kgrid=ks)
volume = full.unit_cell_volume
density = reshape(on_grid(basis, G -> (G == (0, 0, 0) ? 4.0 : get(rho, G, 0.0)) / volume), basis.fft_size..., 1)
c = RY .* coefficients(basis, DFTK.total_local_potential(Hamiltonian(basis; ρ=density))[:, :, :, 1])
norm2(G) = sum(abs2, full.recip_lattice * collect(G)) / (2pi / a)^2
inside = [(Tuple(G), x) for (G, x) in zip(G_vectors(basis), c) if 0 < norm2(G) <= G2 * (1 + 1e-12)]
differences = [abs(x - W[G]) for (G, x) in inside]
results = Dict{String,Any}("operator" => Dict("coefficients" => length(inside), "ours" => length(W), "largest_difference" => maximum(differences),
                                              "sum_of_differences" => sum(differences), "volume" => volume))
println(results["operator"]); flush(stdout)

# --- the levels at our W
V = on_grid(basis, G -> get(W, G, 0.0) / RY)
b = PlaneWaveBasis(Model(lattice; n_electrons=4, terms=[Kinetic(), DFTK.ExternalFromValues(V)], spin_polarization=:none);
                   basis.Ecut, basis.fft_size, kgrid=ks)
zero_density = zeros(b.fft_size..., 1)
seconds = @elapsed bands = compute_bands(b, ks; n_bands=3, tol=1e-9, maxiter=300, ρ=zero_density)
H = Hamiltonian(bands.basis; ρ=zero_density)
residuals = [[norm(H[i] * ψ[:, n:n] - e[n] * ψ[:, n:n]) for n in 1:3] for (i, (ψ, e)) in enumerate(zip(bands.ψ, bands.eigenvalues))]
results["levels"] = Dict("Ecut_Ry" => ecut, "fft_size" => collect(b.fft_size), "plane_waves" => [length(G_vectors(b, k)) for k in bands.basis.kpoints],
                         "levels" => [RY .* e[1:3] for e in bands.eigenvalues], "sums" => [RY * (e[1] + e[2]) for e in bands.eigenvalues],
                         "residuals_Ha" => residuals, "seconds" => round(seconds; digits=1),
                         "DFTK" => string(pkgversion(DFTK)), "Julia" => string(VERSION))
open(io -> TOML.print(io, results; sorted=true), joinpath(@__DIR__, "levels-$ecut.toml"), "w")
println(results["levels"])
println("peak memory ", round(Sys.maxrss() / 1e9; digits=2), " GB")
