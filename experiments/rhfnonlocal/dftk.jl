# rHF ground state of a crystal with nonlocal GTH projectors, with DFTK, in floats: an independent check of estimate.py.
#
#     julia --project=experiments/rhflih/dftk experiments/rhfnonlocal/dftk.jl ar 80 4
#
# Arguments: crystal, cutoff in Ry, k-grid m, and if needed a temperature in Hartree. Uses the DFTK environment of ../rhflih/dftk. Results in Ry go to dftk.toml. V_0 = 0 and the
# ion-ion energy is left out, as in our code. The h matrices are written in Hartree, as in the CP2K file. Besides the levels on the k-grid, the
# levels at Gamma, X, L and one general point are computed in the converged potential, for the comparison with our own code.

using DFTK, LinearAlgebra, TOML

setup_threading(; n_fft=1, n_blas=1, n_DFTK=1)
const OUT = joinpath(@__DIR__, "dftk.toml")
const RY = 2.0

psp(s, Z, rloc, C, rp, h) = ElementPsp(s, PspHgh(Z, rloc, C, rp, h; description="$s GTH-PADE"))
sym(a, b, c) = [a b; b c]
argon = psp(:Ar, 8, 0.4, [-7.1], [0.31738081, 0.35161921], [sym(10.24948699, -2.16984522, 5.60251627), hcat(4.97880101)])
neon = psp(:Ne, 8, 0.19, [-27.69285182, 4.00590585], [0.17948804, 0.21491271], [sym(28.50609828, 0.41682800, -1.07624528), hcat(-0.00008991)])
silicon = psp(:Si, 4, 0.44, [-7.33610297], [0.42273813, 0.48427842], [sym(5.90692831, -1.26189397, 3.25819622), hcat(2.72701346)])
fcc(a) = a / 2 * [0 1 1; 1 0 1; 1 1 0]

const CRYSTALS = Dict("ar" => (fcc(10.04), [argon], [zeros(3)]), "ne" => (fcc(8.43), [neon], [zeros(3)]),
                      "si" => (fcc(10.26), [silicon, silicon], [fill(1/8, 3), fill(-1/8, 3)]))

name, ecut, m = ARGS[1], parse(Int, ARGS[2]), parse(Int, ARGS[3])
make(; kw...) = Model(CRYSTALS[name]...; terms=[Kinetic(), AtomicLocal(), AtomicNonlocal(), Hartree()], spin_polarization=:none, kw...)
model = make(; temperature=0.0)
N = model.n_electrons ÷ 2
basis = PlaneWaveBasis(model; Ecut=ecut / RY, kgrid=MonkhorstPack([m, m, m]))
# Neon and silicon have no gap in the starting density, so the first round may be warm; "warm" in the results says that only it was run
warm = length(ARGS) > 3 ? parse(Float64, ARGS[4]) : 0.0
if warm > 0
    basis = PlaneWaveBasis(make(; temperature=warm, smearing=Smearing.Gaussian()); Ecut=ecut / RY, kgrid=MonkhorstPack([m, m, m]))
end
seconds = @elapsed scf = self_consistent_field(basis; tol=1e-9, callback=identity, nbandsalg=FixedBands(; n_bands_converge=N + 1))
level(i, f) = RY * f(e[i] for e in scf.eigenvalues)
points = Dict("G" => zeros(3), "X" => [1/2, 1/2, 0], "L" => [1/2, 0, 0], "general" => [0.1, 0.23, 0.37])
levels = Dict(key => RY .* compute_bands(scf, ExplicitKpoints([k]); n_bands=N + 2, tol=1e-6).eigenvalues[1][1:N+2] for (key, k) in points)
results = isfile(OUT) ? TOML.parsefile(OUT) : Dict{String,Any}()
results["$name-$ecut-$m"] = Dict{String,Any}(
    "volume" => model.unit_cell_volume, "N" => N, "symmetries" => length(model.symmetries), "k_points" => length(basis.kpoints),
    "converged" => scf.converged, "energy" => RY * scf.energies.total, "bottom" => level(1, minimum), "top" => level(N, maximum),
    "next" => level(N + 1, minimum), "gap" => level(N + 1, minimum) - level(N, maximum), "warm" => warm, "seconds" => round(seconds; digits=1),
    "direct" => RY * minimum(e[N+1] - e[N] for e in scf.eigenvalues),
    "levels" => levels, "DFTK" => string(pkgversion(DFTK)), "Julia" => string(VERSION))
open(io -> TOML.print(io, results; sorted=true), OUT, "w")
println(results["$name-$ecut-$m"])
