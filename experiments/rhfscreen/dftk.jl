# The same rHF ground state with DFTK, in floats: an independent check of estimate.py. ../rhfscreen/PLAN.md says what is compared.
#
#     julia --project=experiments/rhflih/dftk experiments/rhfscreen/dftk.jl he-hcp 200 4 3
#
# Arguments: crystal, cutoff in Ry, k-grid m and m3. Uses the DFTK environment of ../rhflih/dftk. Lattices and atoms are written down here
# again, not read from estimate.py. Results in Ry go to dftk.toml. V_0 = 0 and the ion-ion energy is left out, as in our code.

using DFTK, LinearAlgebra, TOML

setup_threading(; n_fft=1, n_blas=1, n_DFTK=1)
const OUT = joinpath(@__DIR__, "dftk.toml")
const RY, BOHR, NA = 2.0, 0.529177210903, 6.02214076e23
const BOND = 0.7414 / BOHR
const V_H2 = 23.00 / NA / (BOHR * 1e-8)^3

helium = ElementPsp(:He, PspHgh(2, 0.2, [-9.11202340, 1.69836797], Float64[], Matrix{Float64}[]; description="He GTH-PADE"))
hydrogen = ElementPsp(:H, PspHgh(1, 0.2, [-4.18023680, 0.72507482], Float64[], Matrix{Float64}[]; description="H GTH-PADE"))

function hcp(volume, molecule)
    a = cbrt(volume / sqrt(2))
    c = sqrt(8 / 3) * a
    lattice = [a -a/2 0; 0 sqrt(3)/2*a 0; 0 0 c]
    site = [1/3, 2/3, 1/4]
    molecule || return lattice, [helium, helium], [site, -site]
    u = [0, 0, BOND / 2c]
    lattice, fill(hydrogen, 4), [site + u, site - u, -site + u, -site - u]
end

function pa3(volume)
    a = cbrt(volume)
    u = BOND / 2a / sqrt(3)
    sites = [[0, 0, 0] => [1, 1, 1], [0, .5, .5] => [1, 1, -1], [.5, 0, .5] => [-1, 1, 1], [.5, .5, 0] => [1, -1, 1]]
    a * Matrix(1.0I, 3, 3), fill(hydrogen, 8), [x + s * u * d for (x, d) in sites for s in (1, -1)]
end

const CRYSTALS = Dict("he-hcp" => () -> hcp(7.4^3 / 2, false), "h2-hcp" => () -> hcp(2V_H2, true), "h2-hcp-half" => () -> hcp(V_H2, true),
                      "h2-pa3" => () -> pa3(4V_H2), "h2-pa3-half" => () -> pa3(2V_H2))

name, ecut, m, m3 = ARGS[1], parse(Int, ARGS[2]), parse(Int, ARGS[3]), parse(Int, ARGS[4])
lattice, atoms, positions = CRYSTALS[name]()
model = Model(lattice, atoms, positions; terms=[Kinetic(), AtomicLocal(), Hartree()], temperature=0.0, spin_polarization=:none)
N = model.n_electrons ÷ 2
basis = PlaneWaveBasis(model; Ecut=ecut / RY, kgrid=MonkhorstPack([m, m, m3]))
seconds = @elapsed scf = self_consistent_field(basis; tol=1e-9, callback=identity, nbandsalg=FixedBands(; n_bands_converge=N + 1))
level(i, f) = RY * f(e[i] for e in scf.eigenvalues)
results = isfile(OUT) ? TOML.parsefile(OUT) : Dict{String,Any}()
results["$name-$ecut-$m"] = Dict{String,Any}(
    "volume" => model.unit_cell_volume, "N" => N, "symmetries" => length(model.symmetries), "k_points" => length(basis.kpoints),
    "converged" => scf.converged, "energy" => RY * scf.energies.total, "bottom" => level(1, minimum), "top" => level(N, maximum),
    "next" => level(N + 1, minimum), "gap" => level(N + 1, minimum) - level(N, maximum), "seconds" => round(seconds; digits=1),
    "DFTK" => string(pkgversion(DFTK)), "Julia" => string(VERSION))
open(io -> TOML.print(io, results; sorted=true), OUT, "w")
println(results["$name-$ecut-$m"])
