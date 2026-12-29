# The sums of the two lowest levels at four k-points with DFTK, at OUR fixed density experiments/rhfhcp/rho.json,
# without a self-consistent step. Results in Ry go to fixed_density.toml. Same model as run.jl.
#
#   julia fixed_density.jl setup   only the checks of the density          julia fixed_density.jl   everything
#
# Why. At all four points DFTK's sums at its own self-consistent density (results.toml, k885_E350) lie above our
# interval [l, ubar] (runs/hcp-21-21-13/rows.csv), by 1.06e-6 to 1.35e-6 Ry. DFTK's own error estimate for them is below 1e-7.
# The guess: l and ubar belong to the Hamiltonian of the fixed density rho.json, and a level moves to first order
# with the density, the energy only to second.
#
# Written before the first run. If the guess is right, the sums computed here lie in [l, ubar] up to the cutoff error,
# taken as the change of the sum from 300 to 350 Ha. If they do not, the guess is wrong or incomplete, and nothing here is adjusted.
#
# One known difference is measured too: our potential is cut at |G|^2 <= 711 (2 pi/a)^2, DFTK's is not. So each sum is
# computed twice, with DFTK's full potential of our density ("full") and with the same potential cut there ("cut").
# [l, ubar] is for the cut one.

using DFTK, LinearAlgebra, TOML

setup_threading(; n_fft=1, n_blas=1, n_DFTK=1)
const RY = 2.0
const G2 = 711.0  # cutoff of our potential, in (2 pi/a)^2
const a = sqrt(27.38)
const c = a * sqrt(8 / 3)
lattice = [a -a/2 0; 0 a*sqrt(3)/2 0; 0 0 c]
site = [1/3, 2/3, 1/4]
psp = PspHgh(2, 0.2, [-9.11202340, 1.69836797], Float64[], Matrix{Float64}[]; description="He GTH-PADE-q2")
model = Model(lattice, fill(ElementPsp(:He, psp), 2), [site, -site];
              terms=[Kinetic(), AtomicLocal(), Hartree()], temperature=0.0, spin_polarization=:none)
const POINTS = [(0, 0, 0), (0, 3, 2), (5, 5, 1), (2, 9, 4)]  # in units of (1/21, 1/21, 1/13)
label(p) = join(p, "_")
ks = ExplicitKpoints([[p[1] / 21, p[2] / 21, p[3] / 13] for p in POINTS])

# ---- our density: electrons per cell, value/2^bits at one G per orbit, rho_0 = 4 not listed.
# An operation (M, f) takes G (a row) to G M with the sign (-1)^(l f), l the third index of G.
function group()
    generators = [([0 -1 0; 1 -1 0; 0 0 1], 0), ([0 1 0; 1 0 0; 0 0 -1], 0), ([-1 0 0; 0 -1 0; 0 0 -1], 0), ([1 0 0; 0 1 0; 0 0 -1], 1)]
    found = Set([([1 0 0; 0 1 0; 0 0 1], 0)])
    while true
        more = union(found, Set((M * R, xor(f, e)) for (M, f) in found for (R, e) in generators))
        length(more) == length(found) && return found
        found = more
    end
end

function our_density()
    text = read(joinpath(@__DIR__, "..", "..", "rhfhcp", "rho.json"), String)
    bits = parse(Int, match(r"\"bits\": (\d+)", text)[1])
    rho = Dict((0, 0, 0) => 4.0)
    for m in eachmatch(r"\"(-?\d+) (-?\d+) (-?\d+)\": (-?\d+)", text)
        G, value = parse.(Int, m.captures[1:3]), parse(Int, m[4]) / 2.0^bits
        for (M, f) in group()
            image, x = Tuple(vec(G' * M)), isodd(G[3] * f) ? -value : value
            get!(rho, image, x) == x || error("two values at $image")
        end
    end
    rho
end

# f(r) = sum of f_G exp(iGr); DFTK's basis functions carry a factor 1/sqrt(volume)
on_grid(basis, f) = irfft(basis, complex([f(G) for G in G_vectors(basis)]) .* sqrt(basis.model.unit_cell_volume))
coefficients(basis, V) = fft(basis, V) ./ sqrt(basis.model.unit_cell_volume)
norm2(G) = sum(abs2, model.recip_lattice * collect(G)) / (2pi / a)^2

"The density on DFTK's grid, and the checks that can fail."
function density(basis, rho, checks)
    waves = Set(Tuple(G) for G in G_vectors(basis))
    all(in(waves), keys(rho)) || error("a coefficient does not fit on the FFT grid")
    ρ = reshape(on_grid(basis, G -> get(rho, Tuple(G), 0.0) / model.unit_cell_volume), basis.fft_size..., 1)
    asymmetry(ρ) = maximum(abs, DFTK.symmetrize_ρ(basis, ρ; model.symmetries) - ρ) / maximum(abs, ρ)
    wrong = reshape(on_grid(basis, G -> (isodd(G[3]) ? abs : identity)(get(rho, Tuple(G), 0.0)) / model.unit_cell_volume), basis.fft_size..., 1)
    # the symmetry allows two pairs of sites, (1/3, 2/3, 1/4) and (2/3, 1/3, 1/4): the electrons must be at the atoms
    at(r) = sum(x * cos(2pi * dot(G, r)) for (G, x) in rho) / model.unit_cell_volume
    out = Dict("coefficients" => length(rho), "largest_G2" => maximum(norm2, keys(rho)), "electrons" => sum(ρ) * basis.dvol,
               "symmetries" => length(model.symmetries), "relative_asymmetry" => asymmetry(ρ),
               "relative_asymmetry_with_wrong_signs" => asymmetry(wrong),
               "density_at_atom" => at(site), "density_at_empty_site" => at([2/3, 1/3, 1/4]), "lowest_on_grid" => minimum(ρ))
    checks["E$(Int(basis.Ecut))"] = out
    println(out); flush(stdout)
    abs(out["electrons"] - 4) < 1e-10 || error("the density does not integrate to 4")
    out["symmetries"] == 24 && out["relative_asymmetry"] < 1e-10 < out["relative_asymmetry_with_wrong_signs"] || error("the density does not have the crystal's symmetry")
    out["density_at_atom"] > 10 * abs(out["density_at_empty_site"]) || error("the electrons are not at the atoms")
    ρ
end

"The sums of levels 1 and 2 in Ry, and the largest residual in Ha."
function sums(basis, ρ)
    bands = compute_bands(basis, ks; n_bands=3, tol=1e-9, maxiter=300, ρ)
    residual = 0.0
    for (ik, ham) in enumerate(Hamiltonian(bands.basis; ρ).blocks)
        ψ = bands.ψ[ik][:, 1:3]
        residual = max(residual, maximum(norm, eachcol(ham * ψ - ψ * Diagonal(bands.eigenvalues[ik][1:3]))))
    end
    Dict(label(p) => RY * (e[1] + e[2]) for (p, e) in zip(POINTS, bands.eigenvalues)), residual
end

results = Dict{String,Any}("checks" => Dict{String,Any}())
save() = open(io -> TOML.print(io, results; sorted=true), joinpath(@__DIR__, "fixed_density.toml"), "w")
rho = our_density()

for Ecut in (200, 300, 350)
    basis = PlaneWaveBasis(model; Ecut, kgrid=ks)
    ρ = density(basis, rho, results["checks"])
    ARGS == ["setup"] && continue
    full, r1 = sums(basis, ρ)
    V = DFTK.total_local_potential(Hamiltonian(basis; ρ))[:, :, :, 1]
    V_G = coefficients(basis, V)
    kept = [norm2(G) <= G2 * (1 + 1e-12) for G in G_vectors(basis)]
    V_cut = irfft(basis, complex(V_G .* kept) .* sqrt(model.unit_cell_volume))
    cut_basis = PlaneWaveBasis(Model(lattice; n_electrons=4, terms=[Kinetic(), DFTK.ExternalFromValues(V_cut)], spin_polarization=:none);
                               Ecut, basis.fft_size, kgrid=ks)
    cut, r2 = sums(cut_basis, zeros(basis.fft_size..., 1))
    results["E$Ecut"] = Dict("Ecut_Ha" => Ecut, "fft_size" => collect(basis.fft_size), "full" => full, "cut" => cut,
                             "largest_residual_Ha" => max(r1, r2), "peak_memory_GB" => round(Sys.maxrss() / 1e9; digits=2))
    save()
    println("E$Ecut ", results["E$Ecut"]); flush(stdout)
end

if ARGS != ["setup"]
    interval = Dict{String,Vector{Float64}}()
    for line in eachline(joinpath(@__DIR__, "..", "runs", "hcp-21-21-13", "rows.csv"))
        x = split(line, ',')
        startswith(x[1], "k ") && (interval[join(split(x[2]), "_")] = parse.(Float64, x[4:5]))
    end
    own = TOML.parsefile(joinpath(@__DIR__, "results.toml"))
    results["comparison"] = Dict(label(p) => begin
        q = label(p)
        (l, ubar), x = interval[q], results["E350"]
        Dict("l" => l, "ubar" => ubar, "inside_cut" => l <= x["cut"][q] <= ubar, "inside_full" => l <= x["full"][q] <= ubar,
             "cut_minus_l" => x["cut"][q] - l, "ubar_minus_cut" => ubar - x["cut"][q],
             "cutoff_error" => abs(x["cut"][q] - results["E300"]["cut"][q]), "full_minus_cut" => x["full"][q] - x["cut"][q],
             "own_density_minus_ours_E200" => own["k885_E200"]["two_level_sums"][q] - results["E200"]["full"][q],
             "own_density_minus_ours_E350" => own["k885_E350"]["two_level_sums"][q] - x["full"][q])
    end for p in POINTS)
    results["versions"] = Dict("DFTK" => string(pkgversion(DFTK)), "Julia" => string(VERSION))
    save()
    foreach(p -> println(p[1], " ", p[2]), results["comparison"])
end
