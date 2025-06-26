export mannan
mannan = SegmentSelection(
    "Mannan",
    """
        AN1 AN2 AN3 AN4 AN5 AN6 AN7 AN8 AN9 AN10 AN11 AN12 AN13 AN14 AN15 AN16 AN17 AN18 AN19 AN20 AN21 AN22 AN23 AN24
        AN31 AN32 AN33
        MA25 MB25 MC25 MA26 MB26 MC26 MA27 MB27 MC27 MA28 MB28 MC28 MA29 MB29 MC29 MA30 MB30 MC30
        MA25 MB25 MC25 MA26 MB26 MC26 MA27 MB27 MC27 MA28 MB28 MC28 MA29 MB29 MC29 MA30 MB30 MC30
        AN1 AN2 AN3 AN4 AN5 AN6 AN7 AN8 AN9 AN10 AN11 AN12 AN13 AN14 AN15 AN16 AN31 AN32 MA25 MB25 MC25 MA26 MB26 MC26 MA27 MB27 MC27 MA28 MB28 MC28
        AN17 AN18 AN19 AN20 AN21 AN22 AN23 AN24 AN33 MA29 MB29 MC29 MA30 MB30 MC30
    """
)

export mannan_ring 
function mannan_ring(at)
    mannan(at) && (name(at) in ("C1", "C2", "C3", "C4", "C5", "O5"))
end

export plot_xylan_and_mannan_vs_lignin_rings
function plot_xylan_and_mannan_vs_lignin_rings(
    r = load("$src_dir/results/xylan_and_mannan_vs_lignin.json"),
    ats = read_pdb("$src_dir/completa/pcw.pdb")
)
    plt = plot(MolSimStyle, palette=:okabe_ito)
    xyl = select(ats, xylan_ring)
    man = select(ats, mannan_ring)
    c_xylan = contributions(r, SoluteGroup(xyl); type=:coordination_number)
    c_mannan = contributions(r, SoluteGroup(man); type=:coordination_number)
    nres = length(eachresidue(xyl)) + length(eachresidue(man))
    plot!(plt, r.d, c_xylan ./ r.coordination_number,
    #plot!(plt, r.d, nres * c_xylan ./ r.coordination_number ./ length(eachresidue(xyl)),
        label="Xylan - Lignin", lw=2,
    )
    plot!(plt, r.d, c_mannan ./ r.coordination_number;
    #plot!(plt, r.d, nres * c_mannan ./ r.coordination_number ./ length(eachresidue(man)),
        label="Mannan - Lignin", lw=2,
    )
    plot!(plt, xlims=(3,10))
    plot!(plt, xlabel="distance / Å")
    plot!(plt, ylabel=L"N / N_\textrm{(xylan+mannan)}")
    return plt
end

export plot_macrofiber_xylan_and_mannan_rings
function plot_macrofiber_xylan_and_mannan_rings(
    ats = read_pdb("$src_dir/completa/pcw.pdb"),
    r_xyl = load("$src_dir/results/macrofiber_xylan-rings.json"),
    r_man = load("$src_dir/results/macrofiber_mannan-rings.json")
)
    plt = plot(MolSimStyle; palette=:okabe_ito)
    s = r_xyl.coordination_number .+ r_man.coordination_number   
    plot!(plt, r_xyl.d, r_xyl.coordination_number ./ s; label="Xylan - Cellulose", lw=2)
    plot!(plt, r_man.d, r_man.coordination_number ./ s; label="Mannan - Cellulose", lw=2)
    plot!(plt,
        xlims=(1.5, 10),
        ylims=(0.2, 0.8),
        xlabel="Distance / Å",
        ylabel=L"N / N_\textrm{(xylan + mannan)}"
    )
    return plt
end

export run_mm
function run_mm(;ats=read_pdb("./src/completa/pcw.pdb"))
    r = coordination_number(
        "./src/completa/pcw.dcd", 
        AtomSelection(select(ats, mannan_ring); natomspermol=6), 
        Options(bulk_range=(40,42))
    )
    save("$src_dir/results/mannan_ring-mannan_ring.json", r)
end
