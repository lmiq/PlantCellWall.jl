export xylan
xylan = SegmentSelection(
    "Xylan",
    """
        XY1 XY2 XY3 XY4 XY5 XY6 XY7 XY8 XY9 XY10 XY11 XY12 XY13 XY14 XY15 XY16
        XY21 XY22 XA17 XB17 XC17 XA18 XB18 XC18 XA19 XB19 XC19 XA20 XB20 XC20
        XA17 XB17 XC17 XA18 XB18 XC18 XA19 XB19 XC19 XA20 XB20 XC20
    """
)

export xylan_ring
function xylan_ring(at)
    xylan(at) && 
        (resname(at) in ("BXYL", "GLCA") && name(at) in ("C1", "C2", "C3", "C4", "C5", "O5")) ||
        (resname(at) == "AARB" && name(at) in ("C1", "C2", "C3", "C4", "O4"))
end

export xylan_ring_with_h
function xylan_ring_with_h(at)
    xylan(at) && ( 
        (name(at) in ("H1", "H2", "H3", "H4", "H51", "H52")) ||
        (name(at) in ("C1", "C2", "C3", "C4", "C5", "O5"))
    )
end

# BXYL Xylanose - matrix - 2880
# GLCA Glucuronic acid - decoration ~ 8 residues of xylan has one glucuronic acid - 510
# AARB Arabinose - decoration - 300

export plot_xylan_lignin_rings
function plot_xylan_lignin_rings(;
    r = load("$src_dir/results/xylan_ring-lignin_ring.json"),
    pdb = read_pdb("$src_dir/completa/pcw.pdb"),
    sol = xylan,
)
    plt = plot(MolSimStyle; palette=:okabe_ito)
    plot!(plt, 
        r.d,
        r.coordination_number
    )
    return plt
end

export run_xx
function run_xx(;ats=read_pdb("./src/completa/pcw.pdb"))
    r = coordination_number(
        "./src/completa/pcw.dcd", 
        AtomSelection(select(ats, xylan_ring); natomspermol=6), 
        Options(bulk_range=(40,42))
    )
    save("$src_dir/results/xylan_ring-xylan_ring.json", r)
end

export plot_rxx_rmm 
function plot_rxx_rmm()
    r_xx = load("$src_dir/results/xylan_ring-xylan_ring.json")
    r_mm = load("$src_dir/results/mannan_ring-mannan_ring.json")
    r_mx = load("$src_dir/results/mannan_ring-xylan_ring.json")
    s = r_xx.coordination_number .+ r_mm.coordination_number
    plt = plot(MolSimStyle; palette=:okabe_ito)
#    plot!(plt, r_xx.d, r_xx.coordination_number; label="Xylan - Xylan", lw=2)
#    plot!(plt, r_mm.d, r_mm.coordination_number; label="Mannan - Mannan", lw=2)
    i = findfirst(>(2), r_mm.coordination_number)
    @show i
    hline!([1]; label="", lw=2, ls=:dash, lc=:gray)
    plot!(plt, 
        r_mm.d[i:end], 
        r_xx.coordination_number[i:end] ./ r_mm.coordination_number[i:end]; 
        label="(Xylan-Xylan)/(Mannan-Mannan)", 
        lw=2
    )
    plot!(plt, 
        r_mx.d[i:end], 
        r_mx.coordination_number[i:end] ./ r_mm.coordination_number[i:end]; 
        label="(Mannan-Xylan)/(Mannan-Mannan)", 
        lw=2,
    )
    plot!(xlims=(5, 40))
    plot!(xlabel="Distance / Å")
    plot!(ylabel=L"N / N_\textrm{(mannan-mannan)}")
    return plt
end

export plot_rm_rx
function plot_rm_rx()
    r_mx = load("$src_dir/results/mannan_ring-xylan_ring.json")
    plt = plot(MolSimStyle; palette=:okabe_ito)
    r_mm = load("$src_dir/results/mannan_ring-mannan_ring.json")
    i = findfirst(>(2), r_mm.coordination_number); @show i
    plot!(plt, 
        r_mx.d[i:end], 
        r_mx.coordination_number[i:end] ./ r_mm.coordination_number[i:end]; 
        lw=2,
    )
    plot!(xlims=(5, 40))
    plot!(xlabel="Distance / Å")
    plot!(ylabel=L"N_\textrm{(xylan-mannan)} / N_\textrm{(mannan-mannan)}")
    return plt
end

export plot_macrofiber_xylan_rings
function plot_macrofiber_xylan_rings(;
    ats = read_pdb("$src_dir/completa/pcw.pdb"),
    r = load("$src_dir/results/macrofiber_xylan-rings.json")
)
    c = resdidue_contributions(r, SoluteGroup(select(ats, "segname G24")))
    
    return plt
end
