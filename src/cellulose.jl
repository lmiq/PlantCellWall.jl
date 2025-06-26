
export macrofiber
macrofiber = SegmentSelection("macrofiber", 
    "A5 A6 A7 A11 A12 A13 A14 A15 A16 A19 A20 A21 A22 A23 A24 A28 A29 A30 
     B5 B6 B7 B11 B12 B13 B14 B15 B16 B19 B20 B21 B22 B23 B24 B28 B29 B30 
     C5 C6 C7 C11 C12 C13 C14 C15 C16 C19 C20 C21 C22 C23 C24 C28 C29 C30 
     D5 D6 D7 D11 D12 D13 D14 D15 D16 D19 D20 D21 D22 D23 D24 D28 D29 D30 
     E5 E6 E7 E11 E12 E13 E14 E15 E16 E19 E20 E21 E22 E23 E24 E28 E29 E30 
     F5 F6 F7 F11 F12 F13 F14 F15 F16 F19 F20 F21 F22 F23 F24 F28 F29 F30 
     G5 G6 G7 G11 G12 G13 G14 G15 G16 G19 G20 G21 G22 G23 G24 G28 G29 G30"
)

export run_macrofiber_water
function run_macrofiber_water()
    pdb = read_pdb("$src_dir/completa/pcw.pdb")
    solute = AtomSelection(
        select(pdb, macrofiber); 
        nmols=1,
    )
    solvent = AtomSelection(
        select(pdb, at -> resname(at) == "TIP3");
        natomspermol=3
    )
    r = coordination_number(
        "$src_dir/completa/pcw.dcd", solute, solvent, 
        Options(bulk_range=(20,25), nthreads=14)
    )
    save("$src_dir/results/macrofiber_water.json", r)
    return r
end

export run_macrofiber_xylan_and_mannan
function run_macrofiber_xylan_and_mannan()
    pdb = read_pdb("$src_dir/completa/pcw.pdb")
    solute = AtomSelection(
        select(pdb, macrofiber); 
        nmols=1,
    )
    solvent = AtomSelection(
        select(pdb, at -> xylan_ring(at) || mannan_ring(at));
        natomspermol=3
    )
    r = coordination_number(
        "$src_dir/completa/pcw.dcd", solute, solvent, 
        Options(bulk_range=(20,25), nthreads=14)
    )
    save("$src_dir/results/macrofiber_water.json", r)
    return r
end

export run_macrofiber_aromatic
function run_macrofiber_aromatic()
    pdb = read_pdb("$src_dir/completa/pcw.pdb")
    solute = AtomSelection(
        select(pdb, macrofiber); 
        nmols=1,
    )
    solvent = AtomSelection(
        select(pdb, at -> resname(at) == "GUAI" && name(at) in ["C1", "C2", "C3", "C4", "C5", "C6"]);
        natomspermol=6
    )
    r = coordination_number(
        "$src_dir/completa/pcw.dcd", solute, solvent, 
        Options(bulk_range=(20,25), nthreads=14)
    )
    save("$src_dir/results/macrofiber_aromatic.json", r)
    return r
end

export plot_macrofiber_water
function plot_macrofiber_water(; 
    r = load("$src_dir/results/macrofiber_water.json"), 
    pdb = read_pdb("$src_dir/completa/pcw.pdb"),
)
    fibrils() = ["A", "B", "C", "D", "E", "F", "G"]
    plt = plot(MolSimStyle; palette=:okabe_ito)
    display(plt)
    #ref = contributions(r, 
    #    SoluteGroup(select(pdb, at -> macrofiber(at) && segname(at)[1:1] == "A")); 
    #    type=:coordination_number
    #)
    ref = ma(r.md_count)
    for f in fibrils()
        c = contributions(r, 
            SoluteGroup(select(pdb, at -> macrofiber(at) && segname(at)[1:1] == f)); 
            type=:md_count
        )
        c = ma(c)
        plot!(r.d, c ./ ref; label=f)
        display(plt)
    end
    plot!(plt,
        title="Water - Cellulose",
        xlabel="Distance from surface / Å",
        ylabel=L"N / N_{\textrm{fiber~A}}",
#        xlims=(1.5,10),
#        ylims=(0.8, 1.5),
    )
    display(plt)
    return plt
end

export plot_eachfiber_water
function plot_eachfiber_water(; 
    r = load("$src_dir/results/macrofiber_water.json"), 
    pdb = read_pdb("$src_dir/completa/pcw.pdb"),
    dmax=5.0,
    type=:coordination_number,
)
    plt = plot(MolSimStyle; palette=:okabe_ito)
    display(plt)
    ref = contributions(r, 
        SoluteGroup(select(pdb, macrofiber)); 
        type=type,
    )
    ref = ma(ref)
    idmax = findfirst(>=(dmax), r.d)
    cn_dmax = zeros(length(macrofiber.list))
    for (ifib, f) in enumerate(macrofiber.list)
        c = contributions(r, 
            SoluteGroup(select(pdb, at -> macrofiber(at) && segname(at) == f)); 
            type=type,
        )
        c = ma(c)
        plot!(r.d[1:idmax], c[1:idmax] ./ ref[1:idmax]; label="")
        display(plt)
        cn_dmax[ifib] = c[idmax] / ref[idmax]
    end
    plot!(plt,
        title="Water - Cellulose",
        xlabel="Distance from surface / Å",
        ylabel=L"N / N_{\textrm{fiber~A}}",
#        xlims=(1.5,10),
#        ylims=(0.8, 1.5),
    )
    display(plt)
    return return cn_dmax
end

export plot_macrofiber_aromatic
function plot_macrofiber_aromatic(; 
    r = load("$src_dir/results/macrofiber_aromatic.json"), 
    pdb = read_pdb("$src_dir/completa/pcw.pdb"),
)
    fibrils() = ["A", "B", "C", "D", "E", "F", "G"]
    plt = plot(MolSimStyle; palette=:okabe_ito)
    display(plt)
    sel(at) = true
    #sel(at) = name(at) in ["H1", "H5", "H2", "H3", "H4", "H61", "H62"]
    #sel(at) = name(at) in ["HO2", "HO3", "H06"]
    ref = contributions(r, 
        SoluteGroup(select(pdb, at -> macrofiber(at) && sel(at)));        
        type=:md_count
    )
    ref = ma(ref)
    for f in fibrils()
        c = contributions(r, 
            SoluteGroup(select(pdb, at -> macrofiber(at) && sel(at) && segname(at)[1:1] == f)); 
            type=:md_count
        )
        c = ma(c)
        plot!(r.d, c ./ ref; label=f, lw=2)
        display(plt)
    end
    plot!(plt,
        xlabel="Distance from surface / Å",
        ylabel=L"N / N_{\textrm{macrofiber}}",
#        xlims=(2,5),
#        ylims=(0, 0.3),
    )
    display(plt)
    return plt
end

export plot_eachfiber_xylan
function plot_eachfiber_xylan(; 
    r = load("$src_dir/results/macrofiber_xylan-rings.json"), 
    ats = read_pdb("$src_dir/completa/pcw.pdb"),
    dmax=5.0,
    type=:coordination_number,
    seg=nothing,
)
    plt = plot(MolSimStyle; palette=:tab10)
    ref = contributions(r, 
        SoluteGroup(select(ats, macrofiber)); 
        type=type,
    )
    ref = ma(ref)
    idmax = findfirst(>=(dmax), r.d)
    cn_dmax = zeros(length(macrofiber.list))
    if isnothing(seg)
        seg_list = macrofiber.list
    else
        seg_list = filter(el -> occursin(seg, el), macrofiber.list)
    end
    @showprogress for (ifib, f) in enumerate(seg_list)
        c = contributions(r, 
            SoluteGroup(select(ats, at -> macrofiber(at) && segname(at) == f)); 
            type=type,
        )
        c = ma(c)
        plot!(r.d[1:idmax], c[1:idmax] ./ ref[1:idmax]; label=f, lw=2)
        cn_dmax[ifib] = c[idmax] / ref[idmax]
    end
    plot!(plt,
        title="Xylan - Cellulose",
        xlabel="Distance from surface / Å",
        ylabel=L"N / N_{\textrm{macrofiber}}",
#        xlims=(1.5,10),
#        ylims=(0.8, 1.5),
    )
    return plt
end

export plot_eachfiber_mannan
function plot_eachfiber_mannan(; 
    r = load("$src_dir/results/macrofiber_mannan-rings.json"), 
    ats = read_pdb("$src_dir/completa/pcw.pdb"),
    dmax=5.0,
    type=:coordination_number,
    seg=nothing,
)
    plt = plot(MolSimStyle; palette=:tab10)
    ref = contributions(r, 
        SoluteGroup(select(ats, macrofiber)); 
        type=type,
    )
    ref = ma(ref)
    idmax = findfirst(>=(dmax), r.d)
    cn_dmax = zeros(length(macrofiber.list))
    if isnothing(seg)
        seg_list = macrofiber.list
    else
        seg_list = filter(el -> occursin(seg, el), macrofiber.list)
    end
    @showprogress for (ifib, f) in enumerate(seg_list)
        c = contributions(r, 
            SoluteGroup(select(ats, at -> macrofiber(at) && segname(at) == f)); 
            type=type,
        )
        c = ma(c)
        plot!(r.d[1:idmax], c[1:idmax] ./ ref[1:idmax]; label=f, lw=2)
        cn_dmax[ifib] = c[idmax] / ref[idmax]
    end
    plot!(plt,
        title="Mannan - Cellulose",
        xlabel="Distance from surface / Å",
        ylabel=L"N / N_{\textrm{macrofiber}}",
#        xlims=(1.5,10),
#        ylims=(0.8, 1.5),
    )
    return plt
end