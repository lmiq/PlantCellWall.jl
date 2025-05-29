

function run_fibrils(; 
    pdb = read_pdb("./completa/pcw.pdb"), 
    #dcd = "./completa/54frames.dcd",
    dcd = "./completa/pcw.dcd",
)
    solvent = AtomSelection(select(pdb, "resname TIP3"); natomspermol=3)
    fibrils() = ["A", "B", "C", "D", "E", "F", "G"]
    plt = plot()
    display(plt)
    local rA
    for f in fibrils()
        solute = AtomSelection(
            cellulose_fibril(pdb, f); nmols=1,
            group_atom_indices = Vector{Int}[],
            group_names = String[],
        )
        if !isfile("./results/R_fibril_$f.json")
            R = coordination_number(
                dcd, solute, solvent, 
                Options(
                    bulk_range=(20,25), 
                    nthreads=14,
                    #lastframe=10,
                ),
            )
            save("./results/R_fibril_$f.json", R)
        else
            R = load("./results/R_fibril_$f.json")
        end
        if f == "A"
            rA = R
        end
        plot!(MolSimStyle, 
            R.d, R.coordination_number ./ rA.coordination_number; 
            label=f
        )
        display(plt)
    end
    plot!(plt,
        xlabel="Distance from surface / Å",
        ylabel=L"N / N_A",
        xlims=(0,rA.d),
        ylims=(0.8, 1.4),
    )
    display(plt)
    return plt
end

function cellulose_fibril(pdb, c)
    f = select(pdb, at -> begin
            cname = segname(at)[1:1]
            cnum = tryparse(Int, segname(at)[2:end])
            return c == cname && cnum in 5:30
        end
    )
    length(eachsegment(f)) == 18 || @warn "wrong fibril count"
    return f
end

macrofiber = SegmentSelection("macrofiber","
    A5 A6 A7 A11 A12 A13 A14 A15 A16 A19 A20 A21 A22 A23 A24 A28 A29 A30 
    B5 B6 B7 B11 B12 B13 B14 B15 B16 B19 B20 B21 B22 B23 B24 B28 B29 B30 
    C5 C6 C7 C11 C12 C13 C14 C15 C16 C19 C20 C21 C22 C23 C24 C28 C29 C30 
    D5 D6 D7 D11 D12 D13 D14 D15 D16 D19 D20 D21 D22 D23 D24 D28 D29 D30 
    E5 E6 E7 E11 E12 E13 E14 E15 E16 E19 E20 E21 E22 E23 E24 E28 E29 E30 
    F5 F6 F7 F11 F12 F13 F14 F15 F16 F19 F20 F21 F22 F23 F24 F28 F29 F30 
    G5 G6 G7 G11 G12 G13 G14 G15 G16 G19 G20 G21 G22 G23 G24 G28 G29 G30
")


