

export lignin_solvated, lignin_fiber, lignin_crosslinked

lignin_solvated = SegmentSelection("lignin-solvated",
  " J1 J2 J3 J4 J5 J6 J7 J8 J9 J10 J11 J13 
    J14 J17 J20 J22 J26 J28 J34 J40 J42 J48 
    J49 J51 J52 J53 J55 J57 J60 J65 J69 J71 
    J73 J74 J75 J76 J77 J78 J79 J82 J83 J84 
    J88 J89 J90 J91 J95 J96 K1 K2 K3 K4 K5 
    K6 K7 K8 K9 K10 K11 K13 K14 K17 K20 K22 
    K26 K28 K34 K40 K42 K48 K49 K51 K52 K53 
    K55 K57 K60 K65 K69 K71 K73 K74 K75 K76 
    K77 K78 K79 K82 K83 K84 K88 K89 K90 K91 
    K95 K96 L1 L2 L3 L4 L5 L6 L7 L8 L9 L10 
    L11 L13 L14 L17 L20 L22 L26 L28 L34 L40 
    L42 L48 L49 L51 L52 L53 L55 L57 L60 L65 
    L69 L71 L73 L74 L75 L76 L77 L78 L79 L82 
    L83 L84 L88 L89 L90 L91 L95 L96 "  
)

lignin_fiber = SegmentSelection("lignin-fiber",
  " L12A L15A L19A L23A L25A L27A L29A L32A 
    L44A L45A L46A L56A L64A L66A L68A L70A 
    L85A L87A L92A L98A 
    L12B L15B L19B L23B L25B L27B L29B L32B 
    L44B L45B L46B L56B L64B L66B L68B L70B 
    L85B L87B L92B L98B 
    L12C L15C L19C L23C L25C L27C L29C L32C 
    L44C L45C L46C L56C L64C L66C L68C 70C 
    85C 87C 92C 98C "
) 

lignin_crosslinked = SegmentSelection("lignin-crosslinked",
  " J4 J16 J18 J21 J24 J30 J31 J35 J36 
    J37 J33 J38 J39 J41 J43 J47 J50 
    J54 J58 J59 J61 J62 J63 J67 
    J72 J80 J81 J86 J93 J94 J97 
    J99 K4 K16 K18 K21 K24 K30 K31 
    K35 K36 K37 K33 K38 K39 K41 
    K43 K47 K50 K54 K58 K59 K61 
    K62 K63 K67 K72 K80 K81 K86 
    K93 K94 K97 K99 L4 L16 L18 
    L21 L24 L30 L31 L35 L36 L37 
    L33 L38 L39 L41 L43 L47 L50 
    L54 L58 L59 L61 L62 L63 L67 
    L72 L80 L81 L86 L93 L94 L97 
    L99 "
)

export lignin_ring
function lignin_ring(at)
    (lignin_solvated(at) || lignin_crosslinked(at) || lignin_fiber(at)) &&
    name(at) in ("C6", "C5", "C4", "C3", "C2", "C1")
end


export plot_guai_lignin_solvated
function plot_guai_lignin_solvated()
    plt = plot_guai(; 
        r=load("$src_dir/results/lignin-solvated.json"), 
        pdb=read_pdb("$src_dir/completa/pcw.pdb"), 
        sol=lignin_solvated
    )
    savefig(plt, "$src_dir/figures/guai_water/lignin-solvated.png")
    return plt
end

export plot_guai_lignin_fiber
function plot_guai_lignin_fiber()
    plt = plot_guai(; 
        r=load("$src_dir/results/lignin-fiber.json"), 
        pdb=read_pdb("$src_dir/completa/pcw.pdb"), 
        sol=lignin_fiber
    )
    savefig(plt, "$src_dir/figures/guai_water/lignin-fiber.png")
    return plt
end

export plot_guai_lignin_crosslinked
function plot_guai_lignin_crosslinked()
    plt = plot_guai(; 
        r=load("$src_dir/results/lignin-crosslinked.json"), 
        pdb=read_pdb("$src_dir/completa/pcw.pdb"), 
        sol=lignin_crosslinked
    )
    savefig(plt, "$src_dir/figures/guai_water/lignin-crosslinked.png")
    return plt
end

export plot_guai
function plot_guai(;
    r = load("$src_dir/results/lignin-solvated.json"),
    pdb = read_pdb("$src_dir/completa/pcw.pdb"),
    sol = lignin_solvated,
)

    groups = OrderedDict(
        "Guaiacyl" => at -> sol(at) && resname(at) == "GUAI",
        "Aromatic" => at -> sol(at) && name(at) in ["C6", "C5", "C4", "C3", "C2", "C1", "H6", "H2"],
        "Aliphatic chain" => at -> sol(at) && name(at) in ["H7", "C7", "C8", "H8", "C9", "H91", "H92"],
        "Methyl" => at -> sol(at) && name(at) in ["C10", "H101", "H102", "H103"],
        "Hydroxil (1)" => at -> sol(at) && name(at) in ["O7", "HO7"],
        "Hydroxil (2)" => at -> sol(at) && name(at) in ["O9", "HO9"],
        "O (ether bridge)" => at -> sol(at) && name(at) in ["O4"],
        "O (methyl ether)" => at -> sol(at) && name(at) in ["O3"],


    )
    ref = contributions(r, SoluteGroup(select(pdb, groups["Guaiacyl"])); type=:coordination_number)

    default(lw=2)
    plt = plot(MolSimStyle; palette=:okabe_ito)
    for (key, sel) in groups
        if key == "Guaiacyl"
            continue
        end
        c = contributions(r, SoluteGroup(select(pdb, sel)); type=:coordination_number) ./ ref
        plot!(plt, r.d, c, label=key)
    end
    plot!(plt,
#        size=(400,300),
        xlims=(1.5,4),
        ylims=(0, 0.6),
        xlabel="Distance / Å",
        ylabel=latexstring("N / N^\\textrm{Guaiacyl}_\\textrm{"*sol.name*"}"),
        legend_title="Guaiacyl groups",
        dpi=300,
    )
    return plt
end
    