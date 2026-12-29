# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright 2023-2026 Udo Schmitz
#
# file: lib/SparlectraDiagram/test/runtests.jl
# purpose: tests of SparlectraDiagram on a small network with a hand-written
#          layout: registration with Sparlectra, one clickable element per
#          item with a net element, symbols and colours, the errors, the
#          heatmap layer of a solved net, the legend of the voltage levels,
#          the drawing of the layout after an SCF round trip, and the
#          usage example of the README, run as written.

using Test
using Sparlectra
using SparlectraDiagram

include(joinpath(dirname(@__DIR__), "examples", "small_net.jl"))

# the group (<g ...>...</g>) that carries data-kind/data-index of an item
function group_of(svg::AbstractString, kind::Symbol, index::Int)
  m = match(Regex("<g [^<]*data-kind=\"$(kind)\" data-index=\"$(index)\".*?</g>"), svg)
  return m === nothing ? "" : m.match
end

@testset "SparlectraDiagram" begin
  @testset "registration" begin
    # loading the package registered the renderer; a removal and a new
    # registration go through the same slot
    @test layout_renderer() === netDiagramSVG
    register_layout_renderer!(nothing)
    @test layout_renderer() === nothing
    register_layout_renderer!(netDiagramSVG)
    @test layout_renderer() === netDiagramSVG
  end

  @testset "small network" begin
    net = small_net_with_layout()
    items = net.layout.diagrams[1].items
    svg = netDiagramSVG(net)
    @test startswith(svg, "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"1600.0\"")
    @test endswith(svg, "</svg>\n")
    # one clickable element per item with a net element, none for the wire
    @test count("data-kind=", svg) == count(it -> it.index != 0, items) == 11
    for it in items
      it.index == 0 && continue
      @test occursin("data-kind=\"$(it.kind)\" data-index=\"$(it.index)\"", svg)
    end
    # the call of the Web UI with both keywords, and the width
    @test layout_renderer()(net; diagram = 1, width = 800) == netDiagramSVG(net; width = 800)
    @test occursin("width=\"800.0\"", netDiagramSVG(net; width = 800))
    # names as tooltips
    @test occursin("<title>HV</title>", svg)
    @test occursin("<title>MV3</title>", svg)
    # colours by voltage level: 110 kV blue, 20 kV yellow; the transformer
    # has one circle per side in the colour of that side
    @test occursin("stroke=\"#4c8dff\" stroke-width=\"5\" data-kind=\"node\" data-index=\"$(net.busDict["HV"])\"", svg)
    @test occursin("stroke=\"#d4a017\" stroke-width=\"5\" data-kind=\"node\" data-index=\"$(net.busDict["MV"])\"", svg)
    tr = group_of(svg, :branch, 1)
    @test count("<circle", tr) == 2
    @test occursin("stroke=\"#4c8dff\"", tr) && occursin("stroke=\"#d4a017\"", tr)
    # the open switch is hollow (background fill)
    @test occursin("fill=\"#0b0f14\" stroke=\"#e6edf3\" stroke-width=\"1.5\" data-kind=\"switch\"", svg)
    # the external grid is marked E, the generator G, the load is an arrow
    @test occursin(">E</text>", svg) && occursin(">G</text>", svg)
    @test occursin("M0,-6 L0,6 M-4,1 L0,6 L4,1", svg)
    # the shunt as capacitor sign
    @test occursin("M-5,-2 L5,-2 M-5,2 L5,2 M0,-7 L0,-2", svg)
    # the network data the drawing reads, through the documented interface
    @test layout_item_info(net, items[2]).sides_kV == [110.0, 20.0]
    @test layout_item_info(net, items[7]).open
    @test layout_item_info(net, items[9]).unit === :external
    @test layout_item_info(net, items[10]).unit === :load
    @test layout_item_info(net, items[11]).unit === :generator
    @test isnan(layout_item_info(net, items[6]).vn_kV)
    # a line out of service is drawn dotted (class sld-off), like the open
    # coupler of this net
    @test count("sld-off\"", svg) == 1
    ln = items[findfirst(it -> it.kind === :branch && it.index != 0 && length(it.points) >= 2, items)]
    net.branchVec[ln.index].status = 0
    off = netDiagramSVG(net)
    net.branchVec[ln.index].status = 1
    @test count("sld-off\"", off) == 2
    @test occursin(Regex("class=\"sld-off\"[^>]*data-index=\"$(ln.index)\"|data-index=\"$(ln.index)\"[^>]*class=\"[^\"]*sld-off\""), off)
    @test occursin("(out of service)</title>", off)
    # the script that marks the lines in service without flow of a run, never
    # as out of service, and names both kinds
    @test occursin("'no flow: '", off) && occursin("'out of service: '", off) && occursin("/^[PQ] (at|towards) /", off)
    @test occursin("classList.add('sld-noflow')", off) && !occursin("classList.add('sld-off')", off)
    # a switch with an mRID names it and its position, also one the import
    # did not keep (index 0): delivered open, it is drawn hollow and clickable
    sw = items[7]
    items[7] = LayoutItem(:switch, sw.index, sw.legs, sw.points, sw.rotation, "_SW1", false)
    push!(items, LayoutItem(:switch, 0, Int[], [(5.0, 5.0)], 0.0, "_SW2", true))
    named = netDiagramSVG(net)
    items[7] = sw
    pop!(items)
    @test occursin("data-kind=\"switch\" data-index=\"$(sw.index)\" style=\"cursor:pointer\" data-mrid=\"_SW1\" data-open=\"true\"", named)
    @test occursin("fill=\"#0b0f14\" stroke=\"#e6edf3\" stroke-width=\"1.5\" data-kind=\"switch\" data-index=\"0\" style=\"cursor:pointer\" data-mrid=\"_SW2\" data-open=\"true\"><title>_SW2 (open)</title>", named)
    @test !occursin("data-mrid", svg)
  end

  @testset "errors" begin
    net = small_net_with_layout()
    @test_throws ArgumentError netDiagramSVG(net; diagram = 2)
    @test_throws ArgumentError netDiagramSVG(net; diagram = 0)
    net.layout = nothing
    @test_throws ArgumentError netDiagramSVG(net)
  end

  @testset "heatmap" begin
    (function ()
      # never solved: flat voltages and no flows give no heat layer
      net = small_net_with_layout()
      svg = netDiagramSVG(net)
      @test !occursin("data-vm=", svg) && !occursin("data-load=", svg) && !occursin("class=\"sld-hud\"", svg)
      # solved with the switch closed: runpf! alone leaves no branch flows,
      # the loadings come from the voltages on a copy; every busbar has its
      # voltage, the rated transformer (40 MVA, about 11 MVA load) its
      # loading below 80 %, the unrated line none
      net.linkVec[1].status = 1
      ite, erg = runpf!(net, 20, 1e-8, 0)
      @test erg == 0
      svg = netDiagramSVG(net)
      @test all(br -> br.fBranchFlow === nothing, net.branchVec)
      @test count("data-vm=", svg) == 4
      @test count("data-load=", svg) == 1
      @test occursin(r"data-kind=\"branch\" data-index=\"1\" style=\"cursor:pointer\" class=\"sld-l0\" data-load=\"[0-9.]+\"", svg)
      @test occursin("class=\"sld-hud\"", svg) && occursin("data-mode=\"sld-hv\"", svg) && occursin("data-mode=\"sld-hl\"", svg)
      @test occursin("getAttribute('data-mode')", svg)
      # the hook for the run values of the Web UI page, with the scales of
      # heat.jl in the script
      @test occursin("typeof B === 'object'", svg) && occursin("var LO = 0.9, HI = 1.1, NSTEP = 20;", svg) && occursin("var LB = [80.0, 90.0, 100.0];", svg) && occursin("class=\"sld-src\"", svg)
      # the flows of calcNetLosses! give the same picture
      calcNetLosses!(net)
      @test netDiagramSVG(net) == svg
      # values passed in: 0.93 pu is colour step 3, 95 % the orange class
      svg = netDiagramSVG(net; vm = fill(0.93, length(net.nodeVec)), loading = [95.0, NaN])
      @test count("class=\"sld-v3\" data-vm=\"0.93\"", svg) == 4
      @test occursin("class=\"sld-l2\" data-load=\"95.0\"", svg)
      # a busbar of one point is a dot: its heat class and the class that
      # keeps its size while zooming share one class attribute (a second
      # one would be dropped by the browser or break the SVG file)
      items = net.layout.diagrams[1].items
      items[1] = LayoutItem(:node, items[1].index, Int[], [first(items[1].points)], 0.0)
      svg = netDiagramSVG(net; vm = fill(0.93, length(net.nodeVec)), loading = [95.0, NaN])
      @test occursin(r"<circle [^>]*class=\"sld-v3 sld-mid\" data-vm=\"0.93\"", svg)
      @test !occursin(r"<[^>]* class=\"[^\"]*\"[^>]* class=\"", svg)
    end)()
  end

  @testset "voltage level legend" begin
    (function ()
      # the small net draws busbars, transformer sides, units and the shunt
      # at 110 kV (blue) and 20 kV (yellow); terminal connection and switch
      # are not coloured by level and give no grey row, an item without
      # element does
      net = small_net_with_layout()
      items = net.layout.diagrams[1].items
      infos = [layout_item_info(net, it) for it in items]
      @test SparlectraDiagram._kv_legend_rows(items, infos) == [("#4c8dff", "110 kV"), ("#d4a017", "20 kV")]
      bare = LayoutItem(:node, 0, Int[], [(0.0, 0.0), (1.0, 0.0)], 0.0)
      @test last(SparlectraDiagram._kv_legend_rows([items; bare], [infos; layout_item_info(net, bare)])) == ("#8b949e", "no voltage")
      @test SparlectraDiagram._kv_text(SparlectraDiagram._kv_round(219.99)) == "220"
      # without heatmap the legend is an overlay of its own, with heatmap it
      # sits in the one overlay group below the buttons; the zoom script
      # keeps that group in place
      svg = netDiagramSVG(net)
      @test occursin(r"<g class=\"sld-hud sld-hud-kv\"[^\n]*<g class=\"sld-leg-kv\" transform=\"translate\(8,8\)\">[^\n]*>110 kV</text>[^\n]*>20 kV</text></g></g>\n", svg)
      net.linkVec[1].status = 1
      ite, erg = runpf!(net, 20, 1e-8, 0)
      svg = netDiagramSVG(net)
      @test erg == 0
      @test count("class=\"sld-hud", svg) == 1
      @test occursin(r"<g class=\"sld-hud\"[^\n]*<g class=\"sld-leg-kv\" transform=\"translate\(8,38\)\">[^\n]*</g></g>\n", svg)
    end)()
  end

  @testset "drawing below the legend" begin
    # an object at the upper left moves the drawing below the buttons and the
    # legend; with that corner empty the margin stays as it is
    net = small_net_with_layout()
    d = net.layout.diagrams[1]
    ytop(svg) = minimum(parse(Float64, m[1]) for m in eachmatch(r"<polyline points=\"[\d.]+,([\d.]+) ", svg))
    legend_bottom(svg) = 38 + maximum(parse(Int, m[1]) for m in eachmatch(r"<g class=\"sld-leg-kv\"[^>]*><rect[^>]* height=\"(\d+)\"", svg))
    ps = [p for it in d.items for p in it.points]
    x0, y0 = minimum(first, ps), net.layout.y_down ? minimum(last, ps) : maximum(last, ps)
    x1 = maximum(first, ps)
    bar(xa, xb) = LayoutItem(:wire, 0, Int[], [(xa, y0), (xb, y0)], 0.0)
    draw(it) = (net.layout = NetLayout([NetDiagram(d.name, vcat(d.items, it))], net.layout.y_down, String[]); netDiagramSVG(net))
    svg = draw(bar(x0, x1))
    @test ytop(svg) > legend_bottom(svg)
  end

  @testset "units and shunts are joined to their busbar" begin
    # sp_case14: eight loads, three infeeds, one shunt; every connection
    # starts on the busbar, every infeed has its arrow. A terminal connection
    # of the layout that ends at a symbol replaces the drawn one.
    net = redirect_stdout(() -> importSCF(joinpath(pkgdir(Sparlectra), "data", "scf", "sp_case14.scf.json")), devnull)
    svg = netDiagramSVG(net)
    @test count("class=\"sld-con\"", svg) == 12
    @test count("class=\"sld-in\"", svg) == 3
    items = net.layout.diagrams[1].items
    unit = only(it for it in items if it.kind === :unit && it.index == 1)
    (x, y) = unit.points[1]
    net.layout = NetLayout([NetDiagram("wired", vcat(items, LayoutItem(:wire, 0, Int[], [(x, y - 10.0), (x, y)], 0.0)))], net.layout.y_down, String[])
    @test count("class=\"sld-con\"", netDiagramSVG(net)) == 11
  end

  @testset "a coupler is drawn like a line" begin
    # sp_case188: the wire through the coupler symbol has the colour and the
    # width of a 380 kV line, dotted when the coupler is open
    net = redirect_stdout(() -> importSCF(joinpath(pkgdir(Sparlectra), "data", "scf", "sp_case188.scf.json")), devnull)
    drawn(svg) = [m.match for m in eachmatch(r"<polyline [^>]*data-link=\"\d+\"[^>]*>", svg)]
    closed = drawn(netDiagramSVG(net))
    @test length(closed) == length(net.linkVec)
    @test all(l -> occursin("stroke=\"#e5484d\" stroke-width=\"2\"", l) && !occursin("sld-off", l), closed)
    net.linkVec[1].status = 0
    @test count(contains("class=\"sld-off\""), drawn(netDiagramSVG(net))) == 1
    # with a current limit it takes the colour of its loading
    if isdefined(Sparlectra, :linkLoading)
      redirect_stdout(() -> runpf!(net, 30, 1.0e-8, 0), devnull)
      Sparlectra.calcNetLosses!(net)
      Sparlectra.calcLinkFlowsKCL!(net)
      foreach(l -> Sparlectra.setLinkLimit!(l, l.status == 1 ? 2.0 * l.iFrom_kA : 1.0), net.linkVec)
      Sparlectra.setLinkLimit!(net.linkVec[2], 0.8 * net.linkVec[2].iFrom_kA)
      lines = drawn(netDiagramSVG(net))
      @test count(contains("class=\"sld-l0\" data-load=\"50.0\""), lines) == count(l -> l.status == 1, net.linkVec) - 1
      @test count(contains("class=\"sld-l3\" data-load=\"125.0\""), lines) == 1
      @test occursin("highest 125.0 % at $(net.linkVec[2].cName)", netDiagramSVG(net))
    end
    # a wire without a coupler symbol stays thin and grey
    d = net.layout.diagrams[1]
    net.layout = NetLayout([NetDiagram(d.name, filter(it -> it.kind !== :switch, d.items))], net.layout.y_down, String[])
    @test isempty(drawn(netDiagramSVG(net)))
  end

  @testset "SCF round trip" begin
    # the layout travels in the sparlectra.layout block of an SCF file; the
    # net read back draws the same picture, its switch named by the id it has
    # in the file (model.switch_positions takes that id)
    net = small_net_with_layout()
    mktempdir() do dir
      file = exportSCF(net; file = joinpath(dir, "small.scf.json"))
      back = redirect_stdout(() -> importSCF(file), devnull)
      @test back.layout !== nothing
      @test length(back.layout.diagrams[1].items) == length(net.layout.diagrams[1].items)
      switch_name = r" data-mrid=\"[^\"]*\" data-open=\"(true|false)\""
      @test count(switch_name, netDiagramSVG(back)) == 1
      @test replace(netDiagramSVG(back), switch_name => "") == netDiagramSVG(net)
    end
  end
  @testset "the README example runs as written" begin
    blocks = [String(m.captures[1]) for m in eachmatch(r"```julia\n(.*?)```"s, read(joinpath(pkgdir(SparlectraDiagram), "README.md"), String))]
    @test length(blocks) == 2
    # the first block is the installation
    @test occursin("Pkg.add([\"Sparlectra\", \"SparlectraDiagram\"])", blocks[1])
    mktempdir() do dir
      cd(dir) do
        Base.include_string(Module(), blocks[2])
        svg = read("sp_case14.svg", String)
        @test startswith(svg, "<svg")
        # the solved case carries the values of the heatmap
        @test occursin("data-vm=", svg) && occursin("data-load=", svg)
      end
    end
  end
end
