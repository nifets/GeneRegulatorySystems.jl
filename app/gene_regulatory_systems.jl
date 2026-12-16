### A Pluto.jl notebook ###
# v1.1.0

#> [frontmatter]
#> title = "Gene Regulatory Systems"
#> description = "Interactive dashboard for simulating and exploring gene regulatory network models."

using Markdown
using InteractiveUtils

# This Pluto notebook uses @bind for interactivity. When running this notebook outside of Pluto, the following 'mock version' of @bind gives bound variables a default value (instead of an error).
macro bind(def, element)
    #! format: off
    return quote
        local iv = try Base.loaded_modules[Base.PkgId(Base.UUID("6e696c72-6542-2067-7265-42206c756150"), "AbstractPlutoDingetjes")].Bonds.initial_value catch; b -> missing; end
        local el = $(esc(element))
        global $(esc(def)) = Core.applicable(Base.get, el) ? Base.get(el) : iv(el)
        el
    end
    #! format: on
end

# ╔═╡ 40d24905-5708-4580-9ae5-71e1c1de01a9
begin
    import Pkg
    Pkg.activate(@__DIR__)
    using Base64
    using HypertextLiteral
    using PlutoUI
    using PlutoDashboards
end

# ╔═╡ 29eb1509-3cea-4c50-9d8e-24bcd8a54bbb
md"""
## Layout
"""

# ╔═╡ 34a8deb2-0db9-456c-ba38-eabc3254ab50
md"""
## Logic
"""

# ╔═╡ 76de62b9-be88-4b96-b801-b40872dfa0be
md"""
### Schedule
"""

# ╔═╡ c81d5f60-2a47-4e93-b6d1-5f39c284ae71
schedule_dir = let
    dir = joinpath(@__DIR__, "schedules")
    isdir(dir) || mkpath(dir)
    dir
end;

# ╔═╡ 16d523e4-ebec-4d6e-b5e1-7aaf949ec5fc
md"""
### Network
"""

# ╔═╡ 6c1e4b90-2a77-4d3e-9f58-31b0c7ea52d4
shared_species_control = @bind show_shared_species PlutoUI.Switch(default=false);

# ╔═╡ 15a55d66-4dfe-45a1-894b-d83f65b38904
hover_listener = Ref{Any}(nothing)

# ╔═╡ 8d1f0c53-6a24-4e91-b7d5-2c9a04f61b38
md"""
### Gene selection
"""

# ╔═╡ c7cd57d6-464d-4dbc-b955-699802e60be7
md"""
### Run simulation
"""

# ╔═╡ a1d5e8f2-4b73-4c96-8e05-71fc32a9b6d8
function fraction_reporter(emit, total; interval = 0.1)
    advanced = Dict{String, Float64}()
    guard = ReentrantLock()
    last = Ref(0.0)
    (stage; done = nothing, path = nothing, _...) -> begin
        done === nothing && return
        fraction = lock(guard) do
            advanced[something(path, "")] = done
            time() - last[] < interval && return nothing
            last[] = time()
            min(sum(values(advanced)) / max(total, eps()), 1.0)
        end
        fraction === nothing || emit(fraction)
    end
end

# ╔═╡ 525c8855-9758-4d61-a8da-a616396be848
md"""
### Trajectory View
"""

# ╔═╡ 4c9e2b71-3d8f-4a6e-b5c2-9f1d7e3a8b60
instants_control = @bind show_instants PlutoUI.Switch(default=true);

# ╔═╡ e1b7c3d4-6f2a-4b8e-9c01-5d7a2e9f3b46
connect_samples_control = @bind connect_samples PlutoUI.Switch(default=true);

# ╔═╡ 3f6a9d21-8c4b-4e7f-a2d5-6b1e9c0f7a38
time_units_control = @bind time_units PlutoUI.Switch(default=true);

# ╔═╡ 7afe83d0-f91c-4d6d-80bb-82d634af59ed
trajectory_display_control = @bind aggregate_mode PlutoUI.Select(
	[
        :raw => "individual branches",
        :aggregate => "branch aggregate",
    ];
    default=:aggregate,
);

# ╔═╡ 2f83b1d6-9c07-4e58-a3f1-64d0b8ea7c19
analysis_control = @bind analysis PlutoUI.Select(
    ["none" => "none", "phase" => "phase", "distribution" => "distribution"];
    default="phase",
);

# ╔═╡ 76d9a00b-10fa-4248-b460-6c5abb2424dd
md"""
### Phase space
"""

# ╔═╡ be5ca395-d977-4082-a700-60730ba278df
phase_components_control = @bind phase_components PlutoUI.Select(
    [2 => "2D", 3 => "3D"];
    default=2,
);

# ╔═╡ 6d1f40a8-5b72-4c93-8e14-2a07c9f3bd65
phase_coloring_control = @bind phase_coloring PlutoUI.Select(
    [:genes => "genes", :time => "time", :schedule => "schedule"];
    default=:genes,
);

# ╔═╡ cb485959-3fa7-412f-9a5a-0ffe40ad3605
md"""
### Distributions
"""

# ╔═╡ 35e4e15a-e1f7-42c1-8ded-5714234811c6
md"""
## Styling
"""

# ╔═╡ 375349c2-33bb-45fb-b412-672c678b93b3
dashboard_styles = @htl("""
<style id="grs-dashboard-styles">
    pluto-cell:has(pluto-logs-container) {
        padding: 0;
        margin-top: 0;
        min-height: 0;

        & > pluto-output { padding: 0 10px; }
        & pluto-logs-container:not(:empty) { background: none; padding: 0; margin: 0 1.3rem 0 0; }
        & pluto-log-dot-positioner { background: none; margin: 0; }
        & pluto-log-dot-positioner:not(.Progress), & pluto-log-icon { display: none; }
        & pluto-log-dot { padding: 0; }

        & pluto-progress-name {
            order: 1;
            padding-left: 0.5rem;
            font-family: Montserrat, sans-serif;
            font-size: 0.75rem;
            opacity: 0.5;
            white-space: nowrap;
        }

        & pluto-progress-bar-container {
            flex: 0 0 7rem;
            outline: 1px solid color-mix(in srgb, currentColor 15%, transparent);
            outline-offset: -1px;
        }

        &.queued pluto-progress-name { visibility: hidden; }

        &.queued pluto-progress-bar {
            position: relative;
            color: transparent;
            background-size: 0% 100% !important;

            &::before {
                content: "0%";
                position: absolute;
                inset: 0;
                display: grid;
                align-items: center;
                padding: inherit;
                color: var(--pluto-output-color, currentColor);
            }
        }
    }

    .dashboard-header {
        display: flex;
        flex-wrap: wrap;
        align-items: center;
        gap: 1rem;
        font-family: Montserrat, sans-serif;

        &.stacked { align-items: flex-start; }
    }

    .dashboard-controls {
        display: flex;
        flex-direction: column;
        gap: 0.35rem;
    }

    .dashboard-option {
        display: flex;
        align-items: center;
        gap: 0.5rem;
        font-size: 0.8rem;
        font-weight: 300;

        & :is(select, input) { font-family: inherit; font-size: 0.7rem; }
        &.stacked { flex-direction: column; align-items: flex-start; }
    }

    .schedule-header {
        flex-wrap: nowrap;

        & select { min-width: 0; max-width: 8rem; text-overflow: ellipsis; }
    }

    .network-provenance {
        margin-left: auto;
        text-align: right;
        font-size: 0.7rem;
        line-height: 1.3;
        opacity: 0.6;
    }

    .schedule-panel {
        display: flex;
        flex-direction: column;
        gap: 0.5rem;
        min-width: 0;
        min-height: 0;
    }

    .schedule-error {
        max-height: 4rem;
        overflow: auto;
        padding: 0.6rem 0.75rem;
        font-size: 0.7rem;
        white-space: pre-wrap;
        color: #ffb4ab;
        background: rgba(255, 80, 80, 0.12);
        border: 1px solid rgba(255, 100, 100, 0.35);
        border-radius: 6px;

        &:empty { display: none; }
    }
</style>
""")


# ╔═╡ fca91735-9e3a-4f6d-a6a0-9d3dd0f3d9be
montserrat_face = let
    font = read(joinpath(@__DIR__, "assets", "fonts", "Montserrat-latin.woff2"))
    HTML("""
    <style id="grs-montserrat">
    @font-face {
        font-family: Montserrat;
        src: url("data:font/woff2;base64,$(Base64.base64encode(font))") format("woff2");
        font-weight: 100 900;
        font-display: swap;
    }
    </style>
    """)
end

# ╔═╡ b3f27a51-6c84-4d19-9f52-8e1c47a0d6b2
reload_control = @htl("""
<span class="grs-reload" title="reload">
$(@bind reload_count PlutoUI.CounterButton("↻"))
<style>
    .grs-reload input {
        background: none;
        border: none;
        padding: 0;
        color: inherit;
        font-size: 1rem;
        line-height: 1;
        cursor: pointer;
        opacity: 0.6;
        transition: opacity 0.15s;
    }
    .grs-reload input:hover {
        opacity: 1;
    }
</style>
</span>
""");

# ╔═╡ a4bcea34-2ee9-48ee-bf1a-6d1fd6256c91
begin
    docs_url = get(ENV, "GRS_DOCS_URL", "http://localhost:8001")
    app_header = @htl("""
<header class="grs-header">
    <div class="logo-wrapper">
        <a href="/" title="Pluto home">
            $(PlutoUI.LocalResource(joinpath(@__DIR__, "assets", "logo.png")))
        </a>
    </div>

    <div>
        <div class="grs-title">Gene Regulatory Systems</div>
    </div>
    <a class="docs-link" href="$(docs_url)" target="_blank">
        docs <span class="external-link">↗</span>
    </a>
    $(reload_control)
</header>

<style>
    .grs-header {
        box-sizing: border-box;
        display: flex;
        align-items: center;
        gap: 0.85rem;
        width: 100%;
        height: 60px;
        padding: 0 1rem;
        border-bottom: 1px solid color-mix(
            in srgb,
            currentColor 15%,
            transparent
        );
        font-family: Montserrat, sans-serif;
    }
    .logo-wrapper {
        filter: drop-shadow(-1.4px 2px 2px rgba(150, 150, 150, 0.3));
    }
    .logo-wrapper a {
        display: block;
        line-height: 0;
    }
    .logo-wrapper img {
        width: 40px;
        height: 40px;
        object-fit: contain;
    }
    @keyframes grs-logo-spin {
        to {
            transform: rotate(-360deg);
        }
    }

    .logo-wrapper:hover img {
        animation: grs-logo-spin 0.6s ease-in-out;
    }

    pluto-editor:has(pluto-cell.running, pluto-cell.queued)
        .grs-header img {
        animation: grs-logo-spin 0.3s linear infinite;
    }

    .grs-title {
        font-size: 1.15rem;
        font-weight: 400;
        line-height: 1.2;
    }

    .docs-link {
        margin-left: auto;
        color: inherit;
        transition: opacity 120ms ease;
    }
</style>
""");
end;

# ╔═╡ 2b6e0f41-8d59-4033-a4e7-19f5b308620d
# ╠═╡ [dashboard]
# ╠═╡ w = 24
# ╠═╡ y = 0
# ╠═╡ code = false
# ╠═╡ x = 0
app_header

# ╔═╡ 0187c445-f7a0-4eae-b55d-2bd955df2c2c
begin
    logo_data = "data:image/png;base64," *
        base64encode(read(joinpath(@__DIR__, "assets", "logo.png")))

    grs_loading_overlay = @htl("""
<div class="grs-loading">
    <div class="grs-loading-title">Gene Regulatory Systems</div>
    <div class="grs-loading-logo"><img src=$(logo_data)></div>
    <div class="grs-loading-label">loading</div>
</div>

<style>
    .grs-loading {
        display: grid;
        justify-items: center;
        gap: 1.5rem;
        padding: 2.5rem 3rem;
        font-family: Montserrat, sans-serif;
    }
    .grs-loading-title { font-size: 1.5rem; }
    .grs-loading-logo { filter: drop-shadow(-4.2px 6px 6px rgba(150, 150, 150, 0.3)); }
    .grs-loading-logo img {
        display: block;
        width: 120px;
        animation: grs-spin 2s linear infinite;
    }
    .grs-loading-logo:hover img { animation-duration: 1s; }
    .grs-loading-label { font-size: 0.8rem; }
    .grs-loading-label::after {
        content: "";
        display: inline-block;
        width: 1.5em;
        text-align: left;
        animation: grs-dots 2s steps(1, end) infinite;
    }
    @keyframes grs-spin {
        0%   { transform: rotate(0); }
        80%  { transform: rotate(2turn); }
        100% { transform: rotate(2turn); }
    }
    @keyframes grs-dots {
        0%   { content: "."; }
        27%  { content: ".."; }
        54%  { content: "..."; }
        80%  { content: ""; }
        100% { content: ""; }
    }
</style>
""");
end

# ╔═╡ fe146895-1c44-4a78-9a79-8ef5393524a2
page_identity = @htl("""
<script>
    let icon = document.head.querySelector('link[rel~="icon"]')

    if (!icon) {
        icon = document.createElement("link")
        icon.rel = "icon"
        document.head.appendChild(icon)
    }

    icon.type = "image/png"
    icon.href = $(logo_data)
    document.title = "Gene Regulatory Systems"
</script>
""")

# ╔═╡ 8cbd9e5f-0d4f-4d25-b8b7-963a72e21c31
dashboard = Dashboard(view = :dashboard, loading_overlay = grs_loading_overlay, float = false, column = 24)

# ╔═╡ 12e75652-a3fd-11f1-9335-a986ee44237f
begin
    dashboard
    reload_count

    using Revise

    using GeneRegulatorySystems
    const GRS = GeneRegulatorySystems
    const Vis = GRS.Visualisation

    using CytoscapeJS
    const Layout = PlutoUI.ExperimentalLayout
    import JSON
    import Colors
    import ProgressLogging

    using Bonito
    using WGLMakie
    WGLMakie.activate!()
    using GRSApp: Trajectories, PageState, JSONEditor, DarkMode
end;

# ╔═╡ a2866674-5e4e-4738-b18e-90d122d2d161
schedule_options = let
    entries(dir) = [
        file => replace(basename(file), ".schedule.json" => "")
        for file in sort(readdir(dir; join=true))
        if endswith(file, ".schedule.json")
    ]
    (;
        examples=entries(GRS.SPECIFICATION_EXAMPLES),
        user=entries(schedule_dir),
    )
end;

# ╔═╡ d4a916c8-7b52-49f6-a8e3-1c06d5b74f29
schedule_control = @htl("""
<span>
$(@bind selected_schedule PlutoUI.Select([
    schedule_options.examples; schedule_options.user
]))
<script>
    const select = currentScript.parentElement.querySelector("select")
    const split = $(length(schedule_options.examples))
    const options = Array.from(select.options)
    const chosen = select.value

    const group = (label, members) => {
        if (!members.length) return
        const holder = document.createElement("optgroup")
        holder.label = label
        members.forEach(option => holder.appendChild(option))
        select.appendChild(holder)
    }

    group("examples", options.slice(0, split))
    group("user", options.slice(split))
    select.value = chosen
</script>
</span>
""");


# ╔═╡ 7abbbe81-3d0b-4d94-a69f-32c66514687f
schedule_header = @htl("""
<div class="dashboard-header schedule-header">
<label class="dashboard-option">
    <span>schedule:</span>
    $(schedule_control)
</label>
<label class="dashboard-option">
    <span>simulate:</span>
    $(@bind run_simulation PlutoUI.Switch(default=false))
</label>
</div>
""");

# ╔═╡ b4f7c2d9-1e58-4a63-9c07-8d5e21f4a3b6
# ╠═╡ [dashboard]
# ╠═╡ w = 5
# ╠═╡ y = 3
# ╠═╡ code = false
# ╠═╡ x = 0
schedule_header

# ╔═╡ 8392f056-369c-45fb-9c00-719172e82616
schedule_editor = @bind schedule_json JSONEditor(read(selected_schedule, String); height="800px");

# ╔═╡ e57c02d3-9f18-4a6b-b30c-6d2e81f45c93
autosave = if startswith(selected_schedule, schedule_dir) &&
        !ismissing(schedule_json) &&
        read(selected_schedule, String) != schedule_json
    write(selected_schedule, schedule_json)
end;

# ╔═╡ 69993fb8-daca-4b61-a711-907009dbee24
begin
    declared_colors(_) = Dict{String,String}()

    declared_colors(items::AbstractVector) =
        mapreduce(declared_colors, merge, items; init=Dict{String,String}())

    function declared_colors(node::AbstractDict)
        colours = mapreduce(
            declared_colors,
            merge,
            values(node);
            init=Dict{String,String}(),
        )

        genes = get(node, :genes, nothing)
        genes isa AbstractVector || return colours

        digits = ndigits(length(genes))

        merge!(colours, Dict(
            string(get(gene, :name, lpad(index, digits, '0'))) => let
                col = string(get(gene, :color, get(gene, :colour, "")))
                parse(Colors.Colorant, col)
                col
            end
            for (index, gene) in enumerate(genes)
            if gene isa AbstractDict &&
               get(gene, :color, get(gene, :colour, nothing)) isa AbstractString
        ))

        colours
    end
end


# ╔═╡ ea610eb8-caa3-4639-8d25-58904e600e52
schedule!, gene_colors, network, schedule_error = try
	spec = JSON.parse(schedule_json; dicttype=Dict{Symbol, Any})
	colors = declared_colors(spec)
	schedule = GRS.Models.parse(schedule_json)
	schedule, colors, Vis.Network(schedule), nothing
catch exception
	nothing, nothing, Vis.Network(), sprint(showerror, exception)
end;

# ╔═╡ b7e4c1a0-5d92-4f3e-8a61-2c9f0d7b4e83
provenance_lines = isnothing(schedule!) ?
    Dict{String, Vector{String}}() : Vis.provenance(schedule!)

# ╔═╡ cdbda6eb-b5b9-4e9e-bac0-f334c19ae28e
schedule_feedback = @htl("""
<div class="schedule-error">$(something(schedule_error, ""))</div>
""")

# ╔═╡ 50fb4e60-7911-4f68-bd4a-166be8d4d44b
schedule_panel = Layout.DOMElement(
	tag="section",
	attributes=Dict("class" => "schedule-panel"),
		children=[
			schedule_editor,
			schedule_feedback
		]
);

# ╔═╡ 3c7f1052-9e6a-4144-b5f8-2a06c419731e
# ╠═╡ [dashboard]
# ╠═╡ w = 8
# ╠═╡ y = 5
# ╠═╡ code = false
# ╠═╡ x = 0
schedule_panel

# ╔═╡ e2b7f4a3-8c15-4d67-9e02-5fa31c7b8d46
total_duration = isnothing(schedule!) ? 0.0 : let total = Ref(0.0)
    schedule!(
        GRS.Models.FlatState();
        dryrun = (primitive!, x, dt; _...) ->
            (isfinite(dt) && dt > 0 && (total[] += dt); nothing),
        parallel = false,
    )
    total[]
end

# ╔═╡ c754d5a7-e6ca-4bdc-bfd2-9b72f077fdf8
track_options = let found = unique(vcat(
	[:activity],
	[
		Symbol(last(split(string(node.name), '.')))
		for node in network.nodes
		if node.kind === :species && !isnothing(node.parent)
	],
	))
	order = [:activity, :elongations, :premrnas, :mrnas, :proteins, :active, :inactive]
	vcat(intersect(order, found), setdiff(found, order))
end

# ╔═╡ 5f81c7aa-273c-49e2-ae61-f473f810d6c3
default_tracks = string.(filter(in((:activity, :mrnas, :proteins)), track_options))

# ╔═╡ 3c9f5be6-70a4-4d82-8e13-b0681c429df1
trajectory_tracks_control = @bind selected_tracks PlutoUI.MultiSelect(
    string.(track_options);
    default=default_tracks,
    size=4,
);

# ╔═╡ 4a1c8e77-2d95-4f3a-b0e6-1c7d9f2a4b58
analysis_track_control = @bind analysis_track PlutoUI.Select(
    string.(track_options);
    default=in("proteins", string.(track_options)) ? "proteins" : first(string.(track_options)),
);

# ╔═╡ f3e30836-cb2e-4f7f-9f31-701ff59c1a74
schedule_segments = isnothing(schedule!) ? [] : Vis.segments(schedule!)

# ╔═╡ 83d377c1-e52b-49fb-a475-e8e208b25960
channel_options = [
    nothing => "all channels"
    (
        channel => (isempty(channel) ? "default" : channel)
        for channel in sort!(unique(
            segment.into for segment in schedule_segments if !isnothing(segment.into)
        ))
    )...
]

# ╔═╡ 3a3dc65c-312c-4e7b-9fbc-1edf324b4a63
trajectory_channel_control = @bind selected_channel PlutoUI.Select(channel_options; default=nothing);

# ╔═╡ 8bff584c-2987-4584-aaed-b1ce4104d891
group_colors = merge(
    Vis.group_colors(network.groups).colors,
    something(gene_colors, Dict())
);

# ╔═╡ 4d8d901f-d3c2-4b0a-b2c7-4ed8b2a5280d
cytoscape_graph = let
    graph = CytoscapeJS.Cytoscape(
        network;
        group_colors,
        height="600px",
        include_shared=show_shared_species,
    )
    graph
end;

# ╔═╡ 5f0c8a71-93de-4b02-a6c4-1e78d3520fb9
gene_selection = PageState.Shared("genes")

# ╔═╡ aa943167-f20e-4349-a14b-d512c8005ab0
network_view = PageState.sync(gene_selection, Bonito.App(cytoscape_graph));

# ╔═╡ 769e4fd2-71c3-418b-8838-0c8658dad724
# ╠═╡ [dashboard]
# ╠═╡ w = 16
# ╠═╡ y = 10
# ╠═╡ code = false
# ╠═╡ x = 8
network_view

# ╔═╡ d1907f4c-3b26-4e85-9a70-52c8f31be6d4
gene_selection_bridge = @bind selected_gene_names PageState.bridge(gene_selection)

# ╔═╡ 6b2e94f1-8d05-4c73-b1a8-97f2e6c04a3d
selected_genes = selected_gene_names isa AbstractVector ?
    String.(selected_gene_names) : String[]

# ╔═╡ c5a70e39-4b82-4d16-9f38-e07a2c61b845
visible_genes = isempty(selected_genes) ? string.(network.groups) : selected_genes

# ╔═╡ 2b8e4ad5-6f93-4c71-9d02-af57b318ce03
trajectory_genes_control = PageState.picker(gene_selection, string.(network.groups))

# ╔═╡ a8d4dcb7-33b0-44ef-8736-8cce40bd6eb7
# ╠═╡ [dashboard]
# ╠═╡ w = 3
# ╠═╡ y = 3
# ╠═╡ code = false
# ╠═╡ x = 5
simulation = let
    sink = Trajectories.Sink()
    error = nothing
    calls = Ref(0)
    fractions = Float64[]
    started = time_ns();
    if run_simulation && !isnothing(schedule!)
        try
            progress_id = Base.UUID(rand(UInt128))
            Base.@logmsg ProgressLogging.ProgressLevel "" progress=0.0 _id=progress_id
            schedule!(;
                trace=sink,
                consolidated_progress = fraction_reporter(total_duration) do fraction
                    calls[] += 1
                    push!(fractions, fraction)
                    Base.@logmsg ProgressLogging.ProgressLevel "" progress=fraction _id=progress_id
                end,
            )
            Base.@logmsg ProgressLogging.ProgressLevel "ran in $(round((time_ns() - started) / 1e9; digits=2))s" progress="done" _id=progress_id
        catch exception
            error = sprint(showerror, exception)
        end
    end

    (; sink, error, calls = calls[], fractions, elapsed = (time_ns() - started) / 1e9)
end;

# ╔═╡ fc7d5237-870d-4549-9b95-d6eb7d508203
path_options = let
    segments = filter(
        segment -> isnothing(selected_channel) || segment.into == selected_channel,
        schedule_segments,
    )
    labels = Vis.path_labels(segments)
    [
        "" => "all paths"
        (
            path => Vis.describe(path, get(labels, path, ""))
            for path in Vis.paths(segments)
        )...
    ]
end

# ╔═╡ 1f6b30ca-8d47-4e52-9a03-6c8e1d47b259
distribution_path_control = @bind secondary_path PlutoUI.Select(
    [nothing => "none"; path_options];
    default=nothing,
);

# ╔═╡ 23004711-34a4-4b14-a3d2-4d8b065b76ad
path_selection = PageState.Shared("path")

# ╔═╡ 1a7f39c4-5d82-4e60-b3a1-8c46f207de92
trajectory_path_control = PageState.choice(path_selection, path_options);

# ╔═╡ b0d2bc5f-5d1b-4fc3-98cd-a7121f2bc913
path_selection_bridge = @bind selected_path_values PageState.bridge(path_selection)

# ╔═╡ edb84978-4aa7-461a-93c5-1a1ac94a233a
selected_path = selected_path_values isa AbstractVector && !isempty(selected_path_values) ?
    String(first(selected_path_values)) : ""

# ╔═╡ 5e2c8a17-4b39-4f6d-9c81-7d0a3b5e62f4
model_options = let
    models = Set(
        segment.model for segment in schedule_segments
        if GRS.Models.Scheduling.ispathprefix(selected_path, segment.path)
    )
    filter(in(models), Vis.paths(network))
end

# ╔═╡ d9a6e3c2-7fb4-4156-ac83-4eb21f9d6a05
model_control = @bind selected_model PlutoUI.Select(
    model_options;
    default=length(model_options) == 1 ? only(model_options) : nothing,
);

# ╔═╡ c8f5d2b1-6ea3-4045-9b72-3da10e8c5f94
network_description = let
    lines = get(provenance_lines, something(selected_model, ""), String[])
    @htl("""
    <div class="network-provenance">
        $((@htl("<div>$(line)</div>") for line in lines))
    </div>
    """)
end;

# ╔═╡ 0d5a9f31-8e46-4c02-b7d1-9a2f6c48e713
network_header = @htl("""
<div class="dashboard-header stacked">
    <div class="dashboard-controls">
        <label class="dashboard-option">
            <span>model:</span>
            $(model_control)
        </label>
        <label class="dashboard-option">
            <span>shared species:</span>
            $(shared_species_control)
        </label>
    </div>
    $(network_description)
</div>
""");

# ╔═╡ 4d802163-af7b-4255-a6a9-3b17d52a842f
# ╠═╡ [dashboard]
# ╠═╡ w = 16
# ╠═╡ y = 4
# ╠═╡ code = false
# ╠═╡ x = 8
network_header

# ╔═╡ 8d2f6a39-1c4e-4b7a-9e05-6a3c8f2d1b74
instant_marks = show_instants ?
    Trajectories.instants(simulation.sink; path=selected_path, channel=selected_channel) : []

# ╔═╡ 5b1e9c47-3a82-4d0f-9e61-7c2f8a4d6b30
trace = Trajectories.catenate(simulation.sink; channel=selected_channel)

# ╔═╡ 24d5d19e-c9fd-4b4d-b90d-b2cc144586ce
levels = Trajectories.lod(trace)

# ╔═╡ 9c4e17ab-2f60-4d83-b915-6e0a7d3c81f4
trajectories = Trajectories.select(levels, selected_path)

# ╔═╡ 9e8abb2f-4531-4c57-a15f-547938cbd6e4
phase_snapshot = if run_simulation && analysis == "phase"
    Trajectories.snapshots(
        Trajectories.select(trace, ""),
        visible_genes,
        analysis_track,
    )
end

# ╔═╡ ffa07386-4884-4f9d-9e2d-29da604aec87
phase_projection = if !isnothing(phase_snapshot)
    Trajectories.project(
        phase_snapshot;
        components=phase_components,
        group_colors,
        coloring=phase_coloring,
    )
end

# ╔═╡ 7f2b6c14-8a03-4d51-9e27-3b5c0a8f61d9
phase_header = !(run_simulation && analysis == "phase") ? nothing : @htl("""
<div class="dashboard-header">
    <label class="dashboard-option">
        <span>track:</span>
        $(analysis_track_control)
    </label>

    <label class="dashboard-option">
        $(phase_components_control)
    </label>

    <label class="dashboard-option">
        <span>colour:</span>
        $(phase_coloring_control)
    </label>

    $(isnothing(phase_projection) ? nothing : @htl("""
    <span style="opacity: 0.5; font-size: 0.75rem;">
        $(string(phase_projection.method))
    </span>
    """))
</div>
""");

# ╔═╡ c6954cd7-7704-4073-878a-f16043918806
# ╠═╡ [dashboard]
# ╠═╡ w = 8
# ╠═╡ y = 38
# ╠═╡ code = false
# ╠═╡ x = 0
phase_header

# ╔═╡ 5a2d84f7-1c39-4b68-8e70-9f3a52c1d704
distribution_samples = if run_simulation && analysis == "distribution"
    Trajectories.counts(
        Trajectories.select(trace, selected_path),
        visible_genes,
        analysis_track,
    )
end

# ╔═╡ 2e79f5a8-b013-4c96-85d2-7a1fc6039e48
distribution_header = isnothing(distribution_samples) ? nothing : @htl("""
<div class="dashboard-header">
    <label class="dashboard-option">
        <span>track:</span>
        $(analysis_track_control)
    </label>

    <label class="dashboard-option">
        <span>compare:</span>
        $(distribution_path_control)
    </label>

    <span style="opacity: 0.5; font-size: 0.75rem;">
        $(size(distribution_samples.X, 2)) samples
    </span>
</div>
""");

# ╔═╡ 9ecec0cf-af19-4b3a-9c69-60aa73b68692
# ╠═╡ [dashboard]
# ╠═╡ w = 8
# ╠═╡ y = 42
# ╠═╡ code = false
# ╠═╡ x = 0
distribution_header

# ╔═╡ 8c40e91b-6f25-4d3a-97b1-4e08d5a2f637
distribution_reference =
    if !isnothing(distribution_samples) && !isnothing(secondary_path)
        Trajectories.counts(
            Trajectories.select(trace, secondary_path),
            visible_genes,
            analysis_track,
        )
    end

# ╔═╡ 4a29ccba-5cdc-47e1-953c-5eee6d1edbe7
dark_mode_probe = @bind dark_mode DarkMode()

# ╔═╡ 46e6e139-ddd4-4388-bf10-6ee496a1374a
plot_theme = dark_mode ? theme_dark() : Theme()

# ╔═╡ 9b1c47e3-5a82-4f07-b3e6-08d27f4a5169
distribution_view =
    if !isnothing(distribution_samples)
        Trajectories.embed(plot_theme) do
            isnothing(distribution_reference) ?
                Trajectories.render(distribution_samples; group_colors) :
                Trajectories.render(
                    distribution_samples,
                    distribution_reference;
                    group_colors,
                )
        end
    end

# ╔═╡ 34454811-0bd4-459b-b4d6-f55b6487bb04
# ╠═╡ [dashboard]
# ╠═╡ w = 8
# ╠═╡ y = 44
# ╠═╡ code = false
# ╠═╡ x = 0
distribution_view

# ╔═╡ 7ef1651a-2d1f-4200-b5d5-3a95819aed9a
hovered_branch = Bonito.Observable{Union{Nothing, String}}(nothing)

# ╔═╡ e61f1bf7-14d7-4db9-bc30-39a57a1eceff
let
    function model_of(branch)
        isnothing(branch) && return selected_model
        models = filter(in(Vis.paths(network)), unique(
            segment.model for segment in schedule_segments
            if GRS.Models.Scheduling.ispathprefix(branch, segment.path)
        ))
        length(models) == 1 ? only(models) : selected_model
    end
    shown = Ref(model_of(hovered_branch[]))
    CytoscapeJS.set_filter!(cytoscape_graph, :presentIn, shown[])
    isnothing(hover_listener[]) || Bonito.off(hover_listener[])
    hover_listener[] = Bonito.on(hovered_branch) do branch
        model = model_of(branch)
        model == shown[] && return
        shown[] = model
        CytoscapeJS.set_filter!(cytoscape_graph, :presentIn, model)
    end
end;

# ╔═╡ 68f213e4-a64b-4aa1-bf77-9b131e657193
trajectory_view = if run_simulation
    trajectory_selection = Bonito.Observable("")
    Trajectories.embed(plot_theme, PageState.link(path_selection, trajectory_selection)) do
        Trajectories.render(
            trajectories;
            tracks=selected_tracks,
            selected_genes=visible_genes,
            group_colors,
            aggregate_mode,
            connect_samples,
            time_units,
            instants=instant_marks,
            hovered=hovered_branch,
            selection=trajectory_selection,
        )
    end
end;

# ╔═╡ 3eb5620f-c9ce-44fe-98fe-1bd7fae3f87d
# ╠═╡ [dashboard]
# ╠═╡ w = 16
# ╠═╡ y = 41
# ╠═╡ code = false
# ╠═╡ x = 8
trajectory_view

# ╔═╡ b81a8c99-9653-4288-846a-f56c873698cc
trajectory_header = isnothing(trajectory_view) ? nothing : @htl("""
<div class="dashboard-header stacked">
    <div style="display: flex; flex-direction: column; gap: 0.4rem;">
        <label class="dashboard-option">
            <span>channel:</span>
            $(trajectory_channel_control)
        </label>
        <label class="dashboard-option">
            <span>branch:</span>
            $(trajectory_path_control)
        </label>

        <label class="dashboard-option">
            <span>display:</span>
            $(trajectory_display_control)
        </label>

        <label class="dashboard-option">
            <span>analysis:</span>
            $(analysis_control)
        </label>
    </div>
    <label class="dashboard-option stacked">
        <span>genes:</span>
        $(trajectory_genes_control)
    </label>
    <label class="dashboard-option stacked">
        <span>tracks:</span>
        $(trajectory_tracks_control)
    </label>
    <div style="margin-left: auto; align-self: flex-start; display: flex; flex-direction: column; gap: 0.4rem;">
        <label class="dashboard-option">
            <span>connect samples:</span>
            $(connect_samples_control)
        </label>
        <label class="dashboard-option">
            <span>time units:</span>
            $(time_units_control)
        </label>
        <label class="dashboard-option">
            <span>instants:</span>
            $(instants_control)
        </label>
    </div>
</div>
""");

# ╔═╡ 5e913274-b08c-4366-b7ba-4c28e63b953a
# ╠═╡ [dashboard]
# ╠═╡ w = 16
# ╠═╡ y = 40
# ╠═╡ code = false
# ╠═╡ x = 8
trajectory_header

# ╔═╡ b8a9bd86-5abc-48ed-87f5-534fe604bfb3
phase_view = if !isnothing(phase_projection)
    phase_selection = Observable("")
    Trajectories.embed(plot_theme, PageState.link(path_selection, phase_selection)) do
        Trajectories.render(phase_projection; connect_samples, time_units, selection=phase_selection, hovered=hovered_branch)
    end
end

# ╔═╡ d3050dcf-6528-4a53-a61a-be78de90a643
# ╠═╡ [dashboard]
# ╠═╡ w = 8
# ╠═╡ y = 40
# ╠═╡ code = false
# ╠═╡ x = 0
phase_view

# ╔═╡ Cell order:
# ╠═2b6e0f41-8d59-4033-a4e7-19f5b308620d
# ╟─29eb1509-3cea-4c50-9d8e-24bcd8a54bbb
# ╠═b4f7c2d9-1e58-4a63-9c07-8d5e21f4a3b6
# ╠═3c7f1052-9e6a-4144-b5f8-2a06c419731e
# ╠═c6954cd7-7704-4073-878a-f16043918806
# ╠═d3050dcf-6528-4a53-a61a-be78de90a643
# ╠═9ecec0cf-af19-4b3a-9c69-60aa73b68692
# ╠═34454811-0bd4-459b-b4d6-f55b6487bb04
# ╠═b7e4c1a0-5d92-4f3e-8a61-2c9f0d7b4e83
# ╠═c8f5d2b1-6ea3-4045-9b72-3da10e8c5f94
# ╠═4d802163-af7b-4255-a6a9-3b17d52a842f
# ╠═769e4fd2-71c3-418b-8838-0c8658dad724
# ╠═5e913274-b08c-4366-b7ba-4c28e63b953a
# ╠═3eb5620f-c9ce-44fe-98fe-1bd7fae3f87d
# ╟─34a8deb2-0db9-456c-ba38-eabc3254ab50
# ╠═40d24905-5708-4580-9ae5-71e1c1de01a9
# ╠═12e75652-a3fd-11f1-9335-a986ee44237f
# ╟─76de62b9-be88-4b96-b801-b40872dfa0be
# ╠═c81d5f60-2a47-4e93-b6d1-5f39c284ae71
# ╠═a2866674-5e4e-4738-b18e-90d122d2d161
# ╠═d4a916c8-7b52-49f6-a8e3-1c06d5b74f29
# ╠═e57c02d3-9f18-4a6b-b30c-6d2e81f45c93
# ╠═7abbbe81-3d0b-4d94-a69f-32c66514687f
# ╠═8392f056-369c-45fb-9c00-719172e82616
# ╠═cdbda6eb-b5b9-4e9e-bac0-f334c19ae28e
# ╠═50fb4e60-7911-4f68-bd4a-166be8d4d44b
# ╠═69993fb8-daca-4b61-a711-907009dbee24
# ╠═e2b7f4a3-8c15-4d67-9e02-5fa31c7b8d46
# ╠═ea610eb8-caa3-4639-8d25-58904e600e52
# ╠═f3e30836-cb2e-4f7f-9f31-701ff59c1a74
# ╟─16d523e4-ebec-4d6e-b5e1-7aaf949ec5fc
# ╠═8bff584c-2987-4584-aaed-b1ce4104d891
# ╠═5e2c8a17-4b39-4f6d-9c81-7d0a3b5e62f4
# ╠═6c1e4b90-2a77-4d3e-9f58-31b0c7ea52d4
# ╠═d9a6e3c2-7fb4-4156-ac83-4eb21f9d6a05
# ╠═0d5a9f31-8e46-4c02-b7d1-9a2f6c48e713
# ╠═4d8d901f-d3c2-4b0a-b2c7-4ed8b2a5280d
# ╠═15a55d66-4dfe-45a1-894b-d83f65b38904
# ╠═e61f1bf7-14d7-4db9-bc30-39a57a1eceff
# ╠═aa943167-f20e-4349-a14b-d512c8005ab0
# ╟─8d1f0c53-6a24-4e91-b7d5-2c9a04f61b38
# ╠═5f0c8a71-93de-4b02-a6c4-1e78d3520fb9
# ╠═d1907f4c-3b26-4e85-9a70-52c8f31be6d4
# ╠═6b2e94f1-8d05-4c73-b1a8-97f2e6c04a3d
# ╠═c5a70e39-4b82-4d16-9f38-e07a2c61b845
# ╠═2b8e4ad5-6f93-4c71-9d02-af57b318ce03
# ╟─c7cd57d6-464d-4dbc-b955-699802e60be7
# ╠═a1d5e8f2-4b73-4c96-8e05-71fc32a9b6d8
# ╠═a8d4dcb7-33b0-44ef-8736-8cce40bd6eb7
# ╟─525c8855-9758-4d61-a8da-a616396be848
# ╠═c754d5a7-e6ca-4bdc-bfd2-9b72f077fdf8
# ╠═5f81c7aa-273c-49e2-ae61-f473f810d6c3
# ╠═83d377c1-e52b-49fb-a475-e8e208b25960
# ╠═3a3dc65c-312c-4e7b-9fbc-1edf324b4a63
# ╠═fc7d5237-870d-4549-9b95-d6eb7d508203
# ╠═23004711-34a4-4b14-a3d2-4d8b065b76ad
# ╠═1a7f39c4-5d82-4e60-b3a1-8c46f207de92
# ╠═b0d2bc5f-5d1b-4fc3-98cd-a7121f2bc913
# ╠═edb84978-4aa7-461a-93c5-1a1ac94a233a
# ╠═4c9e2b71-3d8f-4a6e-b5c2-9f1d7e3a8b60
# ╠═8d2f6a39-1c4e-4b7a-9e05-6a3c8f2d1b74
# ╠═e1b7c3d4-6f2a-4b8e-9c01-5d7a2e9f3b46
# ╠═3f6a9d21-8c4b-4e7f-a2d5-6b1e9c0f7a38
# ╠═7afe83d0-f91c-4d6d-80bb-82d634af59ed
# ╠═3c9f5be6-70a4-4d82-8e13-b0681c429df1
# ╠═5b1e9c47-3a82-4d0f-9e61-7c2f8a4d6b30
# ╠═24d5d19e-c9fd-4b4d-b90d-b2cc144586ce
# ╠═9c4e17ab-2f60-4d83-b915-6e0a7d3c81f4
# ╠═68f213e4-a64b-4aa1-bf77-9b131e657193
# ╠═b81a8c99-9653-4288-846a-f56c873698cc
# ╠═2f83b1d6-9c07-4e58-a3f1-64d0b8ea7c19
# ╟─76d9a00b-10fa-4248-b460-6c5abb2424dd
# ╠═4a1c8e77-2d95-4f3a-b0e6-1c7d9f2a4b58
# ╠═be5ca395-d977-4082-a700-60730ba278df
# ╠═6d1f40a8-5b72-4c93-8e14-2a07c9f3bd65
# ╠═9e8abb2f-4531-4c57-a15f-547938cbd6e4
# ╠═ffa07386-4884-4f9d-9e2d-29da604aec87
# ╠═b8a9bd86-5abc-48ed-87f5-534fe604bfb3
# ╠═7f2b6c14-8a03-4d51-9e27-3b5c0a8f61d9
# ╟─cb485959-3fa7-412f-9a5a-0ffe40ad3605
# ╠═1f6b30ca-8d47-4e52-9a03-6c8e1d47b259
# ╠═5a2d84f7-1c39-4b68-8e70-9f3a52c1d704
# ╠═8c40e91b-6f25-4d3a-97b1-4e08d5a2f637
# ╠═2e79f5a8-b013-4c96-85d2-7a1fc6039e48
# ╠═9b1c47e3-5a82-4f07-b3e6-08d27f4a5169
# ╟─35e4e15a-e1f7-42c1-8ded-5714234811c6
# ╠═a4bcea34-2ee9-48ee-bf1a-6d1fd6256c91
# ╠═375349c2-33bb-45fb-b412-672c678b93b3
# ╠═4a29ccba-5cdc-47e1-953c-5eee6d1edbe7
# ╠═46e6e139-ddd4-4388-bf10-6ee496a1374a
# ╠═7ef1651a-2d1f-4200-b5d5-3a95819aed9a
# ╠═fca91735-9e3a-4f6d-a6a0-9d3dd0f3d9be
# ╠═b3f27a51-6c84-4d19-9f52-8e1c47a0d6b2
# ╠═0187c445-f7a0-4eae-b55d-2bd955df2c2c
# ╠═fe146895-1c44-4a78-9a79-8ef5393524a2
# ╠═8cbd9e5f-0d4f-4d25-b8b7-963a72e21c31
