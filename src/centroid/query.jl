struct Block
    lo::Int
    hi::Int
    width::Int
    extreme::Int
end

struct QueryMap
    cells::Vector{Face}
    groups::Vector{Vector{Int}}
    labels::Vector{Int}
    probe::Vector{Portion}
end

struct Supplier
    block::Block
    sample::Vector{Gap}
    map::Union{Nothing,QueryMap}
end

Base.@kwdef mutable struct PhaseTimes
    projection::UInt64 = 0
    scoring::UInt64 = 0
    clipping::UInt64 = 0
    finishing::UInt64 = 0
    maps::UInt64 = 0
    completion::UInt64 = 0
    output::UInt64 = 0
end

Base.@kwdef mutable struct Statistics
    strategy::Symbol = :online
    phases::Union{Nothing,PhaseTimes} = nothing
    failed_trials::Int = 0
    batches::Int = 0
    spliced_arcs::Int = 0
    nested_arcs::Int = 0
    duplicate_arcs::Int = 0
    adjacent_arcs::Int = 0
    cuts::Int = 0
    completion_cuts::Int = 0
    endpoint_trials::Int = 0
    local_searches::Int = 0
    local_candidates::Int = 0
    queries::Int = 0
    max_depth::Int = 0
    clips::Int = 0
    sparse_suggestions::Int = 0
    sparse_trials::Int = 0
    suggestions::Int = 0
    compact_reads::Int = 0
    finishing_segments::Int = 0
    finishing_index_entries::Int = 0
    max_finishing_index_entries::Int = 0
    max_pending_faces::Int = 0
    stored_probe_segments::Int = 0
    stored_compact_entries::Int = 0
    stored_sample_walls::Int = 0
    max_finishing_segments::Int = 0
    max_clip_entries::Int = 0
    probe_segments::Int = 0
    incidence_entries::Int = 0
    physical_edges::Int = 0
    physical_tips::Int = 0
    max_incident_groups::Int = 0
    max_query_edges::Int = 0
    separator_cells::Int = 0
    graph_cells::Int = 0
    graph_arcs::Int = 0
    blocks::Int = 0
end

# Timed benchmark runs opt in. The default path never reads the clock.
macro phase(stats, field, expr)
    quote
        local phases = $(esc(stats)).phases
        local start = isnothing(phases) ? UInt64(0) : time_ns()
        local value = $(esc(expr))
        if !isnothing(phases)
            phases.$field += time_ns()-start
        end
        value
    end
end

function frame_exit(g::Geometry,p,d)
    side = d > 0 ? 3 : 1
    frame_contact((p[1],g.frame[side][2]),side)
end

function clipped_portions(g::Geometry,b::Block)
    r = chain_contact(g,b.extreme,clamp(b.extreme+1,b.lo+1,b.hi))
    a,b,c,d = clipped_frame(g,r.point[1])
    Portion[Portion(frame_contact(a,1),frame_contact(b,1),-1),
        Portion(frame_contact(b,2),r,-2),Portion(r,frame_contact(c,2),-2),
        Portion(frame_contact(c,3),frame_contact(d,3),-3),
        Portion(frame_contact(d,4),frame_contact(a,4),-4)]
end

function touches(e::Entry,p::Contact)
    if e.kind == BANK
        return on_chain(p) && min(e.a.parameter,e.b.parameter) <= p.parameter <= max(e.a.parameter,e.b.parameter)
    end
    on_segment(p.point,e.a.point,e.b.point)
end

# A tied probe can return a frame contact at a junction. Recover a chain
# parameter from any explicit endpoint at that point before testing runs.
function junction_contact(cells,p::Contact,stats)
    on_chain(p) && return p
    for f in cells, e in f.entries
        stats.incidence_entries += 1
        e.kind == BANK && continue
        e.a.point == p.point && on_chain(e.a) && return e.a
        e.b.point == p.point && on_chain(e.b) && return e.b
    end
    p
end

function incident_groups(map::QueryMap,p::Contact,stats::Statistics)
    p = junction_contact(map.cells,p,stats)
    groups = Int[]
    for (i,f) in pairs(map.cells)
        stats.incidence_entries += length(f.entries)
        any(e->touches(e,p),f.entries) || continue
        label = map.labels[i]
        label in groups || push!(groups,label)
    end
    stats.max_incident_groups = max(stats.max_incident_groups,length(groups))
    groups
end

function scan_group(g::Geometry,map::QueryMap,group,p,d,best,stats)
    for i in map.groups[group],e in map.cells[i].entries
        if e.kind == BANK
            edges = edge_span(e)
            stats.physical_edges += length(edges)
            for j in edges
                best = take_nearer(best,original_edge_hit(g,j,p,d),d)
            end
        elseif e.kind == WALL
            for tip in (e.a,e.b)
                on_chain(tip) || continue
                stats.physical_tips += 1
                tip.point[1] == p[1] && d*(tip.point[2]-p[2]) > 0 &&
                    (best = take_nearer(best,tip,d))
            end
        end
    end
    best
end

function physical_query(g::Geometry,s::Supplier,p::Point,d::Int,stats::Statistics;audit=nothing)
    stats.queries += 1
    b = s.block
    best = frame_exit(g,p,d)
    best.point == p && return best
    r = vertex(g,b.extreme)
    if p[1] >= r[1]
        return p[1] == r[1] && d*(r[2]-p[2]) > 0 ?
            chain_contact(g,b.extreme,clamp(b.extreme+1,b.lo+1,b.hi)) : best
    end
    before = stats.physical_edges
    if isnothing(s.map)
        stats.physical_edges += b.hi-b.lo
        for i in b.lo+1:b.hi
            best = take_nearer(best,original_edge_hit(g,i,p,d),d)
        end
    else
        map = s.map
        stats.probe_segments += length(map.probe)
        probe = direct_hit(g,map.probe,p,d;inclusive=true)
        isnothing(probe) && error("clipped frame has no probe contact")
        groups = incident_groups(map,probe,stats)
        for label in groups
            best = scan_group(g,map,label,p,d,best,stats)
        end
        isnothing(audit) || audit(:probe,(;block=b,origin=p,d,probe,groups,hit=best))
    end
    stats.max_query_edges = max(stats.max_query_edges,stats.physical_edges-before)
    best
end
