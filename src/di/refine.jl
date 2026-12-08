# The rightmost vertex separates the compact chain-side face from a box-only
# exterior face. Keep the two real chord twins on that shared boundary.
function extreme_subdivision(g,b)
    left = S.open_root(g,b.lo,b.hi,b.extreme)
    r = generator_contact(g,b,b.extreme+1)
    down,up = S.frame_exit(g,r.point,-1),S.frame_exit(g,r.point,1)
    chords = [Chord(S.Gap(r,down),b.extreme+1),Chord(S.Gap(r,up),b.extreme+1)]
    lower = S.Entry(S.WALL,1,down,r)
    upper = S.Entry(S.WALL,2,r,up)
    entries = map(left.entries) do e
        e.kind == S.FRAME && e.id == 2 ? (e.b.point == r.point ? lower : upper) : e
    end
    _,br,tr,_ = g.frame
    exterior = S.Face(S.Entry[S.frame_edge(down.point,br,1),S.frame_edge(br,tr,2),
        S.frame_edge(tr,up.point,3),S.reverse_entry(upper),S.reverse_entry(lower)])
    Subdivision([S.Face(entries),exterior],chords)
end

function insert_chord!(g,subdivision,chord)
    gap = chord.gap
    d = S.direction(gap)
    for (i,f) in pairs(subdivision.cells)
        a = S.locate(g,f,gap.a,d)
        isnothing(a) && continue
        b = S.locate(g,f,gap.b,-d)
        isnothing(b) && error("DI initial chord did not meet its starting cell")
        push!(subdivision.chords,chord)
        x,y = S.split_face(f,gap,a,b,length(subdivision.chords))
        subdivision.cells[i] = x
        push!(subdivision.cells,y)
        return
    end
    error("DI could not insert an initial or base-case chord")
end

function initial_subdivision(h,id,b)
    g = h.geometry
    subdivision = extreme_subdivision(g,b)
    children = isnothing(h.blocks[2id+1]) ? (2id,) : (2id,2id+1)
    for t in (b.lo,b.hi)
        t == b.extreme && continue
        p = generator_contact(g,b,t+1)
        for d in (-1,1)
            hit = shoot_from_targets(h,children,p.point,d,t+1)
            insert_chord!(g,subdivision,Chord(S.Gap(p,hit),t+1))
        end
    end
    subdivision
end

function small_guide(h,id,b)
    cached = h.small_guides[id]
    isnothing(cached) || return cached
    g = h.geometry
    chords = Chord[]
    for i in b.lo+1:b.hi+1
        p = generator_contact(g,b,i)
        for d in (-1,1)
            h.stats.small_guide_edge_tests += b.hi-b.lo
            hit = direct_shoot(g,b,p.point,d)
            push!(chords,Chord(S.Gap(p,hit),i))
        end
    end
    h.stats.small_guides += 1
    h.small_guides[id] = chords
    chords
end

function small_subdivision(h,id)
    g = h.geometry
    b = h.blocks[id]::S.Block
    subdivision = extreme_subdivision(g,b)
    for chord in small_guide(h,id,b)
        chord.generator == b.extreme+1 && continue
        insert_chord!(g,subdivision,chord)
    end
    subdivision
end

function guide_chords(h,id)
    b = h.blocks[id]::S.Block
    is_small(h,b) ? small_guide(h,id,b) : (h.maps[id]::RoughMap).subdivision.chords
end

function on_bank(g,f,slot,bank,p,d)
    t = p.parameter
    if t == bank.a.parameter
        prev = f.entries[mod1(slot-1,length(f.entries))]
        return S.enters(g,bank,prev,bank.a,prev.b,d)
    elseif t == bank.b.parameter
        next = f.entries[mod1(slot+1,length(f.entries))]
        return S.enters(g,next,bank,next.a,bank.b,d)
    end
    S.enters(g,bank,bank,p,p,d)
end

struct Trial
    chord::Chord
    a::S.Visit
    b::S.Visit
    parts::Tuple{S.Face,S.Face}
    weights::Tuple{Int,Int}
    anchored::Bool
end

function test_chord(h,c,weight,targets,p,d,generator,wall)
    g = h.geometry
    h.stats.tested_chords += 1
    hit = shoot_from_targets(h,targets,p.point,d,generator)
    gap = S.Gap(p,hit)
    a,b = S.locate(g,c,p,d),S.locate(g,c,hit,-d)
    isnothing(a) && error("DI trial lost its start visit in the fixed cell")
    isnothing(b) && error("DI trial lost its end visit in the fixed cell")
    parts = S.split_face(c,gap,a,b,wall)
    weights = map(f -> cell_weight(h,f),parts)
    anchored = p.point == g.vertices[generator] || hit.point == g.vertices[generator]
    h.stats.unanchored_trials += Int(!anchored)
    sum(weights) == weight-Int(anchored) ||
        error("DI trial does not conserve missing anchored chords")
    parts[1].sides+parts[2].sides == c.sides+2 ||
        error("DI trial does not conserve boundary chords")
    Trial(Chord(gap,generator),a,b,parts,weights,anchored)
end

function light_arc_less(a,b)
    a.lo == b.lo ? S.cyclic_key(a.lo,b.hi) < S.cyclic_key(a.lo,a.hi) : a.lo < b.lo
end

# The light arcs on the original boundary are nested or disjoint. Sort by
# start, taking the outside arc first at equal starts, then remove contained
# arcs. Only the last surviving arc can contain an earlier arc across the seam.
function splice_light_arcs(c,arcs)
    sort!(arcs;lt=light_arc_less)
    keep = S.LightArc[]
    for arc in arcs
        if isempty(keep) || !S.contains_arc(last(keep),arc)
            push!(keep,arc)
        end
    end
    tail = last(keep)
    if tail.hi < tail.lo
        first_retained = 1
        while first_retained < length(keep) && S.contains_arc(tail,keep[first_retained])
            first_retained += 1
        end
        deleteat!(keep,1:first_retained-1)
    end
    for i in eachindex(keep)
        arc,next = keep[i],keep[mod1(i+1,length(keep))]
        if length(keep) > 1 && S.cyclic_key(arc.lo,next.lo) < S.cyclic_key(arc.lo,arc.hi)
            error("DI light arcs overlap on the fixed cell's boundary")
        end
    end
    entries = S.Entry[]
    for (i,arc) in pairs(keep)
        push!(entries,arc.wall)
        S.append_retained!(entries,c,arc,keep[mod1(i+1,length(keep))])
    end
    S.Face(entries),keep
end

function trial_round(h,b,c,current,weight,wall,targets,arcs,by_count)
    seen = Set{Tuple{S.Scalar,Int}}()
    for (slot,bank) in pairs(current.entries)
        bank.kind == S.BANK || continue
        lo,hi = minmax(bank.a.parameter,bank.b.parameter)
        for id in block_cover(h,b,bank)
            guide = h.blocks[id]::S.Block
            a,z = max(lo,guide.lo),min(hi,guide.hi)
            for chord in guide_chords(h,id)
                d = S.direction(chord.gap)
                for (p,dir) in ((chord.gap.a,d),(chord.gap.b,-d))
                    h.stats.guide_endpoints += 1
                    S.on_chain(p) && a <= p.parameter <= z || continue
                    key = (p.parameter,dir)
                    key in seen && continue
                    on_bank(h.geometry,current,slot,bank,p,dir) || continue
                    push!(seen,key)
                    trial = test_chord(h,c,weight,targets,p,dir,chord.generator,wall)
                    counts = by_count ? map(f -> f.sides,trial.parts) : trial.weights
                    balanced = by_count ? max(counts...) < c.sides : 4max(counts...) <= 3weight
                    balanced && return trial
                    push!(arcs,S.light_arc(c,trial.chord.gap,trial.a,trial.b,counts,
                        -h.stats.tested_chords))
                end
            end
        end
    end
    nothing
end

function balanced_chord(h,b,c,weight,wall,by_count;audit=nothing)
    stats = h.stats
    stats.searches += 1
    current = c
    targets = cell_targets(h,b,(c,),(1,))
    arcs = S.LightArc[]
    round = 0
    while true
        round += 1
        stats.rounds += 1
        stats.max_rounds = max(stats.max_rounds,round)
        stats.multiround_searches += Int(round == 2)
        bank_edges = maximum(e -> e.kind == S.BANK ? length(S.edge_span(e)) : 0,current.entries)
        stats.max_round_wall_count = max(stats.max_round_wall_count,current.sides)
        stats.max_round_bank_edges = max(stats.max_round_bank_edges,bank_edges)
        initial_count = length(arcs)
        chosen = trial_round(h,b,c,current,weight,wall,targets,arcs,by_count)
        isnothing(chosen) || return chosen
        length(arcs) > initial_count || error(
            "DI chord search found no inward guide chord (block $(b.lo):$(b.hi), round $round, " *
            "weight $weight, wall count $(current.sides), longest bank $bank_edges)")
        next,arcs = splice_light_arcs(c,arcs)
        stats.surviving_light_arcs += length(arcs)
        next.entries == current.entries && error("DI chord search did not shrink its current cell")
        isnothing(audit) || audit(:round,(;block=b,round,cell=c,current,next,bank_edges))
        current = next
    end
end

function refine(h,id,threshold;audit=nothing)
    b = h.blocks[id]::S.Block
    initial = initial_subdivision(h,id,b)
    pending = [(f,cell_weight(h,f)) for f in initial.cells]
    sum(last,pending) == 2*(b.hi-b.lo+1)-length(initial.chords) ||
        error("DI initial cells do not partition the missing anchored chords")
    leaves = S.Face[]
    chords = initial.chords
    while !isempty(pending)
        c,weight = pop!(pending)
        by_count = c.sides > 5
        if !by_count && weight <= threshold
            push!(leaves,c)
            continue
        end
        by_count && c.sides != 6 && error("DI REFINE cell has more than six boundary chords")
        trial = balanced_chord(h,b,c,weight,length(chords)+1,by_count;audit)
        push!(chords,trial.chord)
        h.stats.chord_splits += Int(by_count)
        h.stats.weight_splits += Int(!by_count)
        h.stats.unanchored_splits += Int(!trial.anchored)
        isnothing(audit) || audit(:split,(;block=b,cell=c,weight,by_count,trial))
        for i in 2:-1:1
            push!(pending,(trial.parts[i],trial.weights[i]))
        end
    end
    Subdivision(leaves,chords)
end
