struct SharedBank
    supplier::Int
    lo::Scalar
    hi::Scalar
    bank::Int
end

block_id(padded,lo,width) = padded÷width + lo÷width

function shared_banks(f::Face,b::Block,padded,suppliers)
    shared = SharedBank[]
    for e in f.entries
        e.kind == BANK || continue
        lo,hi = minmax(e.a.parameter,e.b.parameter)
        first_edge,last_edge = floor(Int,lo),ceil(Int,hi)-1
        width = min(nextpow(2,last_edge-first_edge+1),b.width÷2)
        for left in fld(first_edge,width)*width:width:fld(last_edge,width)*width
            index = block_id(padded,left,width)
            s = suppliers[index]::Supplier
            a,z = max(lo,left),min(hi,left+width)
            extreme = s.block.extreme
            if a < extreme < z
                push!(shared,SharedBank(index,a,Scalar(extreme),e.id),
                    SharedBank(index,Scalar(extreme),z,e.id))
            else
                push!(shared,SharedBank(index,a,z,e.id))
            end
        end
    end
    shared
end

function departure_bank(g::Geometry,p::Contact,d::Int)
    # Interior point, or an original vertex whose two incident edges
    # are both in the open shared interval. Turning vertices can admit
    # the same vertical direction on both sides only at a slit tip.
    t = p.parameter
    a = difference(vertex(g,ceil(Int,t)-1),p.point)
    b = difference(vertex(g,floor(Int,t)+1),p.point)
    open_sector_contains(b,a,(0,d)) ? 1 : -1
end

function project_gap(g::Geometry,f::Face,suppliers,targets,p::Contact,d,stats,audit)
    best = nothing
    for index in targets
        s = suppliers[index]::Supplier
        best = take_nearer(best,physical_query(g,s,p.point,d,stats;audit),d)
    end
    for e in f.entries
        e.kind == BANK && continue
        part = Portion(e.a,e.b,e.kind == FRAME ? -e.id : 0)
        best = take_nearer(best,portion_hit(g,part,p.point,d),d)
    end
    isnothing(best) && error("the projected gap has no far contact")
    Gap(p,best)
end

selected_counts(f::Face,parts) = f.sides == 10 ?
    (parts[1].sides-1,parts[2].sides-1) : (parts[1].marks,parts[2].marks)

function score_gap(g::Geometry,c::Face,gap::Gap,stats::Statistics)
    stats.compact_reads += 3length(c.entries)
    split = split_face(g,c,gap,0)
    selected_counts(c,split)
end

function sieve_trial(g,c,current,suppliers,targets,p,d,stats,audit)
    stats.compact_reads += length(current.entries)
    start = @phase stats clipping locate(g,current,p,d)
    isnothing(start) && return nothing
    stats.endpoint_trials += 1
    gap = @phase stats projection project_gap(g,c,suppliers,targets,p,d,stats,audit)
    counts = @phase stats scoring score_gap(g,c,gap,stats)
    balanced = 5min(counts...) >= sum(counts)
    if !balanced
        stats.compact_reads += 2length(current.entries)
        stats.failed_trials += 1
        current = @phase stats clipping begin
            finish = locate(g,current,gap.b,-d)
            isnothing(finish) && error("projected gap lost its far visit after clipping")
            parts = split_face(current,gap,start,finish,-stats.clips-1)
            parts[counts[1] > counts[2] ? 1 : 2]
        end
        stats.clips += 1
        stats.max_clip_entries = max(stats.max_clip_entries,length(current.entries))
    end
    (;gap,counts,balanced,current)
end

function batch_trial(g,c,arcs,suppliers,targets,p,d,stats,audit)
    stats.endpoint_trials += 1
    gap = @phase stats projection project_gap(g,c,suppliers,targets,p,d,stats,audit)
    a,b,counts = @phase stats scoring begin
        start,stop = locate(g,c,p,d),locate(g,c,gap.b,-d)
        (isnothing(start) || isnothing(stop)) && error("projected gap lost a fixed-face visit")
        stats.compact_reads += 3length(c.entries)
        parts = split_face(c,gap,start,stop,0)
        (start,stop,selected_counts(c,parts))
    end
    balanced = 5min(counts...) >= sum(counts)
    if !balanced
        stats.failed_trials += 1
        @phase stats clipping push!(arcs,light_arc(c,gap,a,b,counts,-stats.failed_trials))
    end
    (;gap,counts,balanced,current=c)
end

function finish_search(g,c,current,stats,audit)
    segments = expand(g,current)
    stats.local_searches += 1
    stats.finishing_segments += length(segments)
    stats.max_finishing_segments = max(stats.max_finishing_segments,length(segments))
    index = FinishingIndex(segments)
    records = sum(length,index.nonvertical.lists) + length(index.endpoints)
    stats.finishing_index_entries += records
    stats.max_finishing_index_entries = max(stats.max_finishing_index_entries,records)
    for (p,d) in inward_rays(segments)
        hit = finishing_hit(g,index,segments,p.point,d)
        isnothing(hit) && error("an inward finishing ray has no hit")
        gap = Gap(p,hit)
        stats.local_candidates += 1
        counts = score_gap(g,c,gap,stats)
        if 5min(counts...) >= sum(counts)
            isnothing(audit) || audit(:finish,(;gap,counts,segments=length(segments)))
            return gap
        end
    end
    error("no balanced gap in the surviving face (marks=$(c.marks), sides=$(c.sides))")
end

function find_cut(g::Geometry,c::Face,b::Block,padded,suppliers,stats::Statistics;audit=nothing)
    shared = shared_banks(c,b,padded,suppliers)
    targets = Int[]
    for bank in shared
        bank.supplier in targets || push!(targets,bank.supplier)
    end
    subdivision = stats.strategy === :centroid ? TrialSubdivision(c) : nothing
    current = c
    arcs = stats.strategy === :batch ? LightArc[] : nothing
    for bank in shared
        supplier = suppliers[bank.supplier]::Supplier
        for wall in supplier.sample,d in (direction(wall),-direction(wall))
            stats.suggestions += 1
            p = d == direction(wall) ? wall.a : wall.b
            on_chain(p) && bank.lo < p.parameter < bank.hi || continue
            departure_bank(g,p,d) == bank.bank || continue
            sparse = !isnothing(supplier.map) && length(supplier.sample) < length(supplier.map.cells)-1
            stats.sparse_suggestions += Int(sparse)
            if !isnothing(subdivision)
                stats.endpoint_trials += 1
                stats.sparse_trials += Int(sparse)
                gap = @phase stats projection project_gap(g,c,suppliers,targets,p,d,stats,audit)
                @phase stats clipping install_trial!(g,subdivision,gap)
                continue
            end
            trial = if isnothing(arcs)
                sieve_trial(g,c,current,suppliers,targets,p,d,stats,audit)
            else
                batch_trial(g,c,arcs,suppliers,targets,p,d,stats,audit)
            end
            isnothing(trial) && continue
            stats.sparse_trials += Int(sparse)
            isnothing(audit) || audit(:trial,(;wall,bank,trial...))
            trial.balanced && return trial.gap
            current = trial.current
        end
    end
    if !isnothing(subdivision)
        choice = @phase stats scoring centroid_choice(subdivision,c.sides == 10)
        isnothing(audit) || audit(:centroid,(;subdivision,choice,face=c))
        !isnothing(choice.gap) && return choice.gap
        current = subdivision.cells[choice.cell]
    elseif !isnothing(arcs)
        current = @phase stats clipping splice_batch(c,arcs,stats)
    end
    @phase stats finishing finish_search(g,c,current,stats,audit)
end
