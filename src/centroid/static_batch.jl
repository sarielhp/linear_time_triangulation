# A junction belongs to its outgoing entry. Slot plus distance from its
# beginning orders visits on the fixed compact boundary, including slit banks.
const VisitKey = Tuple{Int,Scalar}

function visit_key(f::Face,v::Visit)
    e = f.entries[v.slot]
    offset = if !v.interior
        zero(Scalar)
    elseif e.kind == BANK
        abs(v.contact.parameter-e.a.parameter)
    else
        sum(abs,difference(v.contact.point,e.a.point))
    end
    (v.slot,offset)
end

struct LightArc
    start::Visit
    stop::Visit
    lo::VisitKey
    hi::VisitKey
    wall::Entry
end

# The heavy child contains the forward dart exactly when child one is heavier.
function light_arc(f,gap,a,b,counts,id)
    wall = Entry(WALL,id,gap.a,gap.b)
    if counts[1] < counts[2]
        a,b = b,a
        wall = reverse_entry(wall)
    end
    LightArc(a,b,visit_key(f,a),visit_key(f,b),wall)
end

# Compare visits in the circular order beginning at origin.
cyclic_key(origin,p) = (p < origin,p)
function contains_arc(outer,inner)
    a,b = cyclic_key(outer.lo,inner.lo),cyclic_key(outer.lo,inner.hi)
    a <= b <= cyclic_key(outer.lo,outer.hi)
end

function append_retained!(entries,f,arc,following)
    arc.hi == following.lo && return
    a,b = arc.stop,following.start
    i = a.slot
    e = f.entries[i]
    if i == b.slot && arc.hi < following.lo
        push!(entries,Entry(e.kind,e.id,a.contact,b.contact))
        return
    end
    push!(entries, a.interior ? Entry(e.kind,e.id,a.contact,e.b) : e)
    i = mod1(i+1,length(f.entries))
    while i != b.slot
        push!(entries,f.entries[i])
        i = mod1(i+1,length(f.entries))
    end
    if b.interior
        e = f.entries[i]
        push!(entries,Entry(e.kind,e.id,e.a,b.contact))
    end
end

function splice_batch(f::Face,arcs,stats)
    isempty(arcs) && return f
    stats.batches += 1
    ordered = sort(arcs;by=a->(a.lo,a.hi))
    unique!(a->(a.lo,a.hi),ordered)
    stats.duplicate_arcs += length(arcs)-length(ordered)
    keep = [a for a in ordered if !any(b->(a.lo,a.hi) != (b.lo,b.hi) && contains_arc(b,a),ordered)]
    stats.nested_arcs += length(ordered)-length(keep)
    stats.spliced_arcs += length(keep)
    result = Entry[]
    for (i,a) in pairs(keep)
        push!(result,a.wall)
        following = keep[mod1(i+1,length(keep))]
        stats.adjacent_arcs += Int(a.hi == following.lo)
        append_retained!(result,f,a,following)
    end
    Face(result)
end
