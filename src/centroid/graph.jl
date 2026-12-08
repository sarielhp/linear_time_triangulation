const BPG = EmbeddedGraphs.BPG
const BankPosition = Tuple{Scalar,Scalar,Int,Int}
const RotationPosition = Tuple{Int,Scalar,Int}

function record_adjacency!(edges,positions,u,i,x,v,j,y)
    u == v && return
    k = 2length(edges)+1
    push!(edges,EmbeddedGraphs.Edge(u,v,k,k+1))
    push!(positions[u],(i,x,k))
    push!(positions[v],(j,y,k+1))
end

function record_bank_adjacencies!(edges,positions,positive,negative)
    sort!(positive;alg=MergeSort)
    sort!(negative;alg=MergeSort)
    i,j = 1,1
    while i <= length(positive) && j <= length(negative)
        a,b,u,ui = positive[i]
        c,d,v,vi = negative[j]
        lo,hi = max(a,c),min(b,d)
        if lo < hi
            x = (lo+hi)/2
            record_adjacency!(edges,positions,u,ui,x,v,vi,-x)
        end
        b <= d && (i+=1)
        d <= b && (j+=1)
    end
end

function cell_graph(cells,wall_count)
    positive,negative = BankPosition[],BankPosition[]
    edges = EmbeddedGraphs.Edge[]
    positions = [RotationPosition[] for _ in cells]
    twins = fill((0,0),wall_count)
    for (i,f) in pairs(cells), (j,e) in pairs(f.entries)
        if e.kind == BANK
            lo,hi = minmax(e.a.parameter,e.b.parameter)
            push!(e.id == 1 ? positive : negative,(lo,hi,i,j))
        elseif e.kind == WALL
            u,k = twins[e.id]
            if u == 0
                twins[e.id] = (i,j)
            else
                record_adjacency!(edges,positions,u,k,Scalar(0),i,j,Scalar(0))
            end
        end
    end
    record_bank_adjacencies!(edges,positions,positive,negative)
    rotations = [[id for (_,_,id) in sort!(list;alg=MergeSort)] for list in positions]
    simple = EmbeddedGraphs.simplify(rotations,edges;universe_size=2length(edges))
    BPG.PlanarGraph(simple.neighbors)
end

function partition_limit(n::Int)
    target = widen(n)^2
    lo,hi = 1,n
    while lo < hi
        mid = lo+(hi-lo)÷2
        # Compare mid^3 to n^2 without overflowing the widened integer.
        mid >= cld(target,widen(mid)^2) ? (hi=mid) : (lo=mid+1)
    end
    lo
end

function connected_groups(graph,part_of)
    groups = Vector{Int}[]
    labels = zeros(Int,length(part_of))
    for (i,partition) in pairs(part_of)
        labels[i] == 0 || continue
        push!(groups,[i])
        group = last(groups)
        label = length(groups)
        labels[i] = label
        iszero(partition) && continue
        cursor = 1
        while cursor <= length(group)
            for j in BPG.neighbor_order(graph,group[cursor])
                labels[j] == 0 && part_of[j] == partition || continue
                push!(group,j)
                labels[j] = label
            end
            cursor += 1
        end
    end
    groups,labels
end

function probe_map(g,b,cells,groups,labels,separator)
    probe = clipped_portions(g,b)
    for i in separator, e in cells[i].entries
        expand!(probe,g,e)
    end
    QueryMap(cells,groups,labels,probe)
end

function query_map(g,b,cells,wall_count,stats)
    graph = cell_graph(cells,wall_count)
    partition = PlanarPartitions.separator_partition(graph,partition_limit(length(cells)))
    groups,labels = connected_groups(graph,partition.part_of)
    stats.graph_cells += length(cells)
    stats.graph_arcs += BPG.Graphs.ne(graph)
    stats.separator_cells += length(partition.separator)
    probe_map(g,b,cells,groups,labels,partition.separator)
end
