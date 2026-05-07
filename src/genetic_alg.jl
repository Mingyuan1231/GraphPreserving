#using GraphPreserving
using QuantumClifford
using Random
using Statistics
using Graphs

#graph is fixed and tail pairs can be precomputed
struct GAContext
    state::GraphState
    tail_pairs::Vector{Tuple{Int,Int}}
end
GAContext(st::GraphState) = GAContext(st, find_tail_pairs(st.adj))

mutable struct Individual
    history::String
    n::Int          #number of raw states
    q::Int          #number of qubits
    k::Int         #number of state to keep
    r::Int         #number of registers
    fin::Float64  #input fidelity
    p2::Float64   #depolarizing noise parameter
    η::Float64   #measurement noise parameter
    ops::Vector{Union{Hgroup,Bgroup,GraphMeasure}}
    success::Float64
    fout::Vector{Float64}
    ctx::GAContext #graph state context
end


function drop_op(indiv::Individual)
    new_indiv = deepcopy(indiv)
    l=length(new_indiv.ops)
    del_idx=rand(1:l)
    t=0
    while new_indiv.ops[del_idx] isa GraphMeasure
        t+=1
        if t>l
            return new_indiv
        end
        del_idx=rand(1:l)
    end
    deleteat!(new_indiv.ops, del_idx)
    new_indiv.history = "drop_m"
    return new_indiv
end

function gain_op(indiv::Individual)
    new_indiv = deepcopy(indiv)
    n = indiv.n
    q = indiv.q
    k = indiv.k
    r = indiv.r
    ctx=indiv.ctx
    st=ctx.state

    #measure number
    measure_count=count(op -> op isa GraphMeasure, new_indiv.ops)

    if measure_count < (n-r)
        gate=GraphMeasure(q,rand((1,3)), rand(k+1:r)) #no need to worry about k+1>r since measurement will be added ahead

    elseif rand()<0.5
        s1=rand(1:r)
        s2=rand(1:r)
        while s2==s1
            s2=rand(1:r)
        end
        gate=Hgroup(rand(1:6), s1, s2, st)
    elseif !isempty(ctx.tail_pairs)
        tail, _ = rand(ctx.tail_pairs)
        s1=rand(1:r)
        s2=rand(1:r)
        while s2==s1
            s2=rand(1:r)
        end
        gate=Bgroup(rand(1:8), s1, s2, tail, st)
    else
        #cover for no tail graph, just add a random H group
        s1=rand(1:r)
        s2=rand(1:r)
        while s2==s1
            s2=rand(1:r)
        end
        gate=Hgroup(rand(1:6), s1, s2, st) 
    end

    if isempty(new_indiv.ops)
        push!(new_indiv.ops, gate)
    else
        insert!(new_indiv.ops, rand(1:length(new_indiv.ops)+1), gate)
    end

    new_indiv.history = "gain_m"
    return new_indiv
end

function swap_op(indiv::Individual)
    new_indiv = deepcopy(indiv)
    ind1, ind2 = rand(1:length(new_indiv.ops)), rand(1:length(new_indiv.ops))
    op1, op2 = new_indiv.ops[ind1], new_indiv.ops[ind2]
    new_indiv.ops[ind1] = op2
    new_indiv.ops[ind2] = op1
    new_indiv.history = "swap_m"
    return new_indiv
end


#not sure about mutate measurement yet
function _mutate(m::GraphMeasure, ctx::GAContext)
    n  = m.n
    idx = m.graph_index
    new_basis = (m.basis_idx == 1) ? 3 : 1
    return GraphMeasure(n, new_basis, idx)
end

function _mutate(g::Hgroup, ctx::GAContext)
    g1, g2 = g.graph_idx1, g.graph_idx2
    st     = ctx.state
    u = rand()

    if (u < 0.30) && !isempty(ctx.tail_pairs)
        tail, _ = rand(ctx.tail_pairs)              # 只传 tail
        return Bgroup(rand(1:8), g1, g2, tail, st)  # B 的另一个端点在构造器里确定
    else
        return Hgroup(rand(1:6), g1, g2, st)
    end
end

function _mutate(g::Bgroup, ctx::GAContext)
    g1, g2 = g.graph_idx1, g.graph_idx2
    st     = ctx.state

    if rand() < 0.3
        # B → H
        new_h = rand(1:6)
        return Hgroup(new_h, g1, g2, st)
    else
        # 仍为 B 组
        if rand() < 0.3 && !isempty(ctx.tail_pairs)
            # 换 tail（neighbor 构造器里自动确定）
            tail, _ = rand(ctx.tail_pairs)
            new_b   = rand(1:8)  # gate 也随机一下
            return Bgroup(new_b, g1, g2, tail, st)
        else
            # 保持 tail，只换 gate_idx（避免与当前相同）
            new_b = rand(1:8)
            return Bgroup(new_b, g1, g2, g.tail_idx, st)
        end
    end
end

function mutate(indiv::Individual)
    new_indiv = deepcopy(indiv)
    ctx=indiv.ctx

    new_indiv.ops = [_mutate(gate,ctx) for gate in new_indiv.ops]
    new_indiv.history = "ops_m"
    return new_indiv
end    

function new_child(indiv::Individual, indiv2::Individual, max_ops::Int)
    n = indiv.n      # 系统中可用的拷贝上限（与 GHZ 版一致使用）
    q = indiv.q      # 每份图的 qubit 数（这里不直接用，但保持一致性）
    k = indiv.k      # 需要“保留”的前 k 份（不终测）
    r = indiv.r      # 当前个体中实际使用的拷贝数

    new_indiv = deepcopy(indiv)

    ops1, ops2 = indiv.ops, indiv2.ops
    if rand() < 0.5
        ops1 = ops1[end:-1:1]
    end
    if isempty(ops1) || isempty(ops2)
        return new_indiv
    end
    if rand() < 0.5
        ops2 = ops2[end:-1:1]
    end

    # 从父母两边拼接并随机选不超过 max_ops 的操作
    combined_ops = vcat(ops1, ops2)
    take = min(length(combined_ops), max_ops)
    select_ops = combined_ops[randperm(length(combined_ops))[1:take]]

    # 中间步骤的测量数量上限为 n - r
    measure_count = count(op -> op isa GraphMeasure, select_ops)
    while measure_count > (n - r)
        # 删掉一个中间的 GraphMeasure（从前往后找，找到就删一个）
        idx = findfirst(op -> op isa GraphMeasure, select_ops)
        idx === nothing && break
        deleteat!(select_ops, idx)
        measure_count -= 1
    end

    # 在电路末尾追加终止测量：保留前 k 份，测量 k+1..r
    # GraphMeasure 只需要 graph_idx（A:X / B:Z 的细节在 measure! 内部处理）
    for i in (k+1):r
        push!(select_ops, GraphMeasure(q,rand((1,3)), i))  # graph_idx 随机选 A 或 B
    end

    new_indiv.ops = select_ops
    new_indiv.history = "child"
    return new_indiv
end


mutable struct Population
    n::Int
    q::Int
    k::Int
    r::Int
    fin::Float64
    p2::Float64
    η::Float64
    min_success::Float64
    population_size::Int
    max_gen::Int
    max_ops::Int
    starting_ops::Int
    pairs::Int
    children_per_pair::Int
    mutants_per_individual_per_type::Int
    p_lose_operation::Float64
    p_add_operation::Float64
    p_swap_operations::Float64
    p_mutate_operations::Float64
    individuals::Vector{Individual}
    selection_history::Dict{String, Vector{Int64}}
    ctx::GAContext 
end


function ini_pop!(population::Population)
    # unpack
    n, q, k, r = population.n, population.q, population.k, population.r
    fin, p2, η = population.fin, population.p2, population.η
    min_success = population.min_success
    ctx = population.ctx
    st  = ctx.state
    tails = ctx.tail_pairs

    population.individuals = Vector{Individual}(undef, population.population_size)

    # helper: draw two distinct indices in 1..r
    random_pair = function (rmax::Int)
        a = rand(1:rmax); b = rand(1:rmax)
        while b == a; b = rand(1:rmax); end
        return a, b
    end

    for t in 1:population.population_size
        indiv = Individual(
            "random", n, q, k, r, fin, p2, η,
            Vector{Union{Hgroup,Bgroup,GraphMeasure}}(),  # ops
            0.0,  # success
            zeros(Float64, k),   # fout: Vector{Float64}
            ctx   # carry GAContext per-individual
        )

        # random “middle” ops count in [0, starting_ops-1] (robust to starting_ops ≤ 1)
        max_mid = max(population.starting_ops - 1, 0)
        num_ops = (max_mid == 0) ? 0 : rand(0:max_mid)

        # add random H/B ops
        for _ in 1:num_ops
            s1, s2 = random_pair(r)
            if !isempty(tails) && rand() < 0.5
                tail, _ = rand(tails)                       # only need the tail index
                push!(indiv.ops, Bgroup(rand(1:8), s1, s2, tail, st))
            else
                push!(indiv.ops, Hgroup(rand(1:6), s1, s2, st))
            end
        end

        # append terminal measurements: keep 1..k, measure k+1..r
        for idx in (k+1):r
            push!(indiv.ops, GraphMeasure(q, rand((1,3)), idx))  # 1=X, 3=Z
        end

        population.individuals[t] = indiv
    end
end
#=
function cull!(population::Population)
    population.individuals = population.individuals[1:population.population_size]
end
=#

function cull!(population::Population)
    ONE_EPS = 1e-12
    is_artifact(ind) = any(x -> isfinite(x) && x >= 1.0 - ONE_EPS, ind.fout)

    target = population.population_size
    inds = population.individuals

    # 1) 优先保留：非伪影
    kept = Vector{Individual}()
    sizehint!(kept, target)

    for ind in inds
        if !is_artifact(ind)
            push!(kept, ind)
            if length(kept) == target
                population.individuals = kept
                return nothing
            end
        end
    end

    # 2) 若非伪影不足以填满 population_size：
    #    用伪影从后往前补（或直接从剩余里补），确保长度不变，避免 BoundsError。
    #    这里选择“补伪影”以维持种群规模，但这些伪影会占据尾部名额。
    for ind in inds
        if is_artifact(ind)
            push!(kept, ind)
            if length(kept) == target
                population.individuals = kept
                return nothing
            end
        end
    end

    # 3) 极端情况：种群本身就不足 target（理论上不该发生，但防御）
    population.individuals = kept
    return nothing
end


function sort!(population::Population, current_gen::Int)
    Threads.@threads for i in eachindex(population.individuals)
        calculate_performance!(population.individuals[i], current_gen)
    end

    min_success = population.min_success

    bad(ind) = !(isfinite(ind.success) && ind.success > 0.0) || any(!isfinite, ind.fout)
    pass(ind) = !bad(ind) && ind.success >= min_success

    population.individuals = sort(
        population.individuals;
        by = ind -> (
            bad(ind) ? 0 : (pass(ind) ? 2 : 1),
            bad(ind) ? -Inf : minimum(ind.fout),
            bad(ind) ? -Inf : ind.success,
            -length(ind.ops)
        ),
        rev = true,
        alg = Base.Sort.MergeSort,
    )
    return nothing
end

function step!(population::Population,current_gen::Int)
    for indiv in population.individuals
        indiv.history = "survivor"
    end

    parents = [(rand(population.individuals), rand(population.individuals)) for i=1:population.pairs]
    for (p1, p2) in parents
        population.individuals = vcat(population.individuals, [new_child(p1, p2, population.max_ops) for j=1:population.children_per_pair])
    end

    for indiv in population.individuals[1:population.population_size]
        population.individuals = vcat(population.individuals, [drop_op(indiv) for i=1:population.mutants_per_individual_per_type if rand() < population.p_lose_operation && length(indiv.ops) > 0])
        population.individuals = vcat(population.individuals, [gain_op(indiv) for i=1:population.mutants_per_individual_per_type if rand() < population.p_add_operation && length(indiv.ops) < population.max_ops])
        population.individuals = vcat(population.individuals, [swap_op(indiv) for i=1:population.mutants_per_individual_per_type if rand() < population.p_swap_operations && length(indiv.ops) > 0])
        population.individuals = vcat(population.individuals, [mutate(indiv) for i=1:population.mutants_per_individual_per_type if rand() < population.p_mutate_operations && length(indiv.ops) > 0])
    end

    sort!(population,current_gen)
    cull!(population)
end

function run!(population::Population)
    for hist in ["manual", "survivor", "random", "child", "drop_m", "gain_m", "swap_m", "ops_m"]
        population.selection_history[hist] = Vector{Int64}()
    end
    ini_pop!(population)
    sort!(population,1)
    cull!(population)
    for i=1:population.max_gen
        step!(population,i)
        for hist in ["manual", "survivor", "random", "child", "drop_m", "gain_m", "swap_m", "ops_m"]
            push!(population.selection_history[hist], reduce(+, [1 for indiv in population.individuals if indiv.history==hist], init=0))
        end
    end
end


noisify(circuit, p2, η, fin) = [noisify(op, p2, η, fin) for op in circuit]

noisify(op::Hgroup, p2, η, fin) = QuantumClifford.NoisyGate(op, QuantumClifford.PauliNoise((1-p2)/3,(1-p2)/3,(1-p2)/3))
noisify(op::Bgroup, p2, η, fin) = QuantumClifford.NoisyGate(op, QuantumClifford.PauliNoise((1-p2)/3,(1-p2)/3,(1-p2)/3))
noisify(op::GraphMeasure, p2, η, fin) = NoisyGraphMeasureNoisyReset(op, η, fin)

function calculate_performance!(indiv::Individual, current_gen::Int) 
    n=indiv.n
    q=indiv.q
    k=indiv.k
    r=indiv.r
    
    t=1000*current_gen #total number of trials
    count = 0 #counting success trials
    fout = zeros(Int, k) #fidelity

    circuit = indiv.ops
    noisy_circuit = noisify(circuit, indiv.p2, indiv.η, indiv.fin)
    base = indiv.ctx.state  # GraphState

    for i in 1:t
        state = rand(GraphState,base,r,indiv.fin) # only need to consider r raw states, as constraint by register number.
        status = continue_stat

        for g in noisy_circuit
            state, status=applywstatus!(state, g)
            if status == failure_stat
                break
            end
        end

        if status == continue_stat
            count+=1
            for j in 1:k
                start_idx=(j-1)*q+1
                end_idx=j*q
                #fout[j]+=Int(state.phases[start_idx:end_idx] == zeros(Int,q))
                fout[j]+=Int(all(==(0), @view state.phases[start_idx:end_idx]))
            end
        end
    end

    indiv.success = count / t
    indiv.fout = count == 0 ? fill(NaN, k) : fout / count
end


import Base.show

function show(io::IO, hg::Hgroup)
    print(io, "Hgroup($(hg.gate_idx), $(hg.graph_idx1), $(hg.graph_idx2))")
end

function show(io::IO, bg::Bgroup)
    # 显示 tail 与其邻居，更直观
    print(io, "Bgroup($(bg.gate_idx), $(bg.graph_idx1), $(bg.graph_idx2), tail=$(bg.tail_idx), neighbor=$(bg.neighbor_idx))")
end
##
Base.active_repl.options.iocontext[:limit] = false
##
adj=[
    0 1 0 1;
    1 0 1 0;
    0 1 0 1;
    1 0 1 0
]
adj=[
    0 1 1 0;
    1 0 0 1;
    1 0 0 0;
    0 1 0 0
]

struct TopIndividual
    rank::Int
    success::Float64
    fout::Vector{Float64}
    ops_len::Int
    history::String
    ops::Vector{Union{Hgroup,Bgroup,GraphMeasure}}
end

results = Dict{Tuple{Int,Int,Float64}, Vector{TopIndividual}}()

Threads.@threads for n in 5:9
    for r in 5:5
        for fin in 0.7:0.025:0.95
            POP = Population(
                n,      # n
                4,      # q
                1,      # k
                r,      # r
                fin,    # fin
                0.99,   # p2
                0.99,   # η
                0.1,    # min_success
                50,     # population_size
                20,     # max_gen
                20,     # max_ops
                10,     # starting_ops
                10,     # pairs
                4,      # children_per_pair
                2,      # mutants_per_individual_per_type
                0.3,    # p_lose_operation
                0.3,    # p_add_operation
                0.3,    # p_swap_operations
                0.5,    # p_mutate_operations
                Vector{Individual}(),
                Dict{String, Vector{Int64}}(),
                GAContext(GraphState(adj))
            )

            run!(POP)

            top10 = Vector{TopIndividual}(undef, 10)

            for rank in 1:10
                ind = POP.individuals[rank]
                top10[rank] = TopIndividual(
                    rank,
                    ind.success,
                    copy(ind.fout),           # 防止后续被覆盖
                    length(ind.ops),
                    ind.history,
                    deepcopy(ind.ops)         # 若不需要存 ops，可删掉这行并修改结构体
                )
            end

            results[(n, r, fin)] = top10
        end
    end
end

open("results_filter_$ci.txt", "w") do io
    for ((n, r, fin), top10) in sort(collect(results); by=x->x[1])
        println(io, "n=$(n), r=$(r), fin=$(fin)")
        for ind in top10
            println(io,
                "rank=$(ind.rank)  ",
                "success=$(round(ind.success; digits=4))  ",
                "fout=$(round.(ind.fout; digits=4))  ",
                "ops_len=$(ind.ops_len)  ",
                "history=$(ind.history)"
            )
        end
        println(io, "-"^50)
    end
end

open("results_$ci.txt", "w") do io
    print(io, results)
end