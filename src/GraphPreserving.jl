module GraphPreserving

using QuantumClifford
using Graphs
#using LCOrbits
using LinearAlgebra
using Random
using Distributions

export GraphState,
    GraphOp,
    Hgroup,
    Bgroup,
    Pgroup,
    GraphMeasure,
    GraphGate,
    CNOT,
    CZ,
    Phase,
    PauliNoiseOp,
    NoisyGraphMeasureNoisyReset,
    bit_to_int,
    int_to_bit,
    generate_Hgroup,
    generate_Hperm,
    generate_Bgroup,
    generate_Bperm,
    generate_Pperm,
    bipartition_sets,
    get_bipartition_sets,
    find_tail_pairs,
    generate_state,
    graph_key,
    get_mer,
    measure!,
    validate_graph_gate,
    apply_pair_noise!,
    affected_idx,
    toQCcircuit

"""
Note ahead
Finding the MER is NP-hard problem, and to get full LC orbit is #P problem.
for example:
    n=10, there are 3132 different lc orbits,
    n=11, there are 40457 different lc orbits,
    n=12, there are 1274068 different lc orbits,
Two type of input which depends on qubit number, if n<=12 which has database, then use the lib
otherwise use dumb way, check bipartitness and number of tails, which can partially be done.
"""

#region Initialization
#######################
#Initialization
#######################
"""
convert bit(phase) to int
"""
function bit_to_int(bits)
    value = 0
    for (index, bit) in enumerate(reverse(bits))
        value += Int(bit) << (index - 1)
    end
    return value + 1 # +1 so that we use julia indexing convenctions
end

"""
convert int to bit(phase)
"""
function int_to_bit(int,digits)     #digits should be 2n, as dealing with 2 input state, n qubit each
    int = int - 1 # -1 so that we use julia indexing conventions
    Bool[int>>shift&0x1 for shift in digits-1:-1:0]
end
"""
Initialization
"""

"""
Generate all gates for H gorup
There are six gates in H group, which are [ID,SWAP,CNOT12,CNOT21,DCX12,DCX21]
The idx of these gate already be found in the twoqubitgates, which are [121,2,3,151,63,62]
This function return all these gates in the vector form in the order of [ID,SWAP,CNOT12,CNOT21,DCX12,DCX21]
"""
function generate_Hgroup() #generate H group 
    sameinx=[121,2,3,151,63,62] #in the order of [ID,SWAP,CNOT12,CNOT21,DCX12,DCX21]
    samegate=[]
    for i in 1:6
        push!(samegate,twoqubitgates[sameinx[i]])
    end
    return samegate
end

"""
Generate permutation tuple for each gate in H group
This will return a 2D array, each row is the permutation tuple for each gate in H group
"""
function generate_Hperm(states,adj) #arg n is the number of qubits, gate is the gate in H group
    n=size(adj,1) #number of qubits
    sets = get_bipartition_sets(adj)
    if sets === false
        error("Graph is not bipartite, cannot generate Hperm.")
    end

    set_A, set_B = sets  # two partite sets
    idx_homo_gate=[Vector{Int}() for _ in 1:6]
    total_state=2^n

    for i in 1:total_state
        for j in 1:total_state

            #k=1 Identity(no action needed)
            id_state=states[i] ⊗ states[j]
            phase=id_state.tab.phases
            idx=(bit_to_int(phase)+1)÷2
            push!(idx_homo_gate[1],idx)

            #k=2 SWAP
            swap_state=states[j] ⊗ states[i]
            phase=swap_state.tab.phases
            idx=(bit_to_int(phase)+1)÷2
            push!(idx_homo_gate[2],idx)

            for k in 3:6 #CNOT12,CNOT21,XCX12,XCX21
                gate_A=hgroup_gate[k]
                gate_B = hgroup_gate[
                    k == 3 ? 4 :
                    k == 4 ? 3 :
                    k == 5 ? 6 :
                             5
                ]
                temp_state=states[i] ⊗ states[j]

                for t in set_A
                    apply!(temp_state, [t, t+n], gate_A)
                end
                for t in set_B
                    apply!(temp_state, [t, t+n], gate_B)
                end

                canonicalize!(temp_state)
                #find the matching index in phase_perm
                phase=temp_state.tab.phases
                bits = (phase .== 0x02)   # 0x02 means '-', 0x00 means '+'
                idx = bit_to_int(bits)
                push!(idx_homo_gate[k],idx)
            end
        end
    end

    return idx_homo_gate    #permutaion index in the order of [ID,SWAP,CNOT12,CNOT21,XCX12,XCX21]
end

"""
Generate all gates for B group
There are eight gates in B group which are [S1,S2,S1+S2,CZ,CZ+S1,CZ+S2,CZ+S1+S2,ID]
And twinborn gates are [SHS1,SHS2,SHS1+SHS2,CZX,CZX+SHS1,CZX+SHS2,CZX+SHS1+SHS2,ID]
"""
function generate_Bgroup() #generate B group
    b1_inx=[20,241,620,189,688,309,88,121]
    b2_inx=[136,481,496,181,196,541,556,121]
    b_gate=[]
    for i in 1:8
        push!(b_gate,[twoqubitgates[b1_inx[i]],twoqubitgates[b2_inx[i]]])
    end
    return b_gate
end

"""
Generate permutation tuple for each gate in B group
This will return a Dict, (tail, neighbor) as key, and the permutation tuple for each gate in B group
"""
function generate_Bperm(states,adj)
    n=size(adj,1) #number of qubits
    total_state=2^n
    tail_pairs=find_tail_pairs(adj) #vector of (tail, neighbor)

    perms=Dict{Tuple{Int,Int}, Vector{Vector{Int}}}() #key is (tail, neighbor), value is the permutation tuple for each gate in B group

    for (tail,neighbor) in tail_pairs
        perms[(tail,neighbor)]=[Vector{Int}() for _ in 1:8] #initialize the permutation tuple for each gate in B group

        for g in 1:8
            for i in 1:total_state
                for j in 1:total_state
                    temp_state=states[i] ⊗ states[j]

                    apply!(temp_state, [tail, tail+n], bgroup_gate[g][2])
                    apply!(temp_state, [neighbor, neighbor+n], bgroup_gate[g][1])
                    canonicalize!(temp_state)

                    phase=temp_state.tab.phases
                    bits = (phase .== 0x02)   # 0x02 means '-', 0x00 means '+'
                    idx = bit_to_int(bits)

                    push!(perms[(tail,neighbor)][g],idx)
                end
            end
        end
    end

    return perms
end

"""
Generate permutation tuple for each gate in Pauli group
This will retrun a 2D array, each row is the permutation tuple for each gate in Pauli group
"""
function generate_Pperm(states,adj)
    n=size(adj,1) #number of qubits
    total_state=2^n
    idx_pauli_gate = [[[] for _ in 1:total_state] for _ in 1:4]

    for g in 1:4
        for i in 1:total_state
            for j in 1:n
                temp_state=copy(states[i])
                apply!(temp_state, [j], pauli_gate[g])
                canonicalize!(temp_state)
                
                for (idx, state) in enumerate(states)
                    if temp_state.tab.phases == state.tab.phases
                        push!(idx_pauli_gate[g][i], idx)
                        break
                    end
                end
            end
        end
    end

    return idx_pauli_gate
end

"""
global const variables, used for cache
"""
# get all two-qubit gates without phases
const twoqubitgates = collect(enumerate_cliffords(2))
# 6 gate in H group
const hgroup_gate = generate_Hgroup()
# 8 gate in B group
const bgroup_gate = generate_Bgroup()
# 4 gate in Pauli group
const pauli_gate = [P"X", P"Y", P"Z", P"I"]
#Dict for state cache
const State_Cache = Dict{UInt64, Vector}()
#Dict for H group permutation cache
const HPerm_Cache = Dict{UInt64, Vector}()
#Dict for B group permutation cache, outer key is the graph, inner key is the (tail, neighbor) pair
const BPerm_Cache = Dict{UInt64, Dict{Tuple{Int, Int}, Vector{Vector{Int}}}}()
#Dict for Pauli group permutation cache
const PPerm_Cache = Dict{UInt64, Vector}()
#Dict for Bipartition cache
const Bipartition_Cache = Dict{UInt64, Union{Bool, Tuple{Vector{Int},Vector{Int}}}}()
#TODO change dict key to graph type

#region Graph Function
#########################
#Graph function
#########################
"""
function return two sets for bipartite graph, it will return false if the graph is not bipartite.
"""
function bipartition_sets(adj::SimpleGraph{Int})
    n = size(adj, 1)
    g = SimpleGraph(adj)

    if !is_bipartite(g)
        return false
    end

    colors = fill(-1, n)  # -1 for no color
    queue = Int[]

    for start in 1:n
        if colors[start] == -1
            colors[start] = 0
            push!(queue, start)

            while !isempty(queue)
                u = popfirst!(queue)
                for v in neighbors(g, u)
                    if colors[v] == -1
                        colors[v] = 1 - colors[u]
                        push!(queue, v)
                    end
                end
            end
        end
    end

    set0 = findall(x -> x == 0, colors)
    set1 = findall(x -> x == 1, colors)
    return set0, set1
end

function get_bipartition_sets(adj::SimpleGraph{Int})
    key = graph_key(adj)
    if !haskey(Bipartition_Cache, key)
        Bipartition_Cache[key] = bipartition_sets(adj)
    end
    return Bipartition_Cache[key]
end

"""
function return the index of the vertex with only degree 1 and the vertex next to it.
"""
function find_tail_pairs(adj::SimpleGraph)
    tail_pairs = Tuple{Int, Int}[]

    for v in 1:nv(adj)
        if degree(adj, v) == 1
            neighbor = first(neighbors(adj, v))
            push!(tail_pairs, (v, neighbor))
        end
    end

    return tail_pairs
end

#region Main Struct
#########################
#Main Struct
#########################
"""
For n qubits graph state, given the adjacency matrix, we can trace the phases of each qubit.
If The phase is "+" then it is 0, if the phase is "-" then it is 1.
"""
abstract type GraphOp <: QuantumClifford.AbstractCliffordOperator end

struct GraphState <: QuantumClifford.AbstractStabilizer
    qubit_num::Int  #number of qubits in one graph state
    graph_num::Int    #number of graph states
    phases::BitVector
    adj::SimpleGraph{Int}
    #mer_idx::Int and the LC series should be added later
end

function GraphState(adj_matrix::Matrix{Int},graph_num::Int)
    qubit_num = size(adj_matrix, 1)
    @assert all(adj_matrix .== adj_matrix') "adjacency matrix must be square"
    @assert all(diag(adj_matrix) .== 0) "no self-loops allowed"
    phases=BitVector(falses(qubit_num*graph_num))
    adj = SimpleGraph(adj_matrix)
    #mer_idx = get_mer(adj_matrix)
    return GraphState(qubit_num, graph_num, phases, adj) #mer_idx
end

function GraphState(adj_matrix::Matrix{Int})
    return GraphState(adj_matrix, 1)
end

function GraphState(adj_matrix::Matrix{Int},m)
    return GraphState(adj_matrix, m)
end

function GraphState(state::GraphState, new_phase_vec::AbstractVector)
    expected_len = state.qubit_num * state.graph_num
    @assert length(new_phase_vec) == expected_len "Length of input phase vector does not match"

    new_phases = BitVector(new_phase_vec)
    return GraphState(
        state.qubit_num,
        state.graph_num,
        new_phases,
        copy(state.adj)
    )
end

# 允许直接用 SimpleGraph 构造
function GraphState(g::SimpleGraph, phases::AbstractVector{Bool}, m::Int)
    n = nv(g)
    @assert length(phases) == n*m "phase length $(length(phases)) must equal n*m = $(n*m)"
    return GraphState(n, m, BitVector(phases), g)
end

# 允许直接用 GraphState 的 adj 构造新 GraphState（只替换 phase）
function GraphState(st::GraphState, phases::AbstractVector{Bool}, m::Int)
    n = st.qubit_num
    @assert length(phases) == n*m "phase length $(length(phases)) must equal n*m = $(n*m)"
    return GraphState(n, m, BitVector(phases), copy(st.adj))
end

Base.copy(state::GraphState) = GraphState(state.qubit_num, state.graph_num, copy(state.phases), copy(state.adj)) #mer_idx
Base.:(==)(l::GraphState, r::GraphState) = l.phases == r.phases && l.adj == r.adj


"""
For input graph state, generate all possible states with different phases. 
(2^n states in total)
This funtion return all states in the vector form, the order is ++..++, ++..+- , ... to --..--, with binary carrying from last digit.
"""
function generate_state(state::GraphState) #generate all possible states for n qubit state
    n=state.qubit_num
    state=canonicalize!(Stabilizer(state.adj))
    states=[]
    for i in 0:2^n-1
        newstate = copy(state)
        phases(newstate) .= 2*reverse(digits(i;base=2, pad=n)) #reverse for common convention.
        push!(states, newstate)
    end
    return states   #return all states in the vector form, the order is ++..++, ++..+- , ... to --..--, with binary carrying from last digit.
end

```
get the MER idx for the graph
```
#TODO
function get_mer()
end
#SimpleGraph is mutable which cannot be used as key in Dict, so hash it
function graph_key(g::SimpleGraph)
    return hash(adjacency_matrix(g))  # or serialize(adjacency_matrix(g))
end

"""
H group
H group relate to bipartite graph, and it contains 6 gates:
[ID,SWAP,CNOT12,CNOT21,XCX12,XCX21]
Note that CNOT12 and CNOT21 comes in pair, and XCX12 and XCX21 comes in pair,
so we can only track four of them.
"""
struct Hgroup <: GraphOp
    gate_idx::Int           # gate index 1-6
    graph_idx1::Int         # the first graph index
    graph_idx2::Int         # the second graph index
    perm::Any               # the permutation of the graph under H group gate
    graph::SimpleGraph{Int} # the graph the permutation is based on #TODO this should be MER idx
end


function Hgroup(g::Int,q1::Int,q2::Int,state::GraphState)
    adj=state.adj
    key=graph_key(adj)

    if !haskey(State_Cache, key)
        State_Cache[key] = generate_state(state)
    end
    states = State_Cache[key]

    if !haskey(HPerm_Cache, key)
        HPerm_Cache[key]=generate_Hperm(states,adj)
    end
    perm = HPerm_Cache[key]

    1 <= g <= 6 || throw(ArgumentError("Invalid gate index"))
    #1 <= q1 <= N || throw(ArgumentError("Invalid qubit index"))
    #1 <= q2 <= N || throw(ArgumentError("Invalid qubit index"))
    return Hgroup(g,q1,q2,perm,state.adj)
end

"""
B group
B group relate to tails(or leafs) in the graphs, which means the vertex with only degree 1.
it contains 8 pairs of gates:
[S1,   S2,   S1+S2,     CZ,  CZ+S1,    CZ+S2,    CZ+S1+S2,      ID]
[SHS1, SHS2, SHS1+SHS2, CZX, CZX+SHS1, CZX+SHS2, CZX+SHS1+SHS2, ID]
the 1st set is applied on the vertex next to the tail,
and 2nd set is applied on the tail.
"""
struct Bgroup <: GraphOp
    gate_idx::Int           # gate index 1-8
    graph_idx1::Int         # the first graph index
    graph_idx2::Int         # the second graph index
    tail_idx::Int           # the tail index
    neighbor_idx::Int       # the vertex next to tail
    perm::Any               # the permutation of the graph under B group gate
    graph::SimpleGraph{Int} # the graph the permutation is based on #TODO this should be MER idx
end

function Bgroup(g::Int, q1::Int, q2::Int, tail::Int, state::GraphState)
    adj = state.adj
    key = graph_key(adj)

    if !haskey(State_Cache, key)
        State_Cache[key] = generate_state(state)
    end
    states = State_Cache[key]

    if !haskey(BPerm_Cache, key)
        BPerm_Cache[key] = generate_Bperm(states, adj)
    end
    perms = BPerm_Cache[key]

    degree(adj, tail) == 1 || throw(ArgumentError("tail index $tail is not a leaf"))
    neighbor = first(neighbors(adj, tail))

    1 <= g <= 8 || throw(ArgumentError("Invalid Bgroup gate index"))

    return Bgroup(g, q1, q2, tail, neighbor, perms, adj)
end

"""
Pauli group
all 4 Pauli gates can apply as they only change the phases.
1st argument, gate_idx: 1 for X, 2 for Y, 3 for Z, 4 for I
2nd argument, graph_idx: the state idx acting on
3nd argument, qubit_idx: qubit acting on 1-n
"""
struct Pgroup <: GraphOp
    gate_idx::Int           # gate index 1-4, 1 for X, 2 for Y, 3 for Z, 4 for I
    graph_idx::Int          # the graph index
    qubit_idx::Int          # the qubit index
    perm::Any               # the permutation of the graph under P group gate
    graph::SimpleGraph{Int} # the graph the permutation is based on #TODO this should be MER idx
end

function Pgroup(g::Int, state_idx::Int, qubit_idx::Int, state::GraphState)
    adj = state.adj
    key = graph_key(adj)

    if !haskey(State_Cache, key)
        State_Cache[key] = generate_state(state)
    end
    states = State_Cache[key]

    if !haskey(PPerm_Cache, key)
        PPerm_Cache[key] = generate_Pperm(states, adj)
    end
    perm = PPerm_Cache[key]

    1 <= g <= 4 || throw(ArgumentError("Invalid gate index"))
    1 <= qubit_idx <= state.qubit_num || throw(ArgumentError("Invalid qubit index"))

    return Pgroup(g, state_idx, qubit_idx, perm, adj)
end

#region Apply Function
#########################
#Apply function #TODO need to be non allocating(bigest issue for performance)
#########################
function QuantumClifford.apply!(s::GraphState, op::Hgroup)
    n=s.qubit_num
    g1=op.graph_idx1
    g2=op.graph_idx2

    #phase index ranges
    r1 = ((g1 - 1) * n + 1):(g1 * n)
    r2 = ((g2 - 1) * n + 1):(g2 * n)
    combined_bits = vcat(s.phases[r1], s.phases[r2])    
    phase_idx = bit_to_int(combined_bits)

    #permutaion
    new_state_idx=op.perm[op.gate_idx][phase_idx]
    new_phases = int_to_bit(new_state_idx, 2n)
    s.phases[r1] .= new_phases[1:n]
    s.phases[r2] .= new_phases[n+1:2n]
    return s
end

function QuantumClifford.apply!(s::GraphState, op::Bgroup)
    n = s.qubit_num
    g1 = op.graph_idx1
    g2 = op.graph_idx2

    # Phase index ranges
    r1 = ((g1 - 1) * n + 1):(g1 * n)
    r2 = ((g2 - 1) * n + 1):(g2 * n)
    combined_bits = vcat(s.phases[r1], s.phases[r2])
    phase_idx = bit_to_int(combined_bits)

    # Permutation
    perm_dict=op.perm
    gate_perm=perm_dict[(op.tail_idx,op.neighbor_idx)]
    new_state_idx=gate_perm[op.gate_idx][phase_idx]
    new_phases = int_to_bit(new_state_idx, 2n)
    s.phases[r1] .= new_phases[1:n]
    s.phases[r2] .= new_phases[n+1:2n]
    return s
end

function QuantumClifford.apply!(s::GraphState, op::Pgroup)
    n = s.qubit_num
    g = op.graph_idx
    q = op.qubit_idx

    # Phase index ranges
    r = ((g - 1) * n + 1):(g * n)
    phase_idx = bit_to_int(s.phases[r])

    # Permutation
    new_state_idx = op.perm[op.gate_idx][phase_idx][q]
    new_phases = int_to_bit(new_state_idx, n)
    s.phases[r] .= new_phases[1:n]
    return s
end

function Base.:(*)(op::GraphOp, s::GraphState; phases::Bool=true)
    s = copy(s)
    apply!(s,op)
end

function tensor(s1::GraphState, s2::GraphState)
    if s1.qubit_num != s2.qubit_num
        throw(ArgumentError("Qubit number must match for tensor"))
    end

    #this should be modified later, graphs in the same LC orbit can tensor.
    if s1.adj != s2.adj
        throw(ArgumentError("Graph structure must be identical for tensor"))
    end
    
    q = s1.qubit_num
    n1 = s1.graph_num
    n2 = s2.graph_num

    new_phases = vcat(s1.phases, s2.phases)
    return GraphState(q, n1 + n2, new_phases, s1.adj)
end

#region Measurement
#########################
#Measurement
#########################
"""
measurement for bipartite graph should be measure in X basis(1) for one set and Z(3) for another set.

"""
struct GraphMeasure <: QuantumClifford.AbstractMeasurement
    n::Int
    basis_idx::Int
    graph_index::Int
    function GraphMeasure(n,b,si)
        #n as number of qubits, b as basis index, si as state index
        1 <=b <=3 || throw(ArgumentError("Invalid basis index"))
        return new(n,b,si)
    end
end

"""
define measure! opeartion for graph state

"""
#TODO add non-bipartite measurement later
function measure!(s::GraphState,op::GraphMeasure)
    n=s.qubit_num
    start_idx=(op.graph_index-1)*n+1
    end_idx=op.graph_index*n
    r=start_idx:end_idx

    sets = get_bipartition_sets(s.adj)
    if sets === false
        #TODO non-bipartite measurement
    end

    setA,setB=sets
    
    if op.basis_idx==3 #Z basis
        measure_set=setA
    elseif op.basis_idx==1 #X basis
        measure_set=setB
    else
        throw(ArgumentError("Invalid basis index for bipartite graph measurement"))
    end

    success = all(!s.phases[start_idx + (i - 1)] for i in measure_set)


    #reset
    s.phases[r] .= 0  

    return s, success
end

#region Full Graph Gate
##########################
#Full Graph Preserving Gate
##########################
"""
Most general representation of a Graph Preserving gate on n qubits two graph states
The general gate consists of:
    adjacency matrix of the graph state,
    one H group gate, depends on the bipartitness,
    a series of F group gates, depends on number of tails in the graph,
    a series of Pauli group gates, the length should be equal to n,
    two graph state idx, default as 1,2, could be different if in larger system with mulitiple copies.
"""

struct GraphGate <: GraphOp
    H::Int                                  # H group gate index
    B::Dict{Tuple{Int,Int},Int}             # (tail, neighbor) => Bgroup gate index
    Paulis::Dict{Int,Int}                   # qubit idx => Pauli gate index
    graph_idx1::Int
    graph_idx2::Int
    adj::SimpleGraph{Int}

    function GraphGate(H::Int, B::Dict{Tuple{Int,Int},Int}, P::Dict{Int,Int}, g1::Int, g2::Int, adj::SimpleGraph{Int})
        validate_graph_gate(H, B, P, adj)
        return new(H, B, P, g1, g2, adj)
    end
end

#This function arg contain Dict which is not common in user interface, so it is not exported. 
#It's only used for internal construction.
function GraphGate(H::Int, B::Dict, P::Dict, g1::Int, g2::Int, adj::SimpleGraph{Int})
    return GraphGate(H, Dict{Tuple{Int,Int},Int}(B), Dict{Int,Int}(P), g1, g2, adj)
end

function validate_graph_gate(H::Int, B::Dict{Tuple{Int,Int},Int}, P::Dict{Int,Int}, adj::SimpleGraph{Int})
    1 <= H <= 6 || throw(ArgumentError("Invalid H group gate index"))
    for (tail, neighbor) in keys(B)
        degree(adj, tail) == 1 || throw(ArgumentError("Tail $tail is not a leaf"))
        has_edge(adj, tail, neighbor) || throw(ArgumentError("Neighbor $neighbor is not connected to tail $tail"))
        degree(adj, neighbor) >= 1 || throw(ArgumentError("Neighbor $neighbor is not connected"))
        1 <= B[(tail, neighbor)] <= 8 || throw(ArgumentError("Invalid B group gate index for tail $tail"))
    end
    for qubit_idx in keys(P)
        1 <= qubit_idx <= size(adj, 1) || throw(ArgumentError("Invalid qubit index $qubit_idx"))
        1 <= P[qubit_idx] <= 4 || throw(ArgumentError("Invalid Pauli gate index for qubit $qubit_idx"))
    end
end

function QuantumClifford.apply!(s::GraphState, g::GraphGate)
    # Apply H group gate
    h_op = Hgroup(g.H, g.graph_idx1, g.graph_idx2, s)
    apply!(s, h_op)

    # Apply B group gates
    for (tail, neighbor) in keys(g.B)
        b_op = Bgroup(g.B[(tail, neighbor)], g.graph_idx1, g.graph_idx2, tail, s)
        apply!(s, b_op)
    end

    # Apply Pauli group gates
    for (qubit_idx, gate_idx) in g.Paulis
        p_op = Pgroup(gate_idx, g.graph_idx1, qubit_idx, s)
        apply!(s, p_op)
    end

    return s
end


#region Good Operations
##########################
#Typically good operations
##########################
"""
CNOT as a good opeartion.
"""
struct CNOT <: GraphOp
    graph_idx1::Int
    graph_idx2::Int
end

function QuantumClifford.apply!(s::GraphState, op::CNOT)
    apply!(s, Hgroup(3, op.graph_idx1, op.graph_idx2, s))
    return s
end

"""
CZ & CZX as a good opeartion.
"""
#note CZ and CZX are coming in pair, so we can only track one of them.
struct CZ <: GraphOp
    graph_idx1::Int
    graph_idx2::Int
    tail::Int
end

function QuantumClifford.apply!(s::GraphState, op::CZ)
    apply!(s, Bgroup(4, op.graph_idx1, op.graph_idx2, op.tail, s))
    return s
end

"""
S gate and SHS gate as a good opeartion.
"""
struct Phase <: GraphOp
    graph_idx1::Int
    graph_idx2::Int
    tail::Int
end

function QuantumClifford.apply!(s::GraphState, op::Phase)
    apply!(s, Bgroup(1, op.graph_idx1, op.graph_idx2, op.tail, s))
    return s
end

#region Noisy
############
#Consider depolarization noise
############

"""
Pauli noise with probability px, py, pz
"""
struct PauliNoiseOp <: GraphOp
    qubit_num::Int
    graph_idx::Int
    px::Float64
    py::Float64
    pz::Float64
end

function QuantumClifford.apply!(s::GraphState, op::PauliNoiseOp)
    n = op.qubit_num
    i = op.graph_idx

    for q in 1:n
        r = rand()
        if r < op.px
            apply!(s, Pgroup(1, i, q, s))
        elseif r < op.px + op.py
            apply!(s, Pgroup(2, i, q, s))
        elseif r < op.px + op.py + op.pz
            apply!(s, Pgroup(3, i, q, s))
        end
    end
    return s
end

function QuantumClifford.apply!(s::GraphState, affected::Tuple, p::Float64)
    graph_idxs, pair_idxs = affected
    g1, g2 = graph_idxs

    for q in pair_idxs
        if rand() < p
            apply_pair_noise!(s, g1, g2, q)
        end
    end

    return s
end

function apply_pair_noise!(s::GraphState, g1::Int, g2::Int, q::Int)
    # Apply noise to both graph states at the same qubit index
    e1=rand(1:4)
    e2=rand(1:4)
    while e1 == 4 && e2 == 4 # ensure at least one of them is not identity
        e1 = rand(1:4)
        e2 = rand(1:4)
    end
    apply!(s, Pgroup(e1, g1, q, s))  # X noise on graph 1
    apply!(s, Pgroup(e2, g2, q, s))  # X noise on graph 2
end

function QuantumClifford.apply!(s::GraphState, g::QuantumClifford.NoisyGate)
    gate = g.gate
    noise = g.noise

    apply!(s, gate)

    affected = affected_idx(gate)

    p=noise.px+noise.py+noise.pz

    apply!(s,affected,p)
  
    return s
end

affected_idx(op::Hgroup) = ((op.graph_idx1, op.graph_idx2), 1:nv(op.graph))
affected_idx(op::Bgroup) = ((op.graph_idx1, op.graph_idx2), (op.tail_idx, op.neighbor_idx))



function QuantumClifford.applynoise!(s::GraphState, noise::QuantumClifford.PauliNoise, graph_idx, qubit_idx)
    n = s.qubit_num

    for i in graph_idx
        for q in qubit_idx
            r = rand()
            if r < noise.px
                apply!(s, Pgroup(1, i, q, s))
            elseif r < noise.px + noise.py
                apply!(s, Pgroup(2, i, q, s))
            elseif r < noise.px + noise.py + noise.pz
                apply!(s, Pgroup(3, i, q, s))
            end
        end
    end
    return s
end

function QuantumClifford.applynoise!(s::GraphState, noise::QuantumClifford.UnbiasedUncorrelatedNoise, graph_idx, qubit_idx)
    p = noise.p
    px = py = pz = p / 3
    return QuantumClifford.applynoise!(s, QuantumClifford.PauliNoise(px, py, pz), graph_idx, qubit_idx)
end

"""
Noisy measurement and Pauli noise after the reset
"""
struct NoisyGraphMeasureNoisyReset
    m::GraphMeasure      # 要测量的指令（含 n, basis_idx, graph_index）
    p::Float64           # 测量错误概率（η）
    f_in::Float64        # 成功后注入的新拷贝的输入保真度
end
NoisyGraphMeasureNoisyReset(m, p) = NoisyGraphMeasureNoisyReset(m, p, 1.0)


function QuantumClifford.apply!(s::GraphState, op::NoisyGraphMeasureNoisyReset)
    state, success = measure!(s, op.m)

    if rand() > op.p
        success = !success
    end

    return state, success
end

function QuantumClifford.applywstatus!(s::GraphState, op::NoisyGraphMeasureNoisyReset)
    state, success = apply!(s, op)
    q   = state.qubit_num
    idx = op.m.graph_index

    if success
        # 注入一份带输入保真度 f_in 的单份图态：以概率 f_in 置为全 0，相反则为“非全 0”的随机相位
        start = (idx - 1) * q + 1
        stop  = idx * q

        if rand() < op.f_in
            state.phases[start:stop] .= false
        else
            while true
                bits = rand(Bool, q)
                if any(bits)
                    state.phases[start:stop] .= bits
                    break
                end
            end
        end

        return state, continue_stat
    else
        return state, failure_stat
    end
end


#region Random
##########################
#Random
##########################
"""
Generate random graph states.
Either two input as (n,m) generate a random graph state with n qubits and m copies each with independent random phases.
Or input an adjacency matrix and m copies, generate a random graph state with the given adjacency matrix and m copies  each with independent random phases.
"""
function Random.rand(::Type{GraphState}, n::Int, m::Int)
    mat = zeros(Int, n, n)
    for i in 1:n, j in i+1:n
        mat[i, j] = mat[j, i] = rand(Bool)
    end

    st=GraphState(mat, m)
    phases = BitVector(rand(Bool, n * m))  
    return GraphState(st, phases)
end

function Random.rand(::Type{GraphState}, adj::Matrix{Int}, m::Int)
    st=GraphState(adj, m)
    n=st.qubit_num
    phases = BitVector(rand(Bool, n * m)) 
    return GraphState(st, phases)
end

"""
Generate random GraphState with a given graph structure `g` (SimpleGraph) and fidelity `p`.
Each copy has probability `p` to be the target (all-zeros phase), otherwise a random nonzero phase.
"""
function Random.rand(::Type{GraphState}, g::SimpleGraph, m::Int, p::Float64)
    n = nv(g)
    phases = BitVector()
    sizehint!(phases, n*m)

    @inbounds for _ in 1:m
        if rand() < p
            append!(phases, falses(n))
        else
            while true
                bits = rand(Bool, n)
                if any(bits)
                    append!(phases, bits)
                    break
                end
            end
        end
    end

    return GraphState(g, phases, m)
end

"""
Generate random GraphState using an existing template `st::GraphState` (keeping its topology).
The new state reuses `st.adj` and `st.graph_num`, but regenerates random phases according to fidelity `p`.
"""
function Random.rand(::Type{GraphState}, st::GraphState, m::Int, p::Float64)
    n = st.qubit_num
    phases = BitVector()
    sizehint!(phases, n*m)

    @inbounds for _ in 1:m
        if rand() < p
            append!(phases, falses(n))
        else
            while true
                bits = rand(Bool, n)
                if any(bits)
                    append!(phases, bits)
                    break
                end
            end
        end
    end

    return GraphState(st.adj, phases, m)
end

"""
Random GraphGate
Generate a random GraphGate for a given GraphState.
"""
function Random.rand(::Type{GraphGate}, state::GraphState)
    n = state.qubit_num
    g1 = rand(1:state.graph_num)
    g2 = rand(1:state.graph_num)
    while g1 == g2
        g2 = rand(1:state.graph_num)
    end

    # Hgroup
    h = rand(1:6)

    # Bgroup (on all tail-neighbor)
    b = Dict{Tuple{Int, Int}, Int}()
    for pair in find_tail_pairs(state.adj)
        b[pair] = rand(1:8)
    end

    # Pauli group
    p = Dict{Int, Int}()
    for i in 1:n
        p[i] = rand(1:4)
    end

    return GraphGate(h, b, p, g1, g2, state.adj)
end

"""
Random CNOT gate on graph state i and j
"""
function Random.rand(::Type{CNOT}, state::GraphState)
    i = rand(1:state.graph_num)
    j = rand(1:state.graph_num)
    while i == j
        j = rand(1:state.graph_num)
    end
    return CNOT(i, j)
end

"""
Random CZ & CZX gate on graph state i and j
"""
function Random.rand(::Type{CZ}, state::GraphState)
    tails = find_tail_pairs(state.adj)
    (isempty(tails)) && error("No tails found in graph")
    (tail, _) = rand(tails)
    i = rand(1:state.graph_num)
    j = rand(1:state.graph_num)
    while i == j
        j = rand(1:state.graph_num)
    end
    return CZ(i, j, tail)
end

"""
Random S & SHS gate on graph state i and j
"""
function Random.rand(::Type{Phase}, state::GraphState)
    tails = find_tail_pairs(state.adj)
    (isempty(tails)) && error("No tails found in graph")
    (tail, _) = rand(tails)
    i = rand(1:state.graph_num)
    j = rand(1:state.graph_num)
    while i == j
        j = rand(1:state.graph_num)
    end
    return Phase(i, j, tail)
end

"""
Random measurement
"""
#TODO add random measurement function

#region to QC

#################################
#Convension from ghz preserving to QC
#################################

function toQCcircuit(g::Hgroup)
    n = nv(g.graph)
    sets = get_bipartition_sets(g.graph)
    if sets === false
        error("Graph is not bipartite, cannot convert Hgroup to QC circuit.")
    end

    set_A, _ = sets
    paired_idx = Dict(3 => 4, 4 => 3, 5 => 6, 6 => 5)
    ops = Vector{QuantumClifford.SparseGate}(undef, n)

    for i in 1:n
        gate_idx = if g.gate_idx <= 2 || i in set_A
            g.gate_idx
        else
            paired_idx[g.gate_idx]
        end

        q1 = (g.graph_idx1 - 1) * n + i
        q2 = (g.graph_idx2 - 1) * n + i
        ops[i] = QuantumClifford.SparseGate(hgroup_gate[gate_idx], (q1, q2))
    end
    return ops
end

function toQCcircuit(g::Bgroup)
    gate_pair = bgroup_gate[g.gate_idx]
    n = nv(g.graph)

    t = g.tail_idx
    v = g.neighbor_idx

    q1t = (g.graph_idx1 - 1) * n + t
    q2t = (g.graph_idx2 - 1) * n + t

    q1v = (g.graph_idx1 - 1) * n + v
    q2v = (g.graph_idx2 - 1) * n + v

    return [
        QuantumClifford.SparseGate(gate_pair[1], (q1v, q2v)),
        QuantumClifford.SparseGate(gate_pair[2], (q1t, q2t))
    ]
end

function toQCcircuit(g::Pgroup)
    n = nv(g.graph)
    q = (g.graph_idx - 1) * n + g.qubit_idx

    return if g.gate_idx == 1
        sX(q)
    elseif g.gate_idx == 2
        sY(q)
    elseif g.gate_idx == 3
        sZ(q)
    else
        sId1(q)
    end
end

function toQCcircuit(g::GraphGate)
    ops = QuantumClifford.AbstractCliffordOperator[]
    n = nv(g.adj)
    graph_num = max(g.graph_idx1, g.graph_idx2)
    template = GraphState(g.adj, falses(n * graph_num), graph_num)

    # H group
    append!(ops, toQCcircuit(Hgroup(g.H, g.graph_idx1, g.graph_idx2, template)))

    # B group
    for ((tail, neighbor), idx) in g.B
        append!(ops, toQCcircuit(Bgroup(idx, g.graph_idx1, g.graph_idx2, tail, template)))
    end

    # Pauli group
    for (q, pidx) in g.Paulis
        push!(ops, toQCcircuit(Pgroup(pidx, g.graph_idx1, q, template)))
    end

    return ops
end


#TODO add measurement toQC
#measurement should be Z for one set and X for another set for two coloablr graph.
#for non-bipartite graph, measurement should depends on min k colorable, 


function QuantumClifford.Stabilizer(s::GraphState)
    n = s.qubit_num
    g = SimpleGraph(n * s.graph_num)

    for graph_idx in 1:s.graph_num
        offset = (graph_idx - 1) * n
        for edge in edges(s.adj)
            add_edge!(g, offset + src(edge), offset + dst(edge))
        end
    end

    state = canonicalize!(QuantumClifford.Stabilizer(g))
    phases(state) .= ifelse.(s.phases, 0x02, 0x00)
    return state
end

##



"""
input adj Matrix, get MER and LC series
"""

end # module GraphPreserving
