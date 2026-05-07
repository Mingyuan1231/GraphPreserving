using Test
using Graphs
using QuantumClifford
using Random
using GraphPreserving

function edge_adj()
    return [
        0 1
        1 0
    ]
end

function path3_adj()
    return [
        0 1 0
        1 0 1
        0 1 0
    ]
end

function path4_adj()
    return [
        0 1 0 0
        1 0 1 0
        0 1 0 1
        0 0 1 0
    ]
end

function cycle4_adj()
    return [
        0 1 0 1
        1 0 1 0
        0 1 0 1
        1 0 1 0
    ]
end

function triangle_graph()
    g = SimpleGraph(3)
    add_edge!(g, 1, 2)
    add_edge!(g, 2, 3)
    add_edge!(g, 1, 3)
    return g
end

function all_bits(n)
    return [int_to_bit(idx, n) for idx in 1:(2^n)]
end

function qc_phase_bits(stabilizer)
    canonicalize!(stabilizer)
    return Bool.(phases(stabilizer) .== 0x02)
end

function apply_qc!(stabilizer, ops)
    if ops isa AbstractVector
        for op in ops
            apply!(stabilizer, op)
        end
    else
        apply!(stabilizer, ops)
    end
    return canonicalize!(stabilizer)
end

function graph_apply_result(state, op)
    out = copy(state)
    apply!(out, op)
    return collect(out.phases)
end

function qc_apply_result(state, op)
    stabilizer = Stabilizer(state)
    apply_qc!(stabilizer, toQCcircuit(op))
    return collect(qc_phase_bits(stabilizer))
end

function expected_after_sequential(state, ops)
    out = copy(state)
    for op in ops
        apply!(out, op)
    end
    return collect(out.phases)
end

@testset "Bit index conversion" begin
    for n in 0:8
        @test length(int_to_bit(1, n)) == n
        for idx in 1:(2^n)
            bits = int_to_bit(idx, n)
            @test length(bits) == n
            @test bit_to_int(bits) == idx
        end
    end

    @test bit_to_int(Bool[false, false]) == 1
    @test bit_to_int(Bool[false, true]) == 2
    @test bit_to_int(Bool[true, false]) == 3
    @test bit_to_int(Bool[true, true]) == 4
    @test int_to_bit(6, 3) == Bool[true, false, true]
end

@testset "Graph helper functions and caches" begin
    empty!(GraphPreserving.Bipartition_Cache)

    edge_state = GraphState(edge_adj())
    path_state = GraphState(path3_adj())
    cycle_state = GraphState(cycle4_adj())
    triangle = triangle_graph()

    @test bipartition_sets(edge_state.adj) == ([1], [2])
    @test bipartition_sets(path_state.adj) == ([1, 3], [2])
    @test bipartition_sets(cycle_state.adj) == ([1, 3], [2, 4])
    @test bipartition_sets(triangle) === false

    path_key = graph_key(path_state.adj)
    @test !haskey(GraphPreserving.Bipartition_Cache, path_key)
    @test get_bipartition_sets(path_state.adj) == ([1, 3], [2])
    @test haskey(GraphPreserving.Bipartition_Cache, path_key)
    @test graph_key(path_state.adj) == graph_key(copy(path_state.adj))

    @test find_tail_pairs(edge_state.adj) == [(1, 2), (2, 1)]
    @test find_tail_pairs(path_state.adj) == [(1, 2), (3, 2)]
    @test find_tail_pairs(cycle_state.adj) == Tuple{Int,Int}[]
end

@testset "GraphState constructors, copy, equality, and tensor" begin
    state = GraphState(path3_adj(), 2)

    @test state.qubit_num == 3
    @test state.graph_num == 2
    @test collect(state.phases) == falses(6)
    @test nv(state.adj) == 3
    @test ne(state.adj) == 2

    from_phases = GraphState(state, Bool[true, false, true, false, true, false])
    @test from_phases.qubit_num == 3
    @test from_phases.graph_num == 2
    @test collect(from_phases.phases) == Bool[true, false, true, false, true, false]
    @test from_phases.adj == state.adj

    direct_graph = GraphState(state.adj, Bool[false, true, false], 1)
    @test direct_graph.qubit_num == 3
    @test direct_graph.graph_num == 1
    @test collect(direct_graph.phases) == Bool[false, true, false]

    retagged = GraphState(state, Bool[true, true, false], 1)
    @test retagged.qubit_num == 3
    @test retagged.graph_num == 1
    @test collect(retagged.phases) == Bool[true, true, false]

    copied = copy(state)
    @test copied == state
    copied.phases[1] = true
    @test copied != state
    @test state.phases[1] == false

    @test_throws AssertionError GraphState([0 1; 0 0])
    @test_throws AssertionError GraphState([1 0; 0 0])
    @test_throws DimensionMismatch GraphState([0 1 0; 1 0 1])
    @test_throws AssertionError GraphState(state, Bool[true])
    @test_throws AssertionError GraphState(state.adj, Bool[true], 1)

    left = GraphState(GraphState(path3_adj()), Bool[true, false, true])
    right = GraphState(GraphState(path3_adj()), Bool[false, true, false])
    combined = GraphPreserving.tensor(left, right)

    @test combined.qubit_num == 3
    @test combined.graph_num == 2
    @test collect(combined.phases) == Bool[true, false, true, false, true, false]
    @test combined.adj == left.adj

    @test_throws ArgumentError GraphPreserving.tensor(GraphState(edge_adj()), GraphState(path3_adj()))
    @test_throws ArgumentError GraphPreserving.tensor(GraphState(path3_adj()), GraphState(path4_adj()))
end

@testset "State and permutation generation" begin
    base = GraphState(edge_adj(), 1)
    states = generate_state(base)

    @test length(states) == 4
    @test [collect(phases(st)) for st in states] == [
        UInt8[0x00, 0x00],
        UInt8[0x00, 0x02],
        UInt8[0x02, 0x00],
        UInt8[0x02, 0x02],
    ]

    @test length(generate_Hgroup()) == 6
    @test length(generate_Bgroup()) == 8
    @test all(length(pair) == 2 for pair in generate_Bgroup())

    h_perms = generate_Hperm(states, base.adj)
    @test length(h_perms) == 6
    @test all(length(perm) == 16 for perm in h_perms)
    @test all(sort(perm) == collect(1:16) for perm in h_perms)

    b_perms = generate_Bperm(states, base.adj)
    @test sort(collect(keys(b_perms))) == [(1, 2), (2, 1)]
    @test all(length(gate_perms) == 8 for gate_perms in values(b_perms))
    @test all(all(length(perm) == 16 for perm in gate_perms) for gate_perms in values(b_perms))
    @test all(all(sort(perm) == collect(1:16) for perm in gate_perms) for gate_perms in values(b_perms))

    p_perms = generate_Pperm(states, base.adj)
    @test length(p_perms) == 4
    @test all(length(gate_perm) == 4 for gate_perm in p_perms)
    @test all(all(length(qubit_perm) == 2 for qubit_perm in gate_perm) for gate_perm in p_perms)
    @test all(all(all(1 <= idx <= 4 for idx in qubit_perm) for qubit_perm in gate_perm) for gate_perm in p_perms)

    @test_throws ErrorException generate_Hperm(states, triangle_graph())
end

@testset "Hgroup exhaustive small-graph behavior" begin
    edge_base = GraphState(edge_adj(), 2)
    path_base = GraphState(path3_adj(), 2)

    for gate_idx in 1:6, bits in all_bits(4)
        state = GraphState(edge_base, bits)
        op = Hgroup(gate_idx, 1, 2, state)
        @test graph_apply_result(state, op) == qc_apply_result(state, op)
    end

    for gate_idx in 1:6, bits in all_bits(6)
        state = GraphState(path_base, bits)
        op = Hgroup(gate_idx, 1, 2, state)
        @test graph_apply_result(state, op) == qc_apply_result(state, op)
    end

    @test_throws ArgumentError Hgroup(0, 1, 2, edge_base)
    @test_throws ArgumentError Hgroup(7, 1, 2, edge_base)
    @test_throws ErrorException Hgroup(1, 1, 2, GraphState(triangle_graph(), falses(6), 2))

    initial = GraphState(edge_base, Bool[true, false, false, true])
    out = Hgroup(1, 1, 2, edge_base) * initial
    @test collect(out.phases) == collect(initial.phases)
    @test out !== initial
end

@testset "Bgroup exhaustive small-graph behavior" begin
    edge_base = GraphState(edge_adj(), 2)
    path_base = GraphState(path3_adj(), 2)

    for tail in (1, 2), gate_idx in 1:8, bits in all_bits(4)
        state = GraphState(edge_base, bits)
        op = Bgroup(gate_idx, 1, 2, tail, state)
        @test graph_apply_result(state, op) == qc_apply_result(state, op)
    end

    for tail in (1, 3), gate_idx in 1:8, bits in all_bits(6)
        state = GraphState(path_base, bits)
        op = Bgroup(gate_idx, 1, 2, tail, state)
        @test graph_apply_result(state, op) == qc_apply_result(state, op)
    end

    @test_throws ArgumentError Bgroup(0, 1, 2, 1, edge_base)
    @test_throws ArgumentError Bgroup(9, 1, 2, 1, edge_base)
    @test_throws ArgumentError Bgroup(1, 1, 2, 2, path_base)
end

@testset "Pgroup exhaustive small-graph behavior" begin
    edge_single = GraphState(edge_adj(), 1)
    path_single = GraphState(path3_adj(), 1)

    for gate_idx in 1:4, qubit_idx in 1:2, bits in all_bits(2)
        state = GraphState(edge_single, bits)
        op = Pgroup(gate_idx, 1, qubit_idx, state)
        @test graph_apply_result(state, op) == qc_apply_result(state, op)
    end

    for gate_idx in 1:4, qubit_idx in 1:3, bits in all_bits(3)
        state = GraphState(path_single, bits)
        op = Pgroup(gate_idx, 1, qubit_idx, state)
        @test graph_apply_result(state, op) == qc_apply_result(state, op)
    end

    @test_throws ArgumentError Pgroup(0, 1, 1, edge_single)
    @test_throws ArgumentError Pgroup(5, 1, 1, edge_single)
    @test_throws ArgumentError Pgroup(1, 1, 0, edge_single)
    @test_throws ArgumentError Pgroup(1, 1, 3, edge_single)
end

@testset "GraphGate and named graph operations" begin
    base = GraphState(path3_adj(), 3)
    initial = Bool[
        true, false, true,
        false, true, false,
        true, true, false,
    ]
    state = GraphState(base, initial)

    graph_gate = GraphGate(
        3,
        Dict((1, 2) => 4, (3, 2) => 1),
        Dict(1 => 2, 2 => 3, 3 => 4),
        1,
        2,
        state.adj,
    )

    sequential = [
        Hgroup(3, 1, 2, state),
        Bgroup(4, 1, 2, 1, state),
        Bgroup(1, 1, 2, 3, state),
        Pgroup(2, 1, 1, state),
        Pgroup(3, 1, 2, state),
        Pgroup(4, 1, 3, state),
    ]

    applied = copy(state)
    apply!(applied, graph_gate)
    @test collect(applied.phases) == expected_after_sequential(state, sequential)

    stabilizer = Stabilizer(state)
    apply_qc!(stabilizer, toQCcircuit(graph_gate))
    @test collect(applied.phases) == collect(qc_phase_bits(stabilizer))

    cnot_state = GraphState(base, initial)
    apply!(cnot_state, CNOT(1, 2))
    @test collect(cnot_state.phases) == graph_apply_result(GraphState(base, initial), Hgroup(3, 1, 2, base))

    cz_state = GraphState(base, initial)
    apply!(cz_state, CZ(1, 2, 1))
    @test collect(cz_state.phases) == graph_apply_result(GraphState(base, initial), Bgroup(4, 1, 2, 1, base))

    phase_state = GraphState(base, initial)
    apply!(phase_state, Phase(1, 2, 1))
    @test collect(phase_state.phases) == graph_apply_result(GraphState(base, initial), Bgroup(1, 1, 2, 1, base))

    @test affected_idx(Hgroup(1, 1, 2, base)) == ((1, 2), 1:3)
    @test affected_idx(Bgroup(8, 1, 2, 1, base)) == ((1, 2), (1, 2))

    @test_throws ArgumentError GraphGate(0, Dict{Tuple{Int,Int},Int}(), Dict{Int,Int}(), 1, 2, base.adj)
    @test_throws ArgumentError GraphGate(7, Dict{Tuple{Int,Int},Int}(), Dict{Int,Int}(), 1, 2, base.adj)
    @test_throws ArgumentError GraphGate(1, Dict((2, 1) => 1), Dict{Int,Int}(), 1, 2, base.adj)
    @test_throws ArgumentError GraphGate(1, Dict{Tuple{Int,Int},Int}(), Dict(0 => 1), 1, 2, base.adj)
    @test_throws ArgumentError GraphGate(1, Dict{Tuple{Int,Int},Int}(), Dict(1 => 5), 1, 2, base.adj)
end

@testset "Measurement and noisy measurement" begin
    base = GraphState(path3_adj(), 2)
    state = GraphState(base, Bool[false, true, false, true, false, true])

    @test GraphMeasure(3, 1, 1).basis_idx == 1
    @test GraphMeasure(3, 2, 1).basis_idx == 2
    @test GraphMeasure(3, 3, 1).basis_idx == 3
    @test_throws ArgumentError GraphMeasure(3, 0, 1)
    @test_throws ArgumentError GraphMeasure(3, 4, 1)

    z_state, z_success = measure!(copy(state), GraphMeasure(3, 3, 1))
    @test z_success == true
    @test collect(z_state.phases) == Bool[false, false, false, true, false, true]

    x_state, x_success = measure!(copy(state), GraphMeasure(3, 1, 1))
    @test x_success == false
    @test collect(x_state.phases) == Bool[false, false, false, true, false, true]

    @test_throws ArgumentError measure!(copy(state), GraphMeasure(3, 2, 1))

    noisy_no_flip = NoisyGraphMeasureNoisyReset(GraphMeasure(3, 3, 1), 1.0)
    _, success_no_flip = apply!(copy(state), noisy_no_flip)
    @test success_no_flip == true

    noisy_flip = NoisyGraphMeasureNoisyReset(GraphMeasure(3, 3, 1), 0.0)
    _, success_flip = apply!(copy(state), noisy_flip)
    @test success_flip == false

    reset_state = GraphState(base, Bool[false, false, false, true, true, true])
    reset_out, reset_status = applywstatus!(
        reset_state,
        NoisyGraphMeasureNoisyReset(GraphMeasure(3, 3, 1), 1.0, 1.0),
    )
    @test reset_status == continue_stat
    @test collect(reset_out.phases[1:3]) == Bool[false, false, false]

    failure_state = GraphState(base, Bool[true, false, false, false, false, false])
    _, failure_status = applywstatus!(
        failure_state,
        NoisyGraphMeasureNoisyReset(GraphMeasure(3, 3, 1), 1.0, 1.0),
    )
    @test failure_status == failure_stat
end

@testset "Noise operations" begin
    base = GraphState(edge_adj(), 2)
    initial = Bool[true, false, false, true]

    no_noise = GraphState(base, initial)
    apply!(no_noise, PauliNoiseOp(2, 1, 0.0, 0.0, 0.0))
    @test collect(no_noise.phases) == initial

    all_x_noise = GraphState(base, initial)
    apply!(all_x_noise, PauliNoiseOp(2, 1, 1.0, 0.0, 0.0))
    @test collect(all_x_noise.phases) == expected_after_sequential(
        GraphState(base, initial),
        [Pgroup(1, 1, 1, base), Pgroup(1, 1, 2, base)],
    )

    applynoise_none = GraphState(base, initial)
    applynoise!(applynoise_none, PauliNoise(0.0, 0.0, 0.0), 1:2, 1:2)
    @test collect(applynoise_none.phases) == initial

    applynoise_x = GraphState(base, initial)
    applynoise!(applynoise_x, PauliNoise(1.0, 0.0, 0.0), 1:2, 1:2)
    @test collect(applynoise_x.phases) == expected_after_sequential(
        GraphState(base, initial),
        [
            Pgroup(1, 1, 1, base),
            Pgroup(1, 1, 2, base),
            Pgroup(1, 2, 1, base),
            Pgroup(1, 2, 2, base),
        ],
    )

    unbiased_none = GraphState(base, initial)
    applynoise!(unbiased_none, UnbiasedUncorrelatedNoise(0.0), 1:2, 1:2)
    @test collect(unbiased_none.phases) == initial

    noisy_gate_state = GraphState(base, initial)
    apply!(noisy_gate_state, NoisyGate(Hgroup(1, 1, 2, base), PauliNoise(0.0, 0.0, 0.0)))
    @test collect(noisy_gate_state.phases) == initial
end

@testset "Random constructors and random graph operations" begin
    Random.seed!(1234)

    random_shape = rand(GraphState, 4, 3)
    @test random_shape.qubit_num == 4
    @test random_shape.graph_num == 3
    @test length(random_shape.phases) == 12
    @test nv(random_shape.adj) == 4

    random_on_adj = rand(GraphState, path3_adj(), 2)
    @test random_on_adj.qubit_num == 3
    @test random_on_adj.graph_num == 2
    @test random_on_adj.adj == GraphState(path3_adj()).adj

    path_graph = GraphState(path3_adj()).adj
    perfect = rand(GraphState, path_graph, 3, 1.0)
    @test perfect.qubit_num == 3
    @test perfect.graph_num == 3
    @test all(!, perfect.phases)

    nonzero = rand(GraphState, path_graph, 4, 0.0)
    @test all(any(nonzero.phases[((i - 1) * 3 + 1):(i * 3)]) for i in 1:4)

    template = GraphState(path3_adj(), 2)
    template_perfect = rand(GraphState, template, 2, 1.0)
    @test template_perfect.adj == template.adj
    @test template_perfect.graph_num == 2
    @test all(!, template_perfect.phases)

    operation_template = GraphState(path3_adj(), 4)
    graph_gate = rand(GraphGate, operation_template)
    @test 1 <= graph_gate.H <= 6
    @test graph_gate.graph_idx1 != graph_gate.graph_idx2
    @test keys(graph_gate.B) == Set(find_tail_pairs(operation_template.adj))
    @test all(1 <= idx <= 8 for idx in values(graph_gate.B))
    @test keys(graph_gate.Paulis) == Set(1:operation_template.qubit_num)
    @test all(1 <= idx <= 4 for idx in values(graph_gate.Paulis))

    cnot = rand(CNOT, operation_template)
    @test cnot.graph_idx1 != cnot.graph_idx2

    cz = rand(CZ, operation_template)
    @test cz.graph_idx1 != cz.graph_idx2
    @test cz.tail in first.(find_tail_pairs(operation_template.adj))

    phase = rand(Phase, operation_template)
    @test phase.graph_idx1 != phase.graph_idx2
    @test phase.tail in first.(find_tail_pairs(operation_template.adj))

    cycle_template = GraphState(cycle4_adj(), 3)
    @test_throws ErrorException rand(CZ, cycle_template)
    @test_throws ErrorException rand(Phase, cycle_template)
end

@testset "Stabilizer and circuit conversion" begin
    state = GraphState(GraphState(path3_adj(), 2), Bool[true, false, true, false, true, false])
    stabilizer = Stabilizer(state)

    @test length(phases(stabilizer)) == 6
    @test collect(qc_phase_bits(stabilizer)) == collect(state.phases)

    h_ops = toQCcircuit(Hgroup(3, 1, 2, state))
    @test length(h_ops) == 3

    b_ops = toQCcircuit(Bgroup(4, 1, 2, 1, state))
    @test length(b_ops) == 2

    p_op = toQCcircuit(Pgroup(2, 1, 1, state))
    p_state = GraphState(state, collect(state.phases))
    apply!(p_state, Pgroup(2, 1, 1, state))
    p_stabilizer = Stabilizer(state)
    apply_qc!(p_stabilizer, p_op)
    @test collect(p_state.phases) == collect(qc_phase_bits(p_stabilizer))

    graph_gate = GraphGate(1, Dict((1, 2) => 8), Dict(1 => 4), 1, 2, state.adj)
    @test length(toQCcircuit(graph_gate)) == 3 + 2 + 1
end
