include(joinpath(@__DIR__, "check_hlns_input_equivalence_v2.jl"))
b=cavity_baseflow(1000.0;N=300)
println(ie_layer_edges(b))
