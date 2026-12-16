module HangingFacesOnTriangulationTests

# FESpaces on a portion of a non-conforming mesh, in which some processor cannot see all the
# cells around the hanging faces of its ghost cells.
#
# The mesh has two coarse cells, stacked along the last dimension, with the bottom one refined:
#
#    +-------+
#    |       |   With 3 processors, the first one owns cells which do not touch the top
#    |   R   |   coarse cell R. Its ghost cells do, but R itself is not local.
#    +---+---+
#    |   |   |   The faces between R and the fine cells are hanging iff R belongs to the
#    +---+---+   triangulation, which the first processor cannot find out by itself.
#    |   |   |
#    +---+---+

using MPI
using PartitionedArrays
using Gridap
using Gridap.Geometry
using Gridap.FESpaces
using GridapDistributed
using GridapP4est
using P4est_wrapper
using Test

function generate_model(ranks, D)
  domain = Tuple(reduce(vcat, [[0.0, d==D ? 2.0 : 1.0] for d in 1:D]))
  cells = ntuple(d -> d==D ? 2 : 1, D)
  model = OctreeDistributedDiscreteModel(ranks, CartesianDiscreteModel(domain,cells), 0)
  flags = map(local_views(model)) do model
    map(x -> is_bottom(x) ? Int(refine_flag) : Int(nothing_flag), collect(get_cell_coordinates(model)))
  end
  model, _ = Gridap.Adaptivity.adapt(model, flags)
  model, _ = GridapDistributed.redistribute(model)
  return model
end

is_bottom(cell_coords) = (sum(cell_coords)/length(cell_coords))[end] < 1.0

function generate_triangulation(model, keep_top)
  trians = map(local_views(model)) do model
    Triangulation(model, Bool[keep_top || is_bottom(x) for x in get_cell_coordinates(model)])
  end
  GridapDistributed.DistributedTriangulation(trians, model)
end

# Number of local dofs that are constrained here but not in the processor that owns them,
# or the other way around
function num_inconsistent_slaves(V)
  spaces = map(V -> V isa FESpaceWithLinearConstraints ? V.space : V, local_views(V))
  is_slave = map(local_views(V), spaces) do V, space
    is_slave = zeros(Int32, num_free_dofs(space))
    V isa FESpaceWithLinearConstraints && (is_slave[filter(>(0),V.sDOF_to_dof)] .= 1)
    is_slave
  end
  is_slave_owner = map(copy, is_slave)
  gids = GridapDistributed.generate_gids(get_triangulation(V), spaces)
  consistent!(PVector(is_slave_owner, partition(gids))) |> wait
  return sum(map((a,b) -> count(a .!= b), is_slave, is_slave_owner))
end

function test_space(model, D, order, keep_top)
  Ω = generate_triangulation(model, keep_top)
  V = TestFESpace(Ω, ReferenceFE(lagrangian,Float64,order); conformity=:H1)

  ndofs = (2*order+1)^D # Bottom cells
  keep_top && (ndofs += (order+1)^D - (2*order+1)^(D-1)) # Top cell, minus hanging interface
  @test num_free_dofs(V) == ndofs
  @test num_inconsistent_slaves(V) == 0

  u(x) = sum(d -> d*x[d]^order, 1:D)
  e = u - interpolate_everywhere(u, V)
  dΩ = Measure(Ω, 2*order)
  @test sqrt(sum(∫(e*e)dΩ)) < 1.0e-10
end

function run(distribute)
  ranks = distribute(LinearIndices((3,)))
  GridapP4est.with(ranks; p4est_verbosity_level=P4est_wrapper.SC_LP_ERROR) do
    for D in (2,3)
      model = generate_model(ranks, D)
      # Make sure that the top cell is not local to the first processor
      has_top = map(m -> !all(is_bottom, get_cell_coordinates(m)), local_views(model))
      map_main(has_top -> @test(!has_top), has_top)
      for order in (1,2), keep_top in (true,false)
        test_space(model, D, order, keep_top)
      end
    end
  end
end

end # module
