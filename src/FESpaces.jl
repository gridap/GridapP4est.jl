
const LagragianOrNedelec =
    Union{Tuple{Gridap.ReferenceFEs.Lagrangian,Any,Any},Tuple{Gridap.ReferenceFEs.Nedelec,Any,Any}}

function adjust_constraints!(ref_constraints, Vh, cell_reffe)
end

function adjust_constraints!(ref_constraints, Vh, cell_reffe::GenericRefFE{<:RaviartThomas})
    # We change the sign of the constraints coefficients here so that 
    # the unit normal to hanging faces matches the unit normal 
    # of the owner face. This way, we properly glue the global DoFs at 
    # both sides of the interface of cells at different refinement level.
    # We could have done this instead by adjusting the sign_flips for hanging
    # faces in the FESpace constructor, although we decide it to do it here 
    # because it is way simpler.
    @. ref_constraints = -ref_constraints
end

function _generate_ref_constraints(modelH,modelh,cell_reffe)
    VH=TestFESpace(modelH,cell_reffe)
    Vh=TestFESpace(modelh,cell_reffe)

    uH=get_fe_basis(VH)
    uHh=change_domain(uH,get_triangulation(modelh),ReferenceDomain())
    σRTh=Gridap.FESpaces.get_fe_dof_basis(Vh)
    ref_constraints_contribs=σRTh(uHh) 

    ref_constraints = Matrix{Float64}(undef,num_free_dofs(Vh),num_free_dofs(VH))
    cell_dof_ids = get_cell_dof_ids(Vh)
    cache_cell_dof_ids = array_cache(cell_dof_ids)
    cache_ref_constraints_contribs = array_cache(ref_constraints_contribs) 
    for cell=1:length(cell_dof_ids)
        current_cell_dof_ids=getindex!(cache_cell_dof_ids,cell_dof_ids,cell)
        current_ref_constraints_contribs=getindex!(cache_ref_constraints_contribs,ref_constraints_contribs,cell)
        ref_constraints[current_cell_dof_ids,:]=current_ref_constraints_contribs
    end

    adjust_constraints!(ref_constraints, Vh, cell_reffe)

    ref_constraints
end

function _generate_unit_hypercube_model(Dc)
    @assert Dc==2 || Dc==3
    if (Dc==2)
      modelH=CartesianDiscreteModel((0,1,0,1),(1,1))
    else
      modelH=CartesianDiscreteModel((0,1,0,1,0,1),(1,1,1))   
    end
    modelH
end 

function _build_constraint_coefficients_matrix_in_ref_space(::PXestUniformRefinementRuleType,
                                                            Dc,
                                                            cell_reffe)
    modelH=_generate_unit_hypercube_model(Dc)
    modelh=refine(modelH,2)
    _generate_ref_constraints(modelH,modelh,cell_reffe)    
end


function _build_constraint_coefficients_matrix_in_ref_space(refinement_rule_type::PXestUniformRefinementRuleType,
                                                            Dc,
                                                            reffe::Tuple)
    cell_polytope = Dc == 2 ? QUAD : HEX
    basis, reffe_args, reffe_kwargs = reffe
    cell_reffe = ReferenceFE(cell_polytope, basis, reffe_args...; reffe_kwargs...)
    _build_constraint_coefficients_matrix_in_ref_space(refinement_rule_type, Dc, cell_reffe)    
end

function _build_constraint_coefficients_matrix_in_ref_space(::PXestVerticalRefinementRuleType,
                                                            Dc,
                                                            cell_reffe)
   modelH= _generate_unit_hypercube_model(Dc)
   modelh=refine(modelH,(2,1,1))
   return _generate_ref_constraints(modelH,modelh,cell_reffe)
end                                                            

function _build_constraint_coefficients_matrix_in_ref_space(ref_rule_type::PXestVerticalRefinementRuleType,
                                                            Dc,
                                                            reffe::Tuple{<:Lagrangian,Any,Any})
    @assert Dc==3
    cell_polytope = HEX
    basis, reffe_args, reffe_kwargs = reffe
    cell_reffe = ReferenceFE(cell_polytope, basis, reffe_args...; reffe_kwargs...)
    _build_constraint_coefficients_matrix_in_ref_space(ref_rule_type, Dc, cell_reffe)
end

function _build_constraint_coefficients_matrix_in_ref_space(ref_rule_type::PXestHorizontalRefinementRuleType,
                                                            Dc,
                                                            cell_reffe)
    modelH= _generate_unit_hypercube_model(Dc)
    modelh=refine(modelH,(1,2,2))
    return _generate_ref_constraints(modelH,modelh,cell_reffe)
end

function _build_constraint_coefficients_matrix_in_ref_space(ref_rule_type::PXestHorizontalRefinementRuleType,
                                                            Dc,
                                                            reffe::Tuple{<:Lagrangian,Any,Any})
    @assert Dc==3
    cell_polytope = HEX
    basis, reffe_args, reffe_kwargs = reffe
    cell_reffe = ReferenceFE(cell_polytope, basis, reffe_args...; reffe_kwargs...)
    _build_constraint_coefficients_matrix_in_ref_space(ref_rule_type, Dc, cell_reffe)
end

function _allocate_face_subface_ldof_to_cell_ldof(num_faces, num_subfaces, num_dofs_x_face)
    face_subface_ldof_to_cell_ldof = Vector{Vector{Vector{Int32}}}(undef,num_faces)
    for face=1:num_faces
        face_subface_ldof_to_cell_ldof[face]=Vector{Vector{Int32}}(undef,num_subfaces)
        for subface=1:num_subfaces
            face_subface_ldof_to_cell_ldof[face][subface]=Vector{Int32}(undef,num_dofs_x_face)
        end
    end 
    face_subface_ldof_to_cell_ldof
end

function _fill_face_subface_ldof_to_cell_ldof!(face_subface_ldof_to_cell_ldof,
                                               num_faces,
                                               coarse_faces_to_child_ids,
                                               face_dofs,
                                               cells_dof_ids,
                                               first_face)
    @debug "cell_dof_ids: $(cells_dof_ids) face_dofs: $(face_dofs)"
    for coarse_face_id=1:num_faces 
        for (subface,child_id) in enumerate(coarse_faces_to_child_ids[coarse_face_id,:])
            @debug "coarse_face_id: $(coarse_face_id), subface: $(subface), child_id: $(child_id)"
            cell_dof_ids=cells_dof_ids[child_id]
            for (i,dof) in enumerate(cell_dof_ids[face_dofs[first_face+coarse_face_id]])
                @debug "i: $(i), dof: $(dof)"
                face_subface_ldof_to_cell_ldof[coarse_face_id][subface][i]=dof 
            end
        end 
    end
end 

function _generate_face_subface_ldof_to_cell_ldof(ref_rule::PXestUniformRefinementRuleType, 
                                                  Df,Dc,
                                                  cell_reffe)
    
    _coarse_faces_to_child_ids = coarse_faces_to_child_ids(ref_rule,Df,Dc)
    modelH= _generate_unit_hypercube_model(Dc)
    modelh=refine(modelH,2)
    Vh=TestFESpace(modelh,cell_reffe)
    cells_dof_ids=get_cell_dof_ids(Vh)

    first_face = get_offset(get_polytope(cell_reffe),Df)
    face_dofs=get_face_dofs(cell_reffe)
    num_dofs_x_face = length(face_dofs[first_face+1])
    
    if (Df==Dc-1) # Facets    
        num_faces = 2*Dc
        num_subfaces = 2^(Dc-1)
        face_subface_ldof_to_cell_ldof=_allocate_face_subface_ldof_to_cell_ldof(num_faces,num_subfaces,num_dofs_x_face)
        _fill_face_subface_ldof_to_cell_ldof!(face_subface_ldof_to_cell_ldof,
                                               num_faces,
                                               _coarse_faces_to_child_ids,
                                               face_dofs,
                                               cells_dof_ids,
                                               first_face)
        face_subface_ldof_to_cell_ldof
    else
        @assert Df==1 && Dc==3 # Edges in 3D
        num_edges=12
        num_subedges=2
        edge_subedge_ldof_to_cell_ldof=_allocate_face_subface_ldof_to_cell_ldof(num_edges,num_subedges,num_dofs_x_face)
        _fill_face_subface_ldof_to_cell_ldof!(edge_subedge_ldof_to_cell_ldof,
                                             num_edges,
                                             _coarse_faces_to_child_ids,
                                             face_dofs,
                                             cells_dof_ids,
                                             first_face)
        edge_subedge_ldof_to_cell_ldof
    end
end


function _generate_face_subface_ldof_to_cell_ldof(ref_rule::PXestUniformRefinementRuleType, 
                                                  Df,Dc,
                                                  reffe::LagragianOrNedelec)
    
    cell_polytope = (Dc == 2) ? QUAD : HEX
    basis, reffe_args, reffe_kwargs = reffe
    cell_reffe = ReferenceFE(cell_polytope, basis, reffe_args...; reffe_kwargs...)
    _generate_face_subface_ldof_to_cell_ldof(ref_rule, Df, Dc, cell_reffe)
end 


function _generate_face_subface_ldof_to_cell_ldof(ref_rule::PXestVerticalRefinementRuleType, 
                                                  Df,Dc,
                                                  reffe::Tuple{<:Lagrangian,Any,Any})
    cell_polytope = HEX
    basis, reffe_args, reffe_kwargs = reffe
    cell_reffe = ReferenceFE(cell_polytope, basis, reffe_args...; reffe_kwargs...)
    _generate_face_subface_ldof_to_cell_ldof(ref_rule, Df, Dc, cell_reffe)
end


function _generate_face_subface_ldof_to_cell_ldof(ref_rule::PXestVerticalRefinementRuleType, 
                                                  Df,Dc,
                                                  cell_reffe)
    
    _coarse_faces_to_child_ids = coarse_faces_to_child_ids(ref_rule,Df,Dc)

    modelH=_generate_unit_hypercube_model(Dc)
    modelh=refine(modelH,(2,1,1))
    Vh=TestFESpace(modelh,cell_reffe)
    cells_dof_ids=get_cell_dof_ids(Vh)

    first_face = get_offset(get_polytope(cell_reffe),Df)
    face_dofs = get_face_dofs(cell_reffe)
    num_dofs_x_face = length(face_dofs[first_face+1])

    if (Df==1 && Dc==3)
        num_edges=12
        num_subedges=2
        num_faces=2*Dc
        edge_subedge_ldof_to_cell_ldof= 
                   _allocate_face_subface_ldof_to_cell_ldof(num_edges,num_subedges,num_dofs_x_face)
        _fill_face_subface_ldof_to_cell_ldof!(edge_subedge_ldof_to_cell_ldof,
                                              num_edges,
                                              _coarse_faces_to_child_ids,
                                              face_dofs,
                                              cells_dof_ids,
                                              first_face)
        return edge_subedge_ldof_to_cell_ldof
    else
        @assert Df==2 && Dc==3
        num_faces = 2*Dc
        num_subfaces = 2
        face_subface_ldof_to_cell_ldof = 
            _allocate_face_subface_ldof_to_cell_ldof(num_faces,num_subfaces,num_dofs_x_face)
        
        _fill_face_subface_ldof_to_cell_ldof!(face_subface_ldof_to_cell_ldof,
            num_faces,
            _coarse_faces_to_child_ids,
            face_dofs,
            cells_dof_ids,
            first_face)

        return face_subface_ldof_to_cell_ldof
    end 
end


function _generate_face_subface_ldof_to_cell_ldof(ref_rule::PXestHorizontalRefinementRuleType, 
                                                  Df,Dc,
                                                  cell_reffe)
    
    _coarse_faces_to_child_ids = coarse_faces_to_child_ids(ref_rule,Df,Dc)
    modelH=_generate_unit_hypercube_model(Dc)
    modelh=refine(modelH,(1,2,2))
    Vh=TestFESpace(modelh,cell_reffe)
    cells_dof_ids=get_cell_dof_ids(Vh)

    first_face = get_offset(get_polytope(cell_reffe),Df)
    face_dofs = get_face_dofs(cell_reffe)
    num_dofs_x_face = length(face_dofs[first_face+1])

    if (Df==1 && Dc==3)
        num_edges=12
        num_subedges=2
        num_faces=2*Dc
        edge_subedge_ldof_to_cell_ldof= 
                   _allocate_face_subface_ldof_to_cell_ldof(num_edges,num_subedges,num_dofs_x_face)
        _fill_face_subface_ldof_to_cell_ldof!(edge_subedge_ldof_to_cell_ldof,
                                              num_edges,
                                              _coarse_faces_to_child_ids,
                                              face_dofs,
                                              cells_dof_ids,
                                              first_face)
        return edge_subedge_ldof_to_cell_ldof
    else
        @assert Df==2 && Dc==3
        num_faces = 2*Dc
        num_subfaces = 4
        face_subface_ldof_to_cell_ldof = 
            _allocate_face_subface_ldof_to_cell_ldof(num_faces,num_subfaces,num_dofs_x_face)
        
        _fill_face_subface_ldof_to_cell_ldof!(face_subface_ldof_to_cell_ldof,
            num_faces,
            _coarse_faces_to_child_ids,
            face_dofs,
            cells_dof_ids,
            first_face)

        return face_subface_ldof_to_cell_ldof
    end 
end

function _generate_face_subface_ldof_to_cell_ldof(ref_rule::PXestHorizontalRefinementRuleType, 
                                                  Df,
                                                  Dc,
                                                  reffe::Tuple{<:Lagrangian,Any,Any})
    
    cell_polytope = HEX
    basis, reffe_args, reffe_kwargs = reffe
    cell_reffe = ReferenceFE(cell_polytope, basis, reffe_args...; reffe_kwargs...)
    _generate_face_subface_ldof_to_cell_ldof(ref_rule, Df, Dc, cell_reffe)
end

const _coarse_faces_to_child_ids_2D=[1 2; 3 4; 1 3; 2 4]
const _coarse_faces_to_child_ids_3D=[1 2 3 4; 5 6 7 8; 1 2 5 6; 3 4 7 8; 1 3 5 7; 2 4 6 8; ]
const _coarse_edges_to_child_ids_3D=[1 2; 3 4; 5 6; 7 8; 1 3; 2 4; 5 7; 6 8; 1 5; 2 6; 3 7; 4 8; ]

const _coarse_faces_to_child_ids_vertical_refinement=[1 2; 1 2; 1 2; 1 2; 1 1; 2 2]
const _coarse_edges_to_child_ids_vertical_refinement=[1 2; 1 2; 1 2; 1 2; 
                                                      1 1; 2 2; 1 1; 2 2; 
                                                      1 1; 2 2; 1 1; 2 2;]

const _coarse_faces_to_child_ids_horizontal_refinement=[1 2 1 2; 3 4 3 4; 1 3 1 3; 2 4 2 4; 1 2 3 4; 1 2 3 4]

const _coarse_edges_to_child_ids_horizontal_refinement=
                                [1 1; 2 2; 3 3; 4 4; 
                                 1 2; 1 2; 3 4; 3 4;
                                 1 3; 1 3; 2 4; 2 4;]

function coarse_faces_to_child_ids(::PXestUniformRefinementRuleType,Df,Dc)
  if (Df==Dc-1)
    if (Dc==2)
      _coarse_faces_to_child_ids_2D
    else
      _coarse_faces_to_child_ids_3D
    end
  else
    @assert Df==1 && Dc==3
    _coarse_edges_to_child_ids_3D
  end
end

function coarse_faces_to_child_ids(::PXestVerticalRefinementRuleType,Df,Dc)
  @assert Dc==3
  if (Df==2)
    _coarse_faces_to_child_ids_vertical_refinement
  else
    @assert Df==1 && Dc==3
    _coarse_edges_to_child_ids_vertical_refinement
  end
end

function coarse_faces_to_child_ids(::PXestHorizontalRefinementRuleType,Df,Dc)
    @assert Dc==3
    if (Df==2)
      _coarse_faces_to_child_ids_horizontal_refinement
    else
      @assert Df==1 && Dc==3
      _coarse_edges_to_child_ids_horizontal_refinement
    end
  end

function _generate_face_subface_ldof_to_cell_ldof(ref_rule::PXestUniformRefinementRuleType, 
                                                  Df,Dc,reffe::Tuple{<:RaviartThomas,Any,Any})
    cell_polytope = (Dc == 2) ? QUAD : HEX

    _coarse_faces_to_child_ids = coarse_faces_to_child_ids(ref_rule,Df,Dc)
    
    if (Df==Dc-1) # Facets    
        basis, reffe_args, reffe_kwargs = reffe
        cell_reffe = ReferenceFE(cell_polytope, basis, reffe_args...; reffe_kwargs...)

        modelH= _generate_unit_hypercube_model(Dc)
        modelh=refine(modelH,2)

        RTh=TestFESpace(modelh,reffe)
        num_faces = 2*Dc
        num_subfaces = 2^(Dc-1)
        first_face = get_offset(get_polytope(cell_reffe),Df)
        face_own_dofs=get_face_own_dofs(cell_reffe)
        num_dofs_x_face = length(face_own_dofs[first_face+1])
        face_subface_ldof_to_cell_ldof=_allocate_face_subface_ldof_to_cell_ldof(num_faces,num_subfaces,num_dofs_x_face)
        RTh_cell_dof_ids=get_cell_dof_ids(RTh)
        _fill_face_subface_ldof_to_cell_ldof!(face_subface_ldof_to_cell_ldof,
                                        num_faces,
                                        _coarse_faces_to_child_ids,
                                        face_own_dofs,
                                        RTh_cell_dof_ids,
                                        first_face)
    else
        @assert Df==1 && Dc==3 # Edges in 3D 
        num_edges=12
        num_subedges=2 
        num_dofs_x_edge=0
        face_subface_ldof_to_cell_ldof=_allocate_face_subface_ldof_to_cell_ldof(num_edges,
                                                                                num_subedges,
                                                                                num_dofs_x_edge)        
    end 
    face_subface_ldof_to_cell_ldof
end 

function _generate_hanging_faces_owner_face_dofs(num_hanging_faces,
    face_dofs,
    hanging_faces_glue,
    cell_dof_ids,
    fake_master_dof_id)

    cache = array_cache(cell_dof_ids)
    ptrs = Vector{Int}(undef, num_hanging_faces + 1)
    ptrs[1] = 1
    for fid_hanging = 1:num_hanging_faces
        glue = hanging_faces_glue[fid_hanging]
        if (glue[1]!=-1)
          ocell_lface = glue[2]
          ptrs[fid_hanging+1] = ptrs[fid_hanging] + length(face_dofs[ocell_lface])
        else
          ptrs[fid_hanging+1] = ptrs[fid_hanging] + 1 
        end 
    end
    data_owner_face_dofs = Vector{Int}(undef, ptrs[num_hanging_faces+1] - 1)
    for fid_hanging = 1:num_hanging_faces
        glue = hanging_faces_glue[fid_hanging]
        ocell = glue[1]
        if (ocell!=-1)
          ocell_lface = glue[2]
          s = ptrs[fid_hanging]
          e = ptrs[fid_hanging+1] - 1
          current_cell_dof_ids = getindex!(cache, cell_dof_ids, ocell)
          for (j, ldof) in enumerate(face_dofs[ocell_lface])
            data_owner_face_dofs[s+j-1] = current_cell_dof_ids[ldof]
          end
        else 
          # This scenario corresponds to the case of a hanging face in the global mesh such that its
          # owner face is not in the local portion of the processor. We need such a dof to be constrained
          # but the question is by which dof. The fake_master_dof_id provides the dof that satisfies all 
          # the required preconditions of FESpaceWithLinearConstraints
          s = ptrs[fid_hanging]
          data_owner_face_dofs[s] = fake_master_dof_id
        end
    end
    Gridap.Arrays.Table(data_owner_face_dofs, ptrs)
end

function _restrict_face_dofs_to_face_dim(cell_reffe,Df)
    polytope = get_polytope(cell_reffe)
    first_face = Gridap.ReferenceFEs.get_offset(polytope,Df)+1
    face_own_dofs=get_face_own_dofs(cell_reffe)
    first_face_faces = Gridap.ReferenceFEs.get_faces(polytope)[first_face]
    face_dofs_to_face_dim = Vector{Vector{Int}}()
    current=0
    for face in first_face_faces
        push!(face_dofs_to_face_dim,[current+i for i in 1:length(face_own_dofs[face])])
        current += length(face_own_dofs[face])
    end
    face_dofs_to_face_dim
end 
function _num_face_own_dofs(cell_reffe,Df)
  polytope = get_polytope(cell_reffe)
  first_face = Gridap.ReferenceFEs.get_offset(polytope,Df)+1
  face_own_dofs=get_face_own_dofs(cell_reffe)
  length(face_own_dofs[first_face])
end 

function _generate_constraints!(Df,
    Dc,
    num_vertices,
    num_edges,
    num_faces,
    cell_faces,
    num_hanging_faces,
    hanging_faces_to_cell,
    hanging_faces_to_lface,
    hanging_faces_owner_face_dofs,
    hanging_faces_glue,
    face_subface_ldof_to_cell_ldof,
    face_dofs,
    face_own_dofs,
    subface_own_dofs,
    cell_dof_ids,
    node_permutations,
    owner_faces_pindex,
    owner_faces_lids,
    ref_constraints,
    sDOF_to_dof,
    sDOF_to_dofs,
    sDOF_to_coeffs)

    @assert Dc == 2 || Dc == 3
    @assert 0 ≤ Df < Dc

    offset = 0
    if (Df ≥ 1)
        offset += num_vertices
        if (Df == 2)
            offset += num_edges
        end
    end

    cache_dof_ids = array_cache(cell_dof_ids)
    first_cache_cell_faces = array_cache(first(cell_faces))
    cache_cell_faces = Vector{typeof(first_cache_cell_faces)}(undef, length(cell_faces))
    for i = 1:length(cell_faces)
        cache_cell_faces[i] = array_cache(cell_faces[i])
    end

    for fid_hanging = 1:num_hanging_faces
        cell = hanging_faces_to_cell[fid_hanging]
        current_cell_dof_ids = getindex!(cache_dof_ids, cell_dof_ids, cell)
        lface = hanging_faces_to_lface[fid_hanging]
        ocell, ocell_lface, subface = hanging_faces_glue[fid_hanging]
        if (ocell!=-1)
            ocell_lface_within_dim = face_lid_within_dim(num_vertices, num_edges, num_faces, ocell_lface)
            oface_dim = face_dim(num_vertices, num_edges, num_faces, ocell_lface)

            if (Df == 0) # Am I a vertex?
                hanging_lvertex_within_first_subface = 2^oface_dim
                cur_subface_own_dofs = subface_own_dofs[oface_dim][hanging_lvertex_within_first_subface]
            elseif (Df == 1 && Dc == 3) # Am I an edge?
                @debug "Df=$(Df) Dc=$(Dc) cell=$(cell) lface=$(lface) ocell=$(ocell) ocell_lface=$(ocell_lface) oface_dim=$(oface_dim) subface=$(subface) subface_own_dofs[oface_dim]=$(subface_own_dofs[oface_dim])"
                if (subface < 0) # Edge hanging in the interior of a face 
                    @assert subface in (-1,-2,-3,-4,-5,-6)  
                    @assert oface_dim == Dc - 1
                    abs_subface = abs(subface)
                    if (abs_subface == 1)
                        subface = 1
                        edge = 8
                    elseif (abs_subface == 2)
                        subface = 3
                        edge = 8 
                    elseif (abs_subface == 3)
                        subface = 3
                        edge = 5  
                    elseif (abs_subface == 4)
                        subface = 4
                        edge = 5
                    elseif (abs_subface == 5)
                        subface = 1
                        edge = 6
                    elseif (abs_subface == 6)
                        subface = 1
                        edge = 8 
                    end
                    cur_subface_own_dofs = subface_own_dofs[oface_dim][edge]
                else
                    @assert subface == 1 || subface == 2
                    @assert oface_dim == 1
                    hanging_lvertex_within_first_subface = 2^oface_dim
                    cur_subface_own_dofs = subface_own_dofs[oface_dim][end]
                end
            elseif (Df == Dc - 1) # Am I a face?
                @assert oface_dim == Dc - 1
                cur_subface_own_dofs = subface_own_dofs[oface_dim][end]
            end


            oface = getindex!(cache_cell_faces[oface_dim+1], cell_faces[oface_dim+1], ocell)[ocell_lface_within_dim]
            oface_lid, _ = owner_faces_lids[oface_dim][oface]
            pindex = owner_faces_pindex[oface_dim][oface_lid]
            @debug "Df=$(Df) Dc=$(Dc) fid_hanging=$(fid_hanging) cell=$(cell) oface=$(oface) oface_lid=$(oface_lid) pindex=$(pindex) ocell=$(ocell) ocell_lface=$(ocell_lface) ocell_lface_within_dim=$(ocell_lface_within_dim)  subface=$(subface) oface_dim=$(oface_dim) cur_subface_own_dofs=$(cur_subface_own_dofs) offset=$(offset) lface=$(lface) face_own_dofs[offset+lface]=$(face_own_dofs[offset+lface])"
            for ((ldof, dof), ldof_subface) in zip(enumerate(face_own_dofs[offset+lface]), cur_subface_own_dofs)
                push!(sDOF_to_dof, current_cell_dof_ids[dof])
                push!(sDOF_to_dofs, hanging_faces_owner_face_dofs[fid_hanging])
                coeffs = Vector{Float64}(undef, length(hanging_faces_owner_face_dofs[fid_hanging]))
                # Go over dofs of ocell_lface
                for (ifdof, icdof) in enumerate(face_dofs[ocell_lface])
                    pifdof = node_permutations[oface_dim][pindex][ifdof]
                    ldof_coarse = face_dofs[ocell_lface][pifdof]
                    ldof_fine=face_subface_ldof_to_cell_ldof[oface_dim][ocell_lface_within_dim][subface][ldof_subface]
                    coeffs[ifdof] = ref_constraints[ldof_fine, ldof_coarse]
                    @debug "ldof_fine=$(ldof_fine) ldof_coarse=$(ldof_coarse) ifdof=$(ifdof) icdof=$(icdof) pifdof=$(pifdof) subface=$(subface) ldof_subface=$(ldof_subface) coeffs[ifdof]=$(coeffs[ifdof])"
                end
                push!(sDOF_to_coeffs, coeffs)
            end
        else 
            for (ldof, dof) in enumerate(face_own_dofs[offset+lface])
                push!(sDOF_to_dof, current_cell_dof_ids[dof])
                push!(sDOF_to_dofs, hanging_faces_owner_face_dofs[fid_hanging])
                push!(sDOF_to_coeffs, [1.0])
            end
        end 
    end
    @debug "[$(MPI.Comm_rank(MPI.COMM_WORLD))]: sDOF_to_dof [$(Df)]= $(sDOF_to_dof)"
    @debug "[$(MPI.Comm_rank(MPI.COMM_WORLD))]: sDOF_to_dofs [$(Df)]= $(sDOF_to_dofs)"
    @debug "[$(MPI.Comm_rank(MPI.COMM_WORLD))]: sDOF_to_coeffs [$(Df)]= $(sDOF_to_coeffs)"
end

using Gridap.ReferenceFEs

function get_nodes_permutations(reffe::GenericLagrangianRefFE{GradConformity})
  p = get_polytope(reffe)
  face_nodes = get_face_nodes(reffe)
  dofs = get_dof_basis(reffe)
  interior_nodes = dofs.nodes[face_nodes[end]]
  Gridap.ReferenceFEs._compute_node_permutations(p,interior_nodes)
end

function get_nodes_permutations(reffe::ReferenceFE,d::Integer)
  p = get_polytope(reffe)
  range = get_dimrange(p,d)
  get_face_nodes_permutations(reffe)[range]
end

function get_face_nodes_permutations(reffe::GenericLagrangianRefFE{GradConformity})
    nodes_permutations = get_nodes_permutations(reffe)
    reffaces = reffe.reffe.metadata
    _reffaces = vcat(reffaces...)
    face_nodes_permutations = map(get_nodes_permutations,_reffaces)
    push!(face_nodes_permutations,nodes_permutations)
    face_nodes_permutations
end

function get_face_dofs_permutations(reffe::LagrangianRefFE)
    dofs = get_dof_basis(reffe)
    face_nodes_permutations = get_face_nodes_permutations(reffe)
    face_nodes = get_face_nodes(reffe)
    face_dofs = get_face_dofs(reffe)
    face_dofs_permutations = Gridap.ReferenceFEs._generate_face_own_dofs_permutations(
      face_nodes_permutations, dofs.node_and_comp_to_dof, face_nodes, face_dofs)
    face_dofs_permutations
end

function get_face_dofs_permutations(reffe::ReferenceFE,d::Integer)
    p = get_polytope(reffe)
    range = get_dimrange(p,d)
    get_face_dofs_permutations(reffe)[range]
end

function get_face_dofs_permutations(reffe::GenericLagrangianRefFE{L2Conformity})
    get_face_own_dofs_permutations(reffe,L2Conformity())
end

function get_face_dofs_permutations(
         reffe::Gridap.ReferenceFEs.GenericRefFE{<:Gridap.ReferenceFEs.RaviartThomas, Dc},Df::Integer) where Dc
    first_face = get_offset(get_polytope(reffe),Df)
    order = length(get_face_dofs(reffe)[first_face+1])-1
    nfaces=num_faces(reffe,Df)
    if (Df==Dc-1)
       facet_polytope = Dc == 2 ? SEGMENT : QUAD
       nodes, _ = Gridap.ReferenceFEs.compute_nodes(facet_polytope, [order for i = 1:Dc-1])
       Fill(Gridap.ReferenceFEs._compute_node_permutations(facet_polytope, nodes),nfaces)
    elseif (Dc == 3 && Df==1)
       nodes, _ = Gridap.ReferenceFEs.compute_nodes(SEGMENT, [order for i = 1:Dc-2])
       Fill(Gridap.ReferenceFEs._compute_node_permutations(SEGMENT, nodes),nfaces)
    end
end 

function get_face_dofs_permutations(
         reffe::Gridap.ReferenceFEs.GenericRefFE{<:Gridap.ReferenceFEs.Nedelec, Dc},Df::Integer) where Dc
    first_face = get_offset(get_polytope(reffe),Df)
    order = length(get_face_dofs(reffe)[first_face+1])-1
    nfaces=num_faces(reffe,Df)
    if (Df==Dc-1)
       facet_polytope = Dc == 2 ? SEGMENT : QUAD
       nodes, _ = Gridap.ReferenceFEs.compute_nodes(facet_polytope, [order for i = 1:Dc-1])
       Fill(Gridap.ReferenceFEs._compute_node_permutations(facet_polytope, nodes),nfaces)
    elseif (Dc == 3 && Df==1)
       nodes, _ = Gridap.ReferenceFEs.compute_nodes(SEGMENT, [order for i = 1:Dc-2])
       Fill(Gridap.ReferenceFEs._compute_node_permutations(SEGMENT, nodes),nfaces)
    end
end 


function _determine_fake_master_dof_id(V::SingleFieldFESpace)
  if (num_dirichlet_dofs(V) > 0)
      return -1
  else
      @assert num_free_dofs(V) > 0
      return 1
  end
end 

function generate_constraints(models::AbstractVector{<:DiscreteModel{Dc}},
                              non_conforming_glue::AbstractVector{<:NonConformingGlue},
                              cell_reffe,
                              spaces_wo_constraints,
                              ref_constraints, 
                              face_subface_ldof_to_cell_ldof) where Dc
    
    gridap_cell_faces = map(models) do model
        topo = Gridap.Geometry.get_grid_topology(model)
        Tuple(Gridap.Geometry.get_faces(topo, Dc, d) for d = 0:Dc-1)
    end
    num_regular_faces = map(non_conforming_glue) do ncglue
        @debug "num_regular_faces=$(Tuple(ncglue.num_regular_faces[d] for d = 1:Dc))"
        Tuple(ncglue.num_regular_faces[d] for d = 1:Dc)
    end
    num_hanging_faces = map(non_conforming_glue) do ncglue
        @debug "num_hanging_faces=$(Tuple(ncglue.num_hanging_faces[d] for d = 1:Dc))"
        Tuple(ncglue.num_hanging_faces[d] for d = 1:Dc)
    end
    hanging_faces_glue = map(non_conforming_glue) do ncglue
        Tuple(ncglue.hanging_faces_glue[d] for d = 1:Dc)
    end
    hanging_faces_to_cell = map(non_conforming_glue) do ncglue
        Tuple(ncglue.hanging_faces_to_cell[d] for d = 1:Dc)
    end
    hanging_faces_to_lface = map(non_conforming_glue) do ncglue
        Tuple(ncglue.hanging_faces_to_lface[d] for d = 1:Dc)
    end
    owner_faces_pindex=map(non_conforming_glue) do ncglue
        Tuple(ncglue.owner_faces_pindex[d] for d = 1:Dc-1)
    end
    owner_faces_lids=map(non_conforming_glue) do ncglue
        Tuple(ncglue.owner_faces_lids[d] for d = 1:Dc-1)
    end
    sDOF_to_dof, sDOF_to_dofs, sDOF_to_coeffs = map(gridap_cell_faces,
        num_regular_faces,
        num_hanging_faces,
        hanging_faces_glue,
        hanging_faces_to_cell,
        hanging_faces_to_lface,
        owner_faces_pindex,
        owner_faces_lids,
        models,
        spaces_wo_constraints) do gridap_cell_faces,
                                  num_regular_faces,
                                  num_hanging_faces,
                                  hanging_faces_glue,
                                  hanging_faces_to_cell,
                                  hanging_faces_to_lface,
                                  owner_faces_pindex,
                                  owner_faces_lids,
                                  model,
                                  V

        cell_dof_ids = get_cell_dof_ids(V)
        face_own_dofs = Gridap.ReferenceFEs.get_face_own_dofs(cell_reffe)
        face_dofs = Gridap.ReferenceFEs.get_face_dofs(cell_reffe)

        fake_master_dof_id = _determine_fake_master_dof_id(V)

        hanging_faces_owner_face_dofs = Vector{Vector{Vector{Int}}}(undef, Dc)

        hanging_faces_owner_face_dofs[1] = _generate_hanging_faces_owner_face_dofs(num_hanging_faces[1],
            face_dofs,
            hanging_faces_glue[1],
            cell_dof_ids,
            fake_master_dof_id)

        if (Dc == 3)
            hanging_faces_owner_face_dofs[2] = _generate_hanging_faces_owner_face_dofs(num_hanging_faces[2],
                face_dofs,
                hanging_faces_glue[2],
                cell_dof_ids,
                fake_master_dof_id)
        end

        hanging_faces_owner_face_dofs[Dc] = _generate_hanging_faces_owner_face_dofs(num_hanging_faces[Dc],
            face_dofs,
            hanging_faces_glue[Dc],
            cell_dof_ids,
            fake_master_dof_id)

        sDOF_to_dof = Int[]
        sDOF_to_dofs = Vector{Int}[]
        sDOF_to_coeffs = Vector{Float64}[]
     
        face_dofs_permutations = Vector{Vector{Vector{Int}}}(undef, Dc-1)
        face_dofs_permutations[Dc-1] = 
            first(get_face_dofs_permutations(cell_reffe, Dc-1))
        if (Dc == 3)
           face_dofs_permutations[1] = 
             first(get_face_dofs_permutations(cell_reffe, 1))
        end                

        subface_own_dofs = Vector{Vector{Vector{Int}}}(undef, Dc - 1)
        subface_own_dofs[Dc-1] = _restrict_face_dofs_to_face_dim(cell_reffe,Dc-1)
        if (Dc == 3)
            subface_own_dofs[1] = _restrict_face_dofs_to_face_dim(cell_reffe,1)
        end
    
        num_vertices = Gridap.ReferenceFEs.num_faces(cell_reffe,0)
        num_edges = Dc==3 ? Gridap.ReferenceFEs.num_faces(cell_reffe,1) : 0
        num_faces = Gridap.ReferenceFEs.Gridap.ReferenceFEs.num_faces(cell_reffe,Dc-1)

        if (_num_face_own_dofs(cell_reffe,0)>0)
            _generate_constraints!(0,
                Dc,
                num_vertices,
                num_edges,
                num_faces,
                [gridap_cell_faces[i] for i = 1:Dc],
                num_hanging_faces[1],
                hanging_faces_to_cell[1],
                hanging_faces_to_lface[1],
                hanging_faces_owner_face_dofs[1],
                hanging_faces_glue[1],
                face_subface_ldof_to_cell_ldof,
                face_dofs,
                face_own_dofs,
                subface_own_dofs,
                cell_dof_ids,
                face_dofs_permutations,
                owner_faces_pindex,
                owner_faces_lids,
                ref_constraints,
                sDOF_to_dof,
                sDOF_to_dofs,
                sDOF_to_coeffs)
        end

        if (Dc == 3)
            if (_num_face_own_dofs(cell_reffe,1)>0)
                _generate_constraints!(1,
                    Dc,
                    num_vertices,
                    num_edges,
                    num_faces,
                    [gridap_cell_faces[i] for i = 1:Dc],
                    num_hanging_faces[2],
                    hanging_faces_to_cell[2],
                    hanging_faces_to_lface[2],
                    hanging_faces_owner_face_dofs[2],
                    hanging_faces_glue[2],
                    face_subface_ldof_to_cell_ldof,
                    face_dofs,
                    face_own_dofs,
                    subface_own_dofs,
                    cell_dof_ids,
                    face_dofs_permutations,
                    owner_faces_pindex,
                    owner_faces_lids,
                    ref_constraints,
                    sDOF_to_dof,
                    sDOF_to_dofs,
                    sDOF_to_coeffs)
            end
        end
        if (_num_face_own_dofs(cell_reffe,Dc-1)>0)
            _generate_constraints!(Dc - 1,
                Dc,
                num_vertices,
                num_edges,
                num_faces,
                [gridap_cell_faces[i] for i = 1:Dc],
                num_hanging_faces[Dc],
                hanging_faces_to_cell[Dc],
                hanging_faces_to_lface[Dc],
                hanging_faces_owner_face_dofs[Dc],
                hanging_faces_glue[Dc],
                face_subface_ldof_to_cell_ldof,
                face_dofs,
                face_own_dofs,
                subface_own_dofs,
                cell_dof_ids,
                face_dofs_permutations,
                owner_faces_pindex,
                owner_faces_lids,
                ref_constraints,
                sDOF_to_dof,
                sDOF_to_dofs,
                sDOF_to_coeffs)
        end
        sDOF_to_dof, Gridap.Arrays.Table(sDOF_to_dofs), Gridap.Arrays.Table(sDOF_to_coeffs)
    end |> tuple_of_arrays
end 

function generate_constraints(pXest_refinement_rule_type,
                              reffe,
                              models::AbstractVector{<:DiscreteModel{Dc}},
                              non_conforming_glue::AbstractVector{<:NonConformingGlue},
                              spaces_wo_constraints) where {Dc}

    ref_constraints = _build_constraint_coefficients_matrix_in_ref_space(pXest_refinement_rule_type,
                                                                         Dc, 
                                                                         reffe)
    face_subface_ldof_to_cell_ldof = _generate_face_subface_ldof_to_cell_ldof(pXest_refinement_rule_type,
                                                                              Dc, 
                                                                              reffe)
    basis, reffe_args, reffe_kwargs = reffe
    polytope = Dc==2 ? QUAD : HEX
    cell_reffe = ReferenceFE(polytope, basis, reffe_args...; reffe_kwargs...)
    generate_constraints(models, 
                         non_conforming_glue, 
                         cell_reffe, 
                         spaces_wo_constraints, 
                         ref_constraints, 
                         face_subface_ldof_to_cell_ldof)
end

function _is_conforming(non_conforming_glue::AbstractVector{<:NonConformingGlue})
    is_local_conforming=map(non_conforming_glue) do ncglue 
         all(x->x==0, ncglue.num_hanging_faces)
    end 
    reduction(&,is_local_conforming,init=true,destination=:all).item_ref[]
end 

function _generate_face_subface_ldof_to_cell_ldof(ref_rule, Dc, reffe)
    face_subface_ldof_to_cell_ldof = Vector{Vector{Vector{Vector{Int32}}}}(undef, Dc - 1)
    face_subface_ldof_to_cell_ldof[Dc - 1] =
        _generate_face_subface_ldof_to_cell_ldof(ref_rule, Dc - 1, Dc, reffe)
    if (Dc == 3)
        face_subface_ldof_to_cell_ldof[1] =
            _generate_face_subface_ldof_to_cell_ldof(ref_rule, 1, Dc, reffe)
    end
    face_subface_ldof_to_cell_ldof
end

# Hanging node constraints, as local tables in the numbering of the unconstrained spaces.
function _generate_local_constraints(pXest_refinement_rule_type,
                                     models::AbstractVector{<:DiscreteModel{Dc}},
                                     non_conforming_glue,
                                     cell_reffe,
                                     spaces_wo_constraints) where Dc
    ref_constraints = _build_constraint_coefficients_matrix_in_ref_space(pXest_refinement_rule_type,
                                                                         Dc, 
                                                                         cell_reffe)
    face_subface_ldof_to_cell_ldof = Vector{Vector{Vector{Vector{Int32}}}}(undef, Dc-1)
    face_subface_ldof_to_cell_ldof[Dc-1] = 
          _generate_face_subface_ldof_to_cell_ldof(pXest_refinement_rule_type, Dc-1, Dc, cell_reffe)
    if (Dc == 3)
        face_subface_ldof_to_cell_ldof[1] =
            _generate_face_subface_ldof_to_cell_ldof(pXest_refinement_rule_type, 1, Dc, cell_reffe)
    end
    return generate_constraints(models,
                                non_conforming_glue,
                                cell_reffe,
                                spaces_wo_constraints,
                                ref_constraints, 
                                face_subface_ldof_to_cell_ldof)
end

# Makes the local hanging node constraints consistent across processors, using the 
# distributed constraints machinery of GridapDistributed (see its `src/Constraints.jl`).
#
# The input tables are in the (signed) dof numbering of the unconstrained spaces, and only
# their OWNED rows are used. In particular, the rows that `generate_constraints` fills with
# a fake master (hanging faces whose owner face is not in the local portion) are replaced
# by the rows of their owner whenever the slave is a ghost.
#
# Both free and Dirichlet DOFs can be slaves.
function _generate_distributed_constraints(cell_gids::PRange,
                                           spaces_wo_constraints,
                                           sDOF_to_dof,
                                           sDOF_to_dofs,
                                           sDOF_to_coeffs)
    dof_to_DOF = Gridap.FESpaces._dof_to_DOF

    # DOF numbering: Dirichlet dofs "past the end" of the free ones
    cell_to_DOFs, DOF_is_slave, DOF_to_dof = map(spaces_wo_constraints,sDOF_to_dof) do space, sDOF_to_dof
        nf = num_free_dofs(space)
        nd = num_dirichlet_dofs(space)
        reindex = Gridap.Arrays.PosNegReindex(Int32(1):Int32(nf),Int32(nf+1):Int32(nf+nd))
        cell_to_DOFs = lazy_map(Gridap.Fields.Broadcasting(reindex),get_cell_dof_ids(space))
        DOF_is_slave = fill(false,nf+nd)
        for dof in sDOF_to_dof
            DOF_is_slave[dof_to_DOF(dof,nf)] = true
        end
        DOF_to_dof = vcat(Int32(1):Int32(nf),-(Int32(1):Int32(nd)))
        return cell_to_DOFs, DOF_is_slave, DOF_to_dof
    end |> tuple_of_arrays

    sDOF_gids, mfdof_gids, mddof_gids, sDOF_to_DOF, mfdof_to_DOF, mddof_to_DOF, DOF_to_dof =
        GridapDistributed.generate_constraint_gids(cell_gids,cell_to_DOFs,DOF_is_slave,DOF_to_dof)

    # Rows sorted as the slaves of the distributed numbering, with masters as DOFs
    sDOF_to_DOFs, sDOF_to_coeffs = map(spaces_wo_constraints,
                                       sDOF_to_DOF,
                                       sDOF_to_dof,
                                       sDOF_to_dofs,
                                       sDOF_to_coeffs) do space, sDOF_to_DOF, _sDOF_to_dof, _sDOF_to_dofs, _sDOF_to_coeffs
        nf = num_free_dofs(space)
        DOF_to_row = zeros(Int32,nf+num_dirichlet_dofs(space))
        for (row,dof) in enumerate(_sDOF_to_dof)
            DOF_to_row[dof_to_DOF(dof,nf)] = row
        end
        _ptrs = _sDOF_to_dofs.ptrs
        ptrs = zeros(Int32,length(sDOF_to_DOF)+1)
        for (sDOF,DOF) in enumerate(sDOF_to_DOF)
            row = DOF_to_row[DOF]
            ptrs[sDOF+1] = _ptrs[row+1] - _ptrs[row]
        end
        Gridap.Arrays.length_to_ptrs!(ptrs)
        DOFs = Vector{Int32}(undef,ptrs[end]-1)
        coeffs = Vector{eltype(_sDOF_to_coeffs.data)}(undef,ptrs[end]-1)
        for (sDOF,DOF) in enumerate(sDOF_to_DOF)
            row = DOF_to_row[DOF]
            for (k,_k) in zip(ptrs[sDOF]:(ptrs[sDOF+1]-1),_ptrs[row]:(_ptrs[row+1]-1))
                DOFs[k] = dof_to_DOF(_sDOF_to_dofs.data[_k],nf)
                coeffs[k] = _sDOF_to_coeffs.data[_k]
            end
        end
        return Gridap.Arrays.Table(DOFs,ptrs), Gridap.Arrays.Table(coeffs,ptrs)
    end |> tuple_of_arrays

    return GridapDistributed.generate_distributed_constraints(
        sDOF_gids, mfdof_gids, mddof_gids,
        sDOF_to_DOF, mfdof_to_DOF, mddof_to_DOF, DOF_to_dof,
        sDOF_to_DOFs, sDOF_to_coeffs
    )
end

function _add_constraints(pXest_refinement_rule_type,
                          models,
                          non_conforming_glue, 
                          trian,
                          cell_gids,
                          cell_reffe,
                          spaces_wo_constraints;
                          split_own_and_ghost=false, 
                          constraint=nothing,
                          conformity=nothing,
                          kwargs...
                          )
    if (_is_conforming(non_conforming_glue) || conformity==:L2)
        spaces = spaces_wo_constraints
        gids = GridapDistributed.generate_gids(cell_gids,spaces)
    else
        sDOF_to_dof, sDOF_to_dofs, sDOF_to_coeffs = 
            _generate_local_constraints(pXest_refinement_rule_type,
                                        models,
                                        non_conforming_glue,
                                        cell_reffe,
                                        spaces_wo_constraints)
        _, gids, _, mDOF_to_dof, sDOF_to_dof, sDOF_to_mdofs, sDOF_to_coeffs, _ =
            _generate_distributed_constraints(cell_gids,
                                              spaces_wo_constraints,
                                              sDOF_to_dof,
                                              sDOF_to_dofs,
                                              sDOF_to_coeffs)
        spaces = map(spaces_wo_constraints,
                     mDOF_to_dof,
                     sDOF_to_dof,
                     sDOF_to_mdofs,
                     sDOF_to_coeffs,
                     partition(gids)) do V, mDOF_to_dof, sDOF_to_dof, sDOF_to_mdofs, sDOF_to_coeffs, ids
            FESpaceWithLinearConstraints(V, mDOF_to_dof, sDOF_to_dof, sDOF_to_mdofs, sDOF_to_coeffs;
                                         n_fmdofs=local_length(ids))
        end
    end
    vector_type = GridapDistributed._find_vector_type(spaces,gids; split_own_and_ghost=split_own_and_ghost)
    space = GridapDistributed.DistributedSingleFieldFESpace(spaces,gids,trian,vector_type)
    return GridapDistributed._add_distributed_constraint(space,cell_reffe,constraint)
end

function Gridap.FESpaces.FESpace(
            _dtrian::GridapDistributed.DistributedTriangulation{Dc,Dp,A,<:OctreeDistributedDiscreteModel{Dc,Dp}}, 
            args...; 
            kwargs...) where {Dc, Dp, A}
    model = get_background_model(_dtrian) 
    # If the triangulation covers all faces of the background model,
    # then we can simply reuse the existing local models and non_conforming_glue
    # We should still preserve the post-condition that the returned model has 
    # the INTERIOR_BOUNDARY_TAG tag on its face_labeling
    covers_all_faces = GridapDistributed._covers_all_faces(model,_dtrian)
    if covers_all_faces
        return Gridap.FESpaces.FESpace(model, args...; kwargs...)
    else
        _create_distributed_single_field_fe_space_with_trian_octree_model(_dtrian, args...; kwargs...)
    end 
end

function  _create_distributed_single_field_fe_space_with_trian_octree_model(_dtrian, reffe; kwargs...)
   model = get_background_model(_dtrian)
   trian = GridapDistributed.add_ghost_cells(_dtrian)
   cell_gids = GridapDistributed.generate_cell_gids(trian)
   models, non_conforming_glue = 
       _generate_active_models_and_non_conforming_glue(model.pXest_type,
                                                       model.pXest_refinement_rule_type,
                                                       trian,
                                                       cell_gids,
                                                       model.non_conforming_glue)
   cell_reffe = map(models) do model
       ReferenceFE(model,reffe)
   end
   _create_distributed_single_field_fe_space_with_trian_octree_model(model.pXest_refinement_rule_type,
                                                                     models,
                                                                     non_conforming_glue,
                                                                     trian,
                                                                     cell_gids,
                                                                     cell_reffe;
                                                                     kwargs...)
end 

function _create_distributed_single_field_fe_space_with_trian_octree_model(pXest_refinement_rule_type,
                                                                           models,
                                                                           non_conforming_glue,
                                                                           trian,
                                                                           cell_gids::PRange,
                                                                           cell_reffe::AbstractArray;
                                                                           split_own_and_ghost=false, 
                                                                           constraint=nothing,
                                                                           conformity=nothing,
                                                                           kwargs...)
  conf = map(cell_reffe) do cell_reffe
    Conformity(Gridap.Arrays.testitem(cell_reffe),conformity)
  end |> PArrays.getany

  # Same split as GridapDistributed: a reference FE whose change of basis needs
  # more than a rank-local view has it computed for the whole distributed model,
  # any other one is built from the local view alone.
  spaces_wo_constraints = 
    if GridapDistributed.needs_distributed_cell_bases_changes(cell_reffe,conf)
      model = GridapDistributed.DistributedDiscreteModel(models, cell_gids)
      GridapDistributed._nonlocal_spaces(model,trian,cell_reffe,conf;kwargs...)
    else
      map(models,local_views(trian),cell_reffe) do model, trian, cell_reffe
        FESpace(model,cell_reffe;trian,conformity=conf,kwargs...)
      end
    end

  return _add_constraints(pXest_refinement_rule_type,
                          models,
                          non_conforming_glue, 
                          trian,
                          cell_gids,
                          Gridap.Arrays.testitem(cell_reffe.item_ref[]), 
                          spaces_wo_constraints; 
                          split_own_and_ghost=split_own_and_ghost, 
                          constraint=constraint, 
                          conformity=conformity,
                          kwargs...)    
end

function GridapDistributed.DistributedSingleFieldFESpace(
  model::OctreeDistributedDiscreteModel, # Active model, not bg model
  trian::GridapDistributed.DistributedTriangulation,
  cell_gids::PRange, 
  cell_reffe::AbstractArray; 
  split_own_and_ghost=false, 
  constraint=nothing,
  conformity=nothing,
  kwargs...
)
  conf = map(cell_reffe) do cell_reffe
    Conformity(Gridap.Arrays.testitem(cell_reffe),conformity)
  end |> PArrays.getany

  # Same split as GridapDistributed: a reference FE whose change of basis needs
  # more than a rank-local view has it computed for the whole distributed model,
  # any other one is built from the local view alone.
  spaces_wo_constraints = 
    if GridapDistributed.needs_distributed_cell_bases_changes(cell_reffe,conf)
      GridapDistributed._nonlocal_spaces(model,trian,cell_reffe,conf;kwargs...)
    else
      map(local_views(model),local_views(trian),cell_reffe) do model, trian, cell_reffe
        FESpace(model,cell_reffe;trian,conformity=conf,kwargs...)
      end
    end

  return _add_constraints(model.pXest_refinement_rule_type,
                          local_views(model.dmodel),
                          model.non_conforming_glue, 
                          trian,
                          cell_gids,
                          Gridap.Arrays.testitem(cell_reffe.item_ref[]), 
                          spaces_wo_constraints; 
                          split_own_and_ghost=split_own_and_ghost, 
                          constraint=constraint, 
                          conformity=conformity,
                          kwargs...)
end
