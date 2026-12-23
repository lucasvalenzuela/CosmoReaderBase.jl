module CosmoReaderBase

import Cosmology
import Cosmology: cosmology, lookback_time, scale_factor
using CosmoParticles
import MergerTreeInterface
import MergerTreeInterface:
    first_progenitor,
    descendant,
    next_progenitor_sibling,
    get_tree,
    first_halo_in_fof,
    next_halo_in_fof,
    first_progenitor_sibling,
    prev_progenitor_sibling,
    prev_halo_in_fof,
    first_progenitors,
    first_progenitors_and_self,
    descendants,
    descendants_and_self,
    direct_progenitors,
    progenitor_siblings,
    halos_in_fof,
    nodes_in_tree,
    ColumnTree,
    main_branch,
    read_tree,
    RELATION_COLUMNS
using OrderedCollections: OrderedDict
using StaticArraysCore: SVector
using Unitful

include("cosmosims.jl")
include("particlecollections.jl")
include("halos.jl")
include("reading.jl")
include("readinghalos.jl")
include("trees.jl")
include("configutils.jl")
include("config_manager.jl")
include("testinterface.jl")

function __init__()
    Base.Experimental.register_error_hint(MethodError) do io, exc, _, _
        exc.f === test_interface &&
            isnothing(Base.get_extension(CosmoReaderBase, :CosmoReaderBaseTestExt)) &&
            print(io, "\ntest_interface is defined when Test is loaded, e.g., with `using Test`.")
    end
end

export
    # Abstract simulation
    has_tree,
    get_tree,
    get_snapshot,
    get_nearest_snapshot,
    get_first_snapshot,
    get_last_snapshot,
    snapshots,
    nsnapshots,
    cosmology,
    lookback_time,
    scale_factor,
    simulation_time,
    isperiodic,
    is_cosmological,
    boxcorners,
    boxlengths,
    particle_properties,
    particle_types,
    halo_properties,
    subhalo_properties,

    # Simulation
    CosmoSimulation,

    # Snapshot
    AbstractSnapshot,
    get_simulation,
    get_snapshotid,
    prev_snapshot,
    next_snapshot,
    has_snapdata,
    has_subdata,

    # Particle Collections
    AbstractSimulationParticleCollection,
    SimulationParticleCollection,
    Halo,
    Subhalo,

    # Halos
    Halos,
    Subhalos,

    # Halos and subhalos
    get_subhalos,
    get_halo,
    get_parent_subhalo,
    get_main_subhalo,
    is_main_subhalo,

    # Reading
    read_particles,
    read_particles!,
    read_prop,
    read_halos,
    read_subhalos,
    read_particle_ids,
    read_tree,

    # Merger tree
    has_prop,
    get_subhalo,
    get_tree_node,
    has_tree_node,
    first_progenitor,
    first_progenitor_at,
    descendant,
    descendant_at,
    next_progenitor_sibling,
    prev_progenitor_sibling,
    first_progenitor_sibling,
    first_halo_in_fof,
    next_halo_in_fof,
    prev_halo_in_fof,
    first_progenitors,
    first_progenitors_and_self,
    descendants,
    descendants_and_self,
    direct_progenitors,
    progenitor_siblings,
    halos_in_fof,
    nodes_in_tree,
    main_branch,
    ColumnTree

# interface for packages that implement simulation types
public AbstractCosmoReaderConfig,
    AbstractCosmoSimulation,
    AbstractHalo,
    AbstractHalos,
    AbstractMergerTree,
    AbstractSimulationMergerTreeNode,
    SimulationMergerTreeNode,
    SimulationColumnTree,
    tree_subhalo_identifier_columns,
    get_tree_subhalo_identifiers,
    convert_halonode_props,
    ConfigManager,
    get_config,
    get_dir,
    id_property,
    position_property,
    velocity_property,
    property_identifiers,
    get_name,
    get_id,
    simulation_time_isolated,
    read_particles_in_cuboid,
    reads_halo_particles,
    read_halo_particles,
    record_units!,
    get_units,
    get_center,
    read_prop_simunits,
    convert_halo_prop,
    convert_halonode_prop,
    convert_particle_prop!,

    # unit conversion
    AbstractSnapParams,
    SnapParams,
    convert_sim_to,
    convert_sim_to!,
    convert_to_sim,
    convert_to_sim!,
    convert_by_factor,
    convert_by_factor!,
    assert_unit_type,
    assert_pos_of_unit_type,

    # testing readers
    test_interface

end
