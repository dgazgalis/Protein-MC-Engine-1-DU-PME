// config.hpp: run, SACP, and titration configuration parsed from plain "key = value" files
// with optional "[species NAME]" blocks (fully backward-compatible with TE1 configs).
#pragma once

#include <array>
#include <string>
#include <vector>

#include "common.hpp"

namespace dupme {

enum class RecipMode { Full, Update, Static, SF, PgpFull };
enum class RegionKind { Box, Sphere };
enum class PivotMode { Site0, COM };
enum class BAxis { Ref, Adams };
enum class SacpDirection { Down, Up, Both };

struct SpeciesConfig {
    std::string name = "MOL";
    std::string template_file;
    std::string positions_file;
    std::string final_positions;

    RegionKind region = RegionKind::Box;
    Vec3 sphere_center{0, 0, 0};
    double sphere_radius = 0.0;

    bool has_B_ref = false;
    double B_ref = 0.0;          // reservoir chemical potential on V_ref axis (kT)
    double B = 0.0;              // Adams B = B_ref + ln(V_region / V_ref)

    std::array<double, 4> move_weights{1, 1, 2, 2};  // ins, del, trans, rot
    double max_translation = 0.015;                  // nm
    double max_rotation_deg = 15.0;                  // degrees
    int max_molecules = 0;                           // 0 = unlimited; >0 = hard cap in region

    PivotMode pivot = PivotMode::Site0;
    bool pivot_explicit = false;

    bool gas_ref_auto = true;
    double gas_reference = 0.0;  // kJ/mol subtracted on insertion / added on deletion

    double region_volume(Vec3 box) const {
        if (region == RegionKind::Box) return box.x * box.y * box.z;
        return (4.0 / 3.0) * kPi * sphere_radius * sphere_radius * sphere_radius;
    }
    double volume_offset(Vec3 box, double v_ref) const {
        return std::log(region_volume(box) / v_ref);
    }
    double effective_B(Vec3 box, double v_ref) const {
        return has_B_ref ? (B_ref + volume_offset(box, v_ref)) : B;
    }
    double effective_B_ref(Vec3 box, double v_ref) const {
        return has_B_ref ? B_ref : (B - volume_offset(box, v_ref));
    }
    double total_move_weight() const {
        return move_weights[0] + move_weights[1] + move_weights[2] + move_weights[3];
    }
};

struct Config {
    Vec3 box{0, 0, 0};
    double temperature = 298.0;
    double cutoff = 1.0;
    double alpha = 0.0;
    std::array<int, 3> mesh{32, 32, 32};
    int order = 5;
    double v_ref = kVRefStandard;

    RecipMode recip_mode = RecipMode::Update;
    std::string recip_mode_name = "update";
    int refresh_every = 8;
    int pending_age_limit = 32;
    size_t pending_capacity = 8192;
    bool use_subbox = true;               // auto-enable exact (2L)^3 ToeplitzSubBox for spherical pockets
    bool coalesce_pending = true;         // exact per-molecule pending state coalescing
    bool patch_toeplitz = true;           // exact Patch-Toeplitz own_term / large cross_term
    int patch_toeplitz_min_sites = 16;    // switch own_term to PatchToeplitz at >= this many staged charges
    bool static_restore_self = false;
    bool pgp_full_restore_self = false;
    bool pgp_full_literal = true;
    double sf_tol = 1e-8;

    // Physics / sampling accelerators (exact detailed balance)
    bool dispersion_correction = false;   // OpenMM exact analytical isotropic LJ tail correction
    bool cavity_bias = true;              // exact fixed-host cavity-biased insertion sampling (when host non-empty)
    double cavity_grid_spacing = 0.075;   // nm
    double cavity_core_radius = 0.18;     // nm (voxels closer than this to a host LJ atom get cavity_min_weight)
    double cavity_min_weight = 0.01;      // strictly positive weight inside host core (ergodic & exact)

    // Multi-species definitions (at least 1 after read_config).
    std::vector<SpeciesConfig> species;

    // Fixed host sites (protein + ATP + Mg2+, etc.)
    std::string host_file;
    std::string host_pdb;

    // Standard `run` parameters
    long long steps = 0;
    long long equilibration_steps = 0;
    unsigned long long seed = 1;
    std::string summary_file;
    std::string moves_log;
    long long moves_log_max_steps = -1;
    std::string final_positions;  // single-species shortcut / species 0 final positions
    std::string trace_file;
    long long trace_every = 1000;

    // Trajectory & 3D occupancy grid outputs
    std::string pdb_file;
    long long pdb_every = 0;       // 0 = disabled
    bool pdb_include_host = false;
    bool pdb_all_steps = false;    // true: emit PDB every pdb_every global steps (incl. load & equil)
    std::string grid_dx;
    double grid_spacing = 0.05;    // nm (0.5 A)
    std::string grid_species;      // empty => sacp_species (or species 0)

    // SACP / Titration parameters
    std::string sacp_species;      // species name or integer index (default "0")
    BAxis sacp_b_axis = BAxis::Ref;
    double sacp_b_start = 0.0;
    double sacp_b_end = -40.0;
    double sacp_b_step = 2.0;
    std::vector<double> sacp_b_ladder;
    SacpDirection sacp_direction = SacpDirection::Down;
    int sacp_replicates = 1;
    long long sacp_load_steps = 0;         // optional opening load phase at first B before windows
    long long sacp_steps_per_window = 20000;
    long long sacp_equil_per_window = 10000;
    int sacp_blocks = 8;
    std::string windows_csv;
    long long rex_every = 0;       // titration replica-exchange interval (0 = disabled)
    int titration_threads = 0;     // 0 = auto (min(R, hardware_concurrency)); 1 = serial

    int resolve_species_index(const std::string& spec) const;
};

Config read_config(const std::string& path);
RecipMode parse_recip_mode(const std::string& s);

}  // namespace dupme
