// engine.hpp: multi-species GCMC/NVT engine with exact fixed-host cavity bias, OpenDX occupancy
// grid, SACP sweep runner, shared-memory parallel equilibrium B-titration (with B-REX), and CLI.
#pragma once

#include <array>
#include <cstdio>
#include <memory>
#include <string>
#include <vector>

#include "config.hpp"
#include "pme.hpp"
#include "recip.hpp"
#include "rng.hpp"
#include "system.hpp"

namespace dupme {

enum class MoveKind { Insertion = 0, Deletion = 1, Translation = 2, Rotation = 3 };
const char* kind_name(MoveKind k);

/// Every step draws 10 uniforms before energy evaluation:
/// [0] (species, move kind), [1] molecule, [2..4] position/translation/rotation,
/// [5..7] quaternion, [8] acceptance, [9] cavity-bias voxel selection.
constexpr int kDrawsPerStep = 10;

struct Proposal {
    int sp = 0;
    MoveKind kind = MoveKind::Translation;
    int mol = -1;
    bool possible = true;
    bool saturated = false;
    bool has_new = false, has_old = false;
    std::vector<Vec3> newpose, oldpose;
    double u_acc = 0;
};

struct StepResult {
    int sp = 0;
    MoveKind kind = MoveKind::Translation;
    bool accepted = false;
    bool saturated = false;
    int n_after = 0;   // mobile count of species `sp` after step
    double dU = 0, dU_rec = 0, dU_real = 0, dU_lj = 0, dU_bg = 0;
};

/// Exact fixed-host cavity-bias voxel sampler for a single species (immutable and shareable across replicas).
/// Every voxel overlapping the GCMC region has strictly positive weight w_i > 0 (1.0 in open cavity,
/// cavity_min_weight inside the fixed host's steric core). Exact Metropolis-Hastings reweighting:
///   insertion factor = (total_W * vox_vol) / (V_region * w(o))
///   deletion  factor = (V_region * w(o)) / (total_W * vox_vol)
struct CavityGrid {
    Box box;
    RegionKind region = RegionKind::Box;
    Vec3 center{0, 0, 0};
    double radius = 0.0;
    std::array<int, 3> n{1, 1, 1};
    Vec3 h{0.075, 0.075, 0.075};
    Vec3 half_span{0, 0, 0};
    double vox_vol = 0.0;
    double total_W = 0.0;
    double eff_volume = 0.0;          // total_W * vox_vol
    double open_fraction = 1.0;       // fraction of region-touching voxels classified as open cavity
    std::vector<double> weights;      // flat n[0]*n[1]*n[2]
    std::vector<int> active_idx;      // flat voxel indices with weight > 0
    std::vector<double> active_cdf;   // cumulative sum of weights over active_idx

    /// Sample an origin inside the voxel grid from u_vox, ux, uy, uz in [0, 1).
    /// Returns false if the sampled point falls outside the sphere boundary (null proposal).
    bool sample(double u_vox, double ux, double uy, double uz, Vec3& out_origin) const;

    /// Exact voxel weight w(origin) for any point inside the region.
    double weight_of(Vec3 origin) const;

    static std::shared_ptr<const CavityGrid> build(const Box& box, const SpeciesConfig& sc,
                                                   const SharedHost& host, double spacing,
                                                   double core_radius, double min_weight);
};

/// Immutable resources shared across replicas in titration or sweeps in SACP.
struct SharedResources {
    std::vector<MolTemplate> templates;
    std::vector<std::vector<Vec3>> initial_positions;
    std::shared_ptr<const SharedHost> host;
    std::shared_ptr<const Mesh> mesh;
    std::vector<std::shared_ptr<const CavityGrid>> cavities;
};

class OccupancyGrid {
public:
    OccupancyGrid() = default;
    OccupancyGrid(Vec3 box, Vec3 origin, Vec3 extent, double spacing);

    void accumulate(Vec3 pos);
    void next_frame() { ++n_frames_; }
    void write_dx(const std::string& path, const std::string& label) const;
    bool active() const { return !counts_.empty(); }

private:
    Vec3 box_{0, 0, 0}, origin_{0, 0, 0};
    double spacing_ = 0.05;
    int n_[3] = {0, 0, 0};
    std::vector<double> counts_;
    long long n_frames_ = 0;
};

class Engine {
public:
    Engine(const Config& cfg, std::vector<MolTemplate> templates,
           std::vector<std::vector<Vec3>> positions, bool compute_energy = true,
           const std::vector<HostSite>& host = {});

    Engine(const Config& cfg, const SharedResources& shared, bool compute_energy = true);

    Engine(const Engine&) = delete;
    Engine& operator=(const Engine&) = delete;
    Engine(Engine&&) = delete;

    Proposal propose(const double* u) const;
    StepResult step(const Proposal& p);
    void draw(Xoshiro256& rng, double* u) const;

    bool in_region(int sp, Vec3 p) const;
    int n_region(int sp = 0) const { return sys.n_mobile(sp); }

    double species_B(int sp) const { return species_B_[sp]; }
    double species_B_ref(int sp) const {
        return species_B_[sp] - cfg.species[sp].volume_offset(cfg.box, cfg.v_ref);
    }
    void set_species_B(int sp, double B) { species_B_[sp] = B; }
    void set_species_B_ref(int sp, double B_ref) {
        species_B_[sp] = B_ref + cfg.species[sp].volume_offset(cfg.box, cfg.v_ref);
    }

    bool cavity_bias_active(int sp) const { return sp >= 0 && sp < static_cast<int>(cavities_.size()) && cavities_[sp] != nullptr; }
    const CavityGrid* cavity_grid(int sp) const { return cavity_bias_active(sp) ? cavities_[sp].get() : nullptr; }

    /// Clear mobile molecules of species `sp` and rebuild reciprocal caches and running energy.
    void reset_species_empty(int sp);

    EnergyTerms scratch_pme() const;
    EnergyTerms scratch_mode() const;

    Config cfg;
    System sys;
    std::shared_ptr<const Mesh> mesh_ptr;
    const Mesh& mesh;
    std::unique_ptr<Recip> recip;
    EnergyTerms U;
    double beta;
    double t_rec = 0, t_refresh = 0;
    long long n_priced = 0;
    long long n_clash_rejected = 0;

private:
    void finish_init(bool compute_energy);
    void wrap(int sp, std::vector<Vec3>& pose) const;
    std::vector<double> species_B_;
    std::vector<std::shared_ptr<const CavityGrid>> cavities_;
};

/// Result summary from in-memory titration execution (also used by selftest).
struct TitrationResult {
    std::vector<double> rung_B;
    std::vector<double> rung_Bref;
    std::vector<double> mean_N;
    std::vector<double> se_N;
    std::vector<double> var_N;
    std::vector<double> se_B;
    std::vector<long long> acc_ins;
    std::vector<long long> acc_del;
    std::vector<long long> sat_cnt;
    std::vector<double> swap_rates;
    bool langmuir_ok = false;
    double b_ref_half = 0.0;
    double max_drift_U = 0.0;
    double wall_s = 0.0;
    size_t threads_used = 1;
};

SharedResources build_shared_resources(const Config& cfg, std::vector<MolTemplate> templates,
                                       std::vector<std::vector<Vec3>> positions,
                                       const std::vector<HostSite>& host);
SharedResources load_shared_resources(const Config& cfg);
TitrationResult run_titration(const Config& cfg, const SharedResources& shared);

std::unique_ptr<Engine> load_engine(const Config& cfg, bool compute_energy = true);
int energy_command(const Config& cfg);
int run_command(const Config& cfg);
int sacp_command(const Config& cfg);
int titration_command(const Config& cfg);
int bench_command(const Config& cfg);
int selftest_command();

std::string terms_json(const EnergyTerms& t, int nmol_total);

}  // namespace dupme
