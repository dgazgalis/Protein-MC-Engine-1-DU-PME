// engine.hpp: multi-species GCMC/NVT engine, OpenDX occupancy grid, SACP sweep runner,
// equilibrium B-titration (with optional B-replica exchange), and CLI subcommands.
#pragma once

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

/// Every step draws 9 uniforms before energy evaluation (matches TE1 layout):
/// [0] (species, move kind), [1] molecule, [2..7] proposal numbers, [8] acceptance.
constexpr int kDrawsPerStep = 9;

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

    /// Clear mobile molecules of species `sp` and rebuild reciprocal caches and running energy.
    void reset_species_empty(int sp);

    EnergyTerms scratch_pme() const;
    EnergyTerms scratch_mode() const;

    Config cfg;
    System sys;
    Mesh mesh;
    std::unique_ptr<Recip> recip;
    EnergyTerms U;
    double beta;
    double t_rec = 0, t_refresh = 0;
    long long n_priced = 0;

private:
    void wrap(int sp, std::vector<Vec3>& pose) const;
    std::vector<double> species_B_;
};

std::unique_ptr<Engine> load_engine(const Config& cfg, bool compute_energy = true);
int energy_command(const Config& cfg);
int run_command(const Config& cfg);
int sacp_command(const Config& cfg);
int titration_command(const Config& cfg);
int bench_command(const Config& cfg);
int selftest_command();

std::string terms_json(const EnergyTerms& t, int nmol_total);

}  // namespace dupme
