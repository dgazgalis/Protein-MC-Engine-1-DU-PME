// system.hpp: multi-species molecular system (rigid templates with arbitrary net charge and
// optional OpenMM 1-2/1-3/1-4 exceptions + 1-5+ intramolecular nonbonded pairs, immutable CSR
// SharedHost, per-species cell lists, exact Ewald neutralizing background U_bg, exact OpenMM
// isotropic LJ dispersion tail correction U_disp, and real-space energy terms).
#pragma once

#include <array>
#include <cstdio>
#include <memory>
#include <string>
#include <vector>

#include "common.hpp"
#include "config.hpp"

namespace dupme {

struct SiteType {
    Vec3 local;
    double q = 0, sigma = 0, eps = 0;
    std::string atom_name;
    std::string element;
};

struct IntraException {
    int i = 0, j = 0;     // 0 <= i < j < ns
    double qprod = 0.0;   // e^2 (0 for 1-2/1-3 excluded pairs, scale14 * q_i * q_j for 1-4)
    double sigma = 1.0;   // nm
    double eps = 0.0;     // kJ/mol
};

struct MolTemplate {
    std::string name = "MOL";
    std::vector<SiteType> sites;
    bool exclude_all_intra = true;          // true: TE1 mode (all pairs excluded, qprod=0, eps=0)
    std::vector<IntraException> exceptions; // used when exclude_all_intra == false
    Vec3 local_com{0, 0, 0};
    double net_charge = 0.0;

    int n() const { return static_cast<int>(sites.size()); }
    void finalize();
    /// Maximum distance of any site from the species anchor (Site0 or COM).
    double max_site_radius(PivotMode pivot) const;
    /// Bare vacuum intramolecular nonbonded energy (1-4 + 1-5+ pairs) in kJ/mol.
    /// Zero identically when exclude_all_intra == true.
    double auto_gas_energy() const;
};

/// A fixed site belonging to no mobile species (protein, ATP, Mg2+, or other held receptor atoms).
struct HostSite {
    Vec3 r;
    double q = 0, sigma = 0, eps = 0;
    std::string atom_name = "X";
    std::string res_name = "HST";
    int res_id = 1;
    char chain = 'A';
    std::string element = "C";
};

MolTemplate read_template(const std::string& path, const std::string& fallback_name = "MOL");
std::vector<HostSite> read_host(const std::string& path);
std::vector<Vec3> read_positions(const std::string& path);
void write_positions(const std::string& path, const std::vector<Vec3>& pos);

struct Box {
    Vec3 L{1, 1, 1}, invL{1, 1, 1};
    Box() = default;
    explicit Box(Vec3 l) : L(l), invL{1.0 / l.x, 1.0 / l.y, 1.0 / l.z} {}
    double volume() const { return L.x * L.y * L.z; }
    Vec3 minimg(Vec3 d) const {
        d.x -= L.x * std::nearbyint(d.x * invL.x);
        d.y -= L.y * std::nearbyint(d.y * invL.y);
        d.z -= L.z * std::nearbyint(d.z * invL.z);
        return d;
    }
};

/// Cache-friendly compact host atom stored in contiguous cell order inside SharedHost.
struct CompactHostAtom {
    double x = 0, y = 0, z = 0;
    double q = 0, hsig = 0, seps = 0;
};

/// Immutable fixed host with contiguous CSR spatial cell grid and precomputed dispersion moments.
/// Thread-safe and shareable across concurrent B-REX titration replicas via shared_ptr<const SharedHost>.
struct SharedHost {
    Box box;
    double cutoff = 1.0;
    double alpha = 0.0;
    int nc[3] = {1, 1, 1};

    std::vector<HostSite> meta;
    std::vector<Vec3> pos;
    std::vector<double> q, hsig, seps;

    // Contiguous CSR cell grid (atoms reordered by cell; zero heap pointer chasing in hot loop)
    std::vector<int> cell_off;            // size n_cells + 1
    std::vector<CompactHostAtom> atoms;   // size n_host, sorted by cell
    std::vector<int> nbr_off;             // size n_cells + 1
    std::vector<int> nbr_cells;           // flat neighbor cell indices

    double net_q = 0.0;
    double self_e = 0.0;

    // Exact OpenMM 13-moment dispersion precomputations
    std::array<double, 13> moments{};
    double disp_S_host = 0.0;       // sum_{a <= b} c(h_a, h_b)
    double disp_host_only = 0.0;    // U_disp of host alone (subtracted for OpenMM parity)

    int cell_of(Vec3 p) const;
    /// True if any host atom with eps > 0 lies within `r_cut` (minimum image) of `p`.
    bool any_lj_within(Vec3 p, double r_cut) const;

    static std::shared_ptr<const SharedHost> build(const Box& box, double cutoff, double alpha,
                                                   const std::vector<HostSite>& host);
};

class CellList {
public:
    void setup(const Box& box, double cutoff, size_t site_capacity_hint);
    int cell_of(Vec3 p) const;
    void add(int site, Vec3 p);
    void remove(int site);
    void relabel(int old_site, int new_site);
    void move(int site, Vec3 p);
    const std::vector<int>& neighbours(int cell) const { return neighbours_[cell]; }
    const std::vector<int>& members(int cell) const { return members_[cell]; }
    void clear();
    int cells_per_axis(int a) const { return nc_[a]; }

private:
    Box box_;
    int nc_[3] = {1, 1, 1};
    std::vector<std::vector<int>> members_;
    std::vector<std::vector<int>> neighbours_;
    std::vector<int> site_cell_;
};

struct PairSums {
    double lj = 0, real = 0;
    bool overlap = false;
};

struct IntraTerms {
    double excl = 0;      // -k_e q_i q_j erf(alpha r)/r for exceptions
    double e14 = 0;       // scaled 1-4 Coulomb + 1-4 LJ
    double intra_nb = 0;  // 1-5+ intramolecular erfc Coulomb + LJ
};

struct EnergyTerms {
    double lj = 0;
    double real = 0;
    double excl = 0;
    double e14 = 0;
    double intra_nb = 0;
    double disp = 0;       // exact OpenMM isotropic LJ dispersion tail correction (net of host_only)
    double self = 0;       // mobile molecules Ewald self-energy
    double host_self = 0;  // fixed host Ewald self-energy (constant during MC)
    double bg = 0;         // exact Ewald neutralizing background -k_e*pi/(2*alpha^2*V)*Q_tot^2
    double rec = 0;        // PME reciprocal mesh energy (host + all mobile molecules)

    double total() const { return lj + real + excl + e14 + intra_nb + disp + self + host_self + bg + rec; }
    double openmm_direct() const { return lj + real + excl + e14 + intra_nb + disp; }
    double openmm_recip() const { return rec + self + host_self + bg; }
};

constexpr double kOverlapDistance = 1e-6;  // nm

class System {
public:
    System(const Box& box, std::vector<MolTemplate> templates,
           std::vector<std::vector<Vec3>> initial_positions,
           const std::vector<SpeciesConfig>& sp_cfg,
           double cutoff, double alpha, bool dispersion_correction = false);

    const Box& box() const { return box_; }
    double cutoff() const { return cutoff_; }
    double alpha() const { return alpha_; }
    bool dispersion_correction() const { return dispersion_correction_; }
    int n_species() const { return static_cast<int>(sp_.size()); }

    const MolTemplate& tmpl(int sp) const { return sp_[sp].tmpl; }
    int ns(int sp) const { return sp_[sp].ns; }
    int nmol(int sp) const { return sp_[sp].nmol; }
    int n_stationary(int sp) const { return sp_[sp].n_stationary; }
    int n_mobile(int sp) const { return sp_[sp].nmol - sp_[sp].n_stationary; }
    bool mobile(int sp, int mol) const { return mol >= sp_[sp].n_stationary; }
    PivotMode pivot(int sp) const { return sp_[sp].pivot; }
    double charge(int sp, int s) const { return sp_[sp].tmpl.sites[s].q; }
    double net_charge(int sp) const { return sp_[sp].tmpl.net_charge; }
    double self_per_molecule(int sp) const { return sp_[sp].self_mol; }
    double gas_ref(int sp) const { return sp_[sp].gas_ref; }
    const std::vector<Vec3>& positions(int sp) const { return sp_[sp].pos; }
    const Vec3* pose(int sp, int mol) const {
        return sp_[sp].pos.data() + static_cast<size_t>(mol) * sp_[sp].ns;
    }

    int total_molecules() const;
    int total_mobile() const;
    Vec3 pose_origin(int sp, const Vec3* pose) const;

    /// Partition species `sp` molecules: those failing `inside(origin)` become stationary [0, n_stationary).
    template <class Pred>
    void partition_stationary(int sp, Pred inside);

    void set_host(const std::vector<HostSite>& host);
    void set_shared_host(std::shared_ptr<const SharedHost> shared);
    std::shared_ptr<const SharedHost> shared_host() const { return host_; }

    int n_host() const { return host_ ? static_cast<int>(host_->pos.size()) : 0; }
    const std::vector<Vec3>& host_positions() const;
    const std::vector<double>& host_charges() const;
    const std::vector<HostSite>& host_meta() const;
    double host_net_charge() const { return host_ ? host_->net_q : 0.0; }
    double host_self_energy() const { return host_ ? host_->self_e : 0.0; }

    /// Exact total system charge (host + all molecules) and neutralizing background energy.
    double total_charge() const { return total_q_; }
    double bg_energy() const { return bg_coeff_ * total_q_ * total_q_; }
    /// Exact delta U_bg when adding net charge `dq` (+z_s on insertion, -z_s on deletion).
    double delta_bg(double dq) const {
        if (dq == 0.0) return 0.0;
        return bg_coeff_ * (2.0 * total_q_ * dq + dq * dq);
    }

    /// Exact OpenMM isotropic LJ dispersion correction (net of constant host_only term).
    double disp_energy() const;
    /// Exact delta U_disp when changing molecule count of species `sp` by `dn` (+1 or -1).
    double delta_disp(int sp, int dn) const;

    // Real-space evaluations for a trial pose of species `sp` (exclude_mol = -1 on insertion).
    // When clash_lj_limit > 0, aborts early with out.overlap = true if LJ repulsion exceeds the limit.
    PairSums pose_vs_rest(int sp, const Vec3* pose, int exclude_mol, double clash_lj_limit = 0.0) const;
    PairSums pose_vs_molecules(int sp, const Vec3* pose, int exclude_mol, double clash_lj_limit = 0.0) const;
    PairSums pose_vs_host(int sp, const Vec3* pose, double clash_lj_limit = 0.0) const;
    double pose_bare_mobile_molecule(int sp, const Vec3* pose, int exclude_mol) const;
    IntraTerms intra_terms(int sp, const Vec3* pose) const;

    // Mutations (keep cell lists and total_q_ current).
    void replace(int sp, int mol, const Vec3* pose);
    void insert(int sp, const Vec3* pose);
    void erase_swap_last(int sp, int mol);
    /// Remove all mobile molecules of species `sp` (used for resetting sweeps).
    void clear_mobile(int sp);

    // Scratch energies (all terms except reciprocal).
    EnergyTerms terms_cells() const;
    EnergyTerms terms_brute() const;

    // Write current coordinates as a PDB MODEL block.
    void write_pdb_model(FILE* fp, int model_idx, const std::string& remark, bool include_host) const;

private:
    struct PairTable {
        int ns_a = 0, ns_b = 0;
        std::vector<double> qq, sig2, eps4;
    };
    struct SpeciesData {
        MolTemplate tmpl;
        int ns = 0;
        int nmol = 0;
        int n_stationary = 0;
        PivotMode pivot = PivotMode::Site0;
        double self_mol = 0.0;
        double gas_ref = 0.0;
        std::vector<Vec3> pos;
        CellList cells;
        // Precomputed per-site Lorentz-Berthelot halves for host interaction
        std::vector<double> kq, hsig, seps;
        // Intramolecular exception mask: -1 for normal 1-5+ pair, or index into tmpl.exceptions
        std::vector<int> excl_idx;
        // Dispersion moments & precomputed terms for this species
        std::array<double, 13> disp_moments{};
        double disp_diag = 0.0;
        double disp_vs_host = 0.0;
    };

    void rebuild_cells(int sp);
    void update_species_host_disp();
    double disp_energy_for_delta(int sp_delta, int dn) const;
    const PairTable& cross(int sa, int sb) const { return cross_[static_cast<size_t>(sa) * sp_.size() + sb]; }

    Box box_;
    double cutoff_, cutoff2_, alpha_, bg_coeff_;
    bool dispersion_correction_ = false;
    std::vector<SpeciesData> sp_;
    std::vector<PairTable> cross_;  // n_species x n_species
    std::vector<double> disp_sp_sp_;  // n_species x n_species full molecule-molecule dispersion sums

    std::shared_ptr<const SharedHost> host_;
    double total_q_ = 0.0;
};

template <class Pred>
void System::partition_stationary(int sp, Pred inside) {
    auto& S = sp_[sp];
    std::vector<Vec3> stat, mob;
    int nstat = 0;
    for (int m = 0; m < S.nmol; ++m) {
        const Vec3* p = pose(sp, m);
        const bool is_in = inside(pose_origin(sp, p));
        auto& dst = is_in ? mob : stat;
        if (!is_in) ++nstat;
        dst.insert(dst.end(), p, p + S.ns);
    }
    S.pos = stat;
    S.pos.insert(S.pos.end(), mob.begin(), mob.end());
    S.n_stationary = nstat;
    rebuild_cells(sp);
}

}  // namespace dupme
