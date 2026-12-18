// recip.hpp: multi-species reciprocal-space modes behind a single interface:
//   update    exact DU-PME incremental SPME update with:
//               - exact (2L)^3 ToeplitzSubBox refresh for spherical pockets (TE2 Claim A1)
//               - exact per-(species, mol) PendingBuffer coalescing (TE2 LR-3a)
//               - exact Patch-Toeplitz own_term & large cross_term contractions (TE2 Claim A4)
//   full      exact reference from-scratch SPME evaluation of every trial state
//   static    fixed-environment comparator (stationary + host potential + cutoff bare Coulomb)
//   sf        classic Ewald reciprocal sum with cached structure factors
//   pgp_full  precomputed-grid comparator (literal or algebraic, optional self restoration)
#pragma once

#include <array>
#include <complex>
#include <cstdint>
#include <map>
#include <memory>
#include <vector>

#include "config.hpp"
#include "pme.hpp"
#include "system.hpp"

namespace dupme {

struct SubBoxSpec {
    std::array<int, 3> n0{0, 0, 0};
    std::array<int, 3> L{0, 0, 0};
    bool valid = false;
};

/// Compute exact periodic bounding sub-box on `mesh` covering all active spherical species
/// (each expanded by its template max_site_radius + B-spline order).
SubBoxSpec subbox_for_config(const Config& cfg, const Mesh& mesh, const System& sys);

/// Multi-species pending charge difference buffer supporting exact per-(species, mol) coalescing,
/// including exact slot relabeling under System::erase_swap_last(sp, mol).
class PendingBuffer {
public:
    explicit PendingBuffer(bool coalesce = true) : coalesce_(coalesce) {}

    void clear();
    void reserve(size_t cap) { flat_.reserve(cap); }
    void set_coalesce(bool c) { coalesce_ = c; }
    bool coalesce() const { return coalesce_; }

    /// Commit an accepted move of species `sp`:
    ///   staged_new: +q charges of newpose (empty on deletion)
    ///   staged_old: -q charges of oldpose (empty on insertion)
    ///   mol: molecule slot index (for insertion, sys.nmol(sp) before sys.insert)
    ///   last: for deletion, sys.nmol(sp) - 1 before sys.erase_swap_last; -1 otherwise
    void commit(const std::vector<MeshCharge>& staged_new, const std::vector<MeshCharge>& staged_old,
                int sp, int mol, int last);

    const std::vector<MeshCharge>& flat() const { return flat_; }
    size_t size() const { return flat_.size(); }
    bool empty() const { return flat_.empty(); }
    long long coalesced_eliminations() const { return coalesced_elims_; }

private:
    struct MolEntry {
        bool has_init = false;
        std::vector<MeshCharge> init_neg;
        std::vector<MeshCharge> cur_pos;
    };
    static std::uint64_t make_key(int sp, int mol) {
        return (static_cast<std::uint64_t>(static_cast<std::uint32_t>(sp)) << 32) |
               static_cast<std::uint64_t>(static_cast<std::uint32_t>(mol));
    }
    void rebuild_flat();

    bool coalesce_ = true;
    std::map<std::uint64_t, MolEntry> by_mol_;
    std::vector<MeshCharge> retired_deleted_;
    std::vector<MeshCharge> flat_;
    long long coalesced_elims_ = 0;
};

class Recip {
public:
    virtual ~Recip() = default;
    virtual void initialize(const System& sys) = 0;
    /// Price a trial on the current (unmodified) system for species `sp`.
    /// newpose / oldpose may be null; mol is the moving/deleted molecule index or -1 for insertion.
    virtual double price(const System& sys, int sp, const Vec3* newpose, const Vec3* oldpose, int mol) = 0;
    virtual void accept() = 0;
    virtual bool refresh_due() const { return false; }
    virtual void refresh() {}
    virtual double scratch_energy(const System& sys) const = 0;

    long long refreshes = 0;
    size_t max_pending = 0;
    long long coalesced_eliminations = 0;
    bool subbox_active = false;
    std::array<int, 3> subbox_L{0, 0, 0};
    std::array<int, 3> subbox_P{0, 0, 0};
    long long rebuilds = 0;
    double t_rebuild = 0;
};

std::unique_ptr<Recip> make_recip(const Config& cfg, const Mesh& mesh, const System& sys);

double pme_energy(const Mesh& mesh, const System& sys);
void deposit_host(const Mesh& mesh, const System& sys, std::vector<double>& Q);
void deposit_all_molecules(const Mesh& mesh, const System& sys, std::vector<double>& Q,
                           int exclude_sp = -1, int exclude_mol = -1);

class RecipFull : public Recip {
public:
    explicit RecipFull(const Mesh& mesh) : mesh_(mesh) {}
    void initialize(const System& sys) override;
    double price(const System& sys, int sp, const Vec3* newpose, const Vec3* oldpose, int mol) override;
    void accept() override { current_ = trial_; }
    double scratch_energy(const System& sys) const override { return pme_energy(mesh_, sys); }

private:
    const Mesh& mesh_;
    double current_ = 0, trial_ = 0;
    std::vector<double> Q_;
    std::vector<std::complex<double>> spec_buf_;
};

class RecipUpdate : public Recip {
public:
    RecipUpdate(const Mesh& mesh, int refresh_every, int pending_age_limit, size_t pending_capacity = 8192,
                bool coalesce_pending = true, bool patch_toeplitz = true, int patch_toeplitz_min_sites = 16,
                SubBoxSpec subbox_spec = {})
        : mesh_(mesh),
          refresh_every_(refresh_every),
          age_limit_(pending_age_limit),
          pending_capacity_(pending_capacity),
          patch_toeplitz_(patch_toeplitz),
          patch_min_sites_(patch_toeplitz_min_sites),
          subbox_spec_(subbox_spec),
          pending_(coalesce_pending),
          patch_(mesh) {
        if (subbox_spec_.valid) {
            auto sb = std::make_unique<ToeplitzSubBox>(mesh_, subbox_spec_.L);
            if (sb->is_reduced()) {
                subbox_ = std::move(sb);
                subbox_active = true;
                subbox_L = subbox_->L();
                subbox_P = subbox_->P();
            }
        }
        if (!subbox_active) {
            subbox_L = mesh_.points();
            subbox_P = mesh_.points();
        }
    }

    void initialize(const System& sys) override;
    double price(const System& sys, int sp, const Vec3* newpose, const Vec3* oldpose, int mol) override;
    void accept() override;
    bool refresh_due() const override;
    void refresh() override;
    double scratch_energy(const System& sys) const override { return pme_energy(mesh_, sys); }

    const std::vector<double>& Q() const { return Q_; }
    const std::vector<MeshCharge>& pending() const { return pending_.flat(); }
    const ToeplitzSubBox* subbox() const { return subbox_.get(); }
    double last_first = 0, last_own = 0, last_held = 0;

protected:
    void stage(const System& sys, int sp, const Vec3* newpose, const Vec3* oldpose, int mol);

    const Mesh& mesh_;
    int refresh_every_, age_limit_;
    size_t pending_capacity_;
    bool patch_toeplitz_;
    int patch_min_sites_;
    SubBoxSpec subbox_spec_;
    std::unique_ptr<ToeplitzSubBox> subbox_;
    std::vector<double> Q_, phi_;
    std::vector<std::complex<double>> spec_buf_;
    PendingBuffer pending_;
    PatchToeplitz patch_;
    std::vector<MeshCharge> staged_, staged_new_, staged_old_;
    int staged_sp_ = 0, staged_mol_ = -1, staged_last_ = -1;
    int accepted_since_ = 0, age_ = 0;
    size_t max_staged_ = 0;
};

class RecipPgpAlgebraic : public RecipUpdate {
public:
    RecipPgpAlgebraic(const Mesh& mesh, int refresh_every, int pending_age_limit, size_t pending_capacity,
                      bool restore_self, bool coalesce_pending = true)
        : RecipUpdate(mesh, refresh_every, pending_age_limit, pending_capacity, coalesce_pending, false, 16, {}),
          restore_self_(restore_self) {}
    double price(const System& sys, int sp, const Vec3* newpose, const Vec3* oldpose, int mol) override;

private:
    bool restore_self_;
    std::vector<MeshCharge> own_new_, own_old_;
};

class RecipPgpLiteral : public Recip {
public:
    RecipPgpLiteral(const Mesh& mesh, bool restore_self) : mesh_(mesh), restore_self_(restore_self) {}
    void initialize(const System& sys) override;
    double price(const System& sys, int sp, const Vec3* newpose, const Vec3* oldpose, int mol) override;
    void accept() override { tag_sp_ = kInvalid; tag_mol_ = kInvalid; }
    double scratch_energy(const System& sys) const override { return pme_energy(mesh_, sys); }
    void rebuild(const System& sys, int exclude_sp, int exclude_mol);
    void invalidate() { tag_sp_ = kInvalid; tag_mol_ = kInvalid; }

    static constexpr int kInvalid = -2;

private:
    const Mesh& mesh_;
    bool restore_self_;
    int tag_sp_ = kInvalid, tag_mol_ = kInvalid;
    std::vector<double> Q_, phi_;
    std::vector<std::complex<double>> spec_buf_;
    std::vector<MeshCharge> staged_, own_new_, own_old_;
};

class RecipStatic : public Recip {
public:
    RecipStatic(const Mesh& mesh, bool restore_self) : mesh_(mesh), restore_self_(restore_self) {}
    const std::vector<double>& phi_static() const { return phi_static_; }
    void initialize(const System& sys) override;
    double price(const System& sys, int sp, const Vec3* newpose, const Vec3* oldpose, int mol) override;
    void accept() override {}
    double scratch_energy(const System& sys) const override { return pme_energy(mesh_, sys); }

private:
    const Mesh& mesh_;
    bool restore_self_;
    std::vector<double> phi_static_;
    std::vector<std::complex<double>> spec_buf_;
    std::vector<MeshCharge> staged_, own_new_, own_old_;
};

class RecipSF : public Recip {
public:
    RecipSF(Vec3 box, double alpha, double tol);
    void initialize(const System& sys) override;
    double price(const System& sys, int sp, const Vec3* newpose, const Vec3* oldpose, int mol) override;
    void accept() override;
    double scratch_energy(const System& sys) const override;
    size_t vectors() const { return coef_.size(); }

private:
    struct Row {
        int mx, my, lo, hi;
        size_t start;
    };
    void add_site(Vec3 r, double q, std::complex<double>* S) const;

    Vec3 box_;
    double alpha_;
    int M_[3];
    std::vector<Row> rows_;
    std::vector<double> coef_;
    std::vector<std::complex<double>> S_, dS_;
    mutable std::vector<std::complex<double>> ex_, ey_, ez_;
};

}  // namespace dupme
