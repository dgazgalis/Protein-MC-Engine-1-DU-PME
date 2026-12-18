// recip.hpp: multi-species reciprocal-space modes behind a single interface (pure TE1 DU-PME):
//   update    exact DU-PME incremental SPME update with deferred mesh refreshes
//   full      exact reference from-scratch SPME evaluation of every trial state
//   static    fixed-environment comparator (stationary + host potential + cutoff bare Coulomb)
//   sf        classic Ewald reciprocal sum with cached structure factors
//   pgp_full  precomputed-grid comparator (literal or algebraic, optional self restoration)
#pragma once

#include <complex>
#include <memory>
#include <vector>

#include "config.hpp"
#include "pme.hpp"
#include "system.hpp"

namespace dupme {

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
    long long rebuilds = 0;
    double t_rebuild = 0;
};

std::unique_ptr<Recip> make_recip(const Config& cfg, const Mesh& mesh);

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
    RecipUpdate(const Mesh& mesh, int refresh_every, int pending_age_limit, size_t pending_capacity = 8192)
        : mesh_(mesh), refresh_every_(refresh_every), age_limit_(pending_age_limit),
          pending_capacity_(pending_capacity) {}

    void initialize(const System& sys) override;
    double price(const System& sys, int sp, const Vec3* newpose, const Vec3* oldpose, int mol) override;
    void accept() override;
    bool refresh_due() const override;
    void refresh() override;
    double scratch_energy(const System& sys) const override { return pme_energy(mesh_, sys); }

    const std::vector<double>& Q() const { return Q_; }
    const std::vector<MeshCharge>& pending() const { return pending_; }
    double last_first = 0, last_own = 0, last_held = 0;

protected:
    void stage(const System& sys, int sp, const Vec3* newpose, const Vec3* oldpose);

    const Mesh& mesh_;
    int refresh_every_, age_limit_;
    size_t pending_capacity_;
    std::vector<double> Q_, phi_;
    std::vector<std::complex<double>> spec_buf_;
    std::vector<MeshCharge> pending_, staged_;
    int accepted_since_ = 0, age_ = 0;
    size_t max_staged_ = 0;
};

class RecipPgpAlgebraic : public RecipUpdate {
public:
    RecipPgpAlgebraic(const Mesh& mesh, int refresh_every, int pending_age_limit, size_t pending_capacity,
                      bool restore_self)
        : RecipUpdate(mesh, refresh_every, pending_age_limit, pending_capacity), restore_self_(restore_self) {}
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
    int M_[3];
    std::vector<Row> rows_;
    std::vector<double> coef_;
    std::vector<std::complex<double>> S_, dS_;
    mutable std::vector<std::complex<double>> ex_, ey_, ez_;
};

}  // namespace dupme
