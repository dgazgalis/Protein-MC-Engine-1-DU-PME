// recip.cpp: multi-species implementations of pure TE1 DU-PME and comparator reciprocal-space modes.
#include "recip.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>

namespace dupme {

void deposit_host(const Mesh& mesh, const System& sys, std::vector<double>& Q) {
    const auto& r = sys.host_positions();
    const auto& q = sys.host_charges();
    for (size_t i = 0; i < r.size(); ++i)
        if (q[i] != 0.0) mesh.deposit(mesh.stencil(r[i]), q[i], Q);
}

void deposit_all_molecules(const Mesh& mesh, const System& sys, std::vector<double>& Q,
                           int exclude_sp, int exclude_mol) {
    for (int sp = 0; sp < sys.n_species(); ++sp) {
        const int ns = sys.ns(sp);
        for (int m = 0; m < sys.nmol(sp); ++m) {
            if (sp == exclude_sp && m == exclude_mol) continue;
            const Vec3* p = sys.pose(sp, m);
            for (int s = 0; s < ns; ++s) {
                const double q = sys.charge(sp, s);
                if (q != 0.0) mesh.deposit(mesh.stencil(p[s]), q, Q);
            }
        }
    }
}

double pme_energy(const Mesh& mesh, const System& sys) {
    std::vector<double> Q(mesh.size(), 0.0);
    deposit_all_molecules(mesh, sys, Q);
    deposit_host(mesh, sys, Q);
    return mesh.energy(Q);
}

std::unique_ptr<Recip> make_recip(const Config& cfg, const Mesh& mesh) {
    switch (cfg.recip_mode) {
        case RecipMode::Full: return std::make_unique<RecipFull>(mesh);
        case RecipMode::Update:
            return std::make_unique<RecipUpdate>(mesh, cfg.refresh_every, cfg.pending_age_limit, cfg.pending_capacity);
        case RecipMode::Static: return std::make_unique<RecipStatic>(mesh, cfg.static_restore_self);
        case RecipMode::SF: return std::make_unique<RecipSF>(cfg.box, cfg.alpha, cfg.sf_tol);
        case RecipMode::PgpFull:
            if (cfg.pgp_full_literal) return std::make_unique<RecipPgpLiteral>(mesh, cfg.pgp_full_restore_self);
            return std::make_unique<RecipPgpAlgebraic>(mesh, cfg.refresh_every, cfg.pending_age_limit,
                                                       cfg.pending_capacity, cfg.pgp_full_restore_self);
    }
    throw std::runtime_error("bad recip mode");
}

namespace {
void stage_charges(const Mesh& mesh, const System& sys, int sp, const Vec3* newpose, const Vec3* oldpose,
                   std::vector<MeshCharge>& out) {
    out.clear();
    const int ns = sys.ns(sp);
    if (newpose)
        for (int s = 0; s < ns; ++s) {
            const double q = sys.charge(sp, s);
            if (q != 0.0) out.push_back({mesh.stencil(newpose[s]), q});
        }
    if (oldpose)
        for (int s = 0; s < ns; ++s) {
            const double q = sys.charge(sp, s);
            if (q != 0.0) out.push_back({mesh.stencil(oldpose[s]), -q});
        }
}

double own_term(const Mesh& mesh, const std::vector<MeshCharge>& st) {
    double own = 0.0;
    for (size_t a = 0; a < st.size(); ++a) {
        own += 0.5 * st[a].q * st[a].q * mesh.pair_unit(st[a].s, st[a].s);
        for (size_t b = a + 1; b < st.size(); ++b) own += st[a].q * st[b].q * mesh.pair_unit(st[a].s, st[b].s);
    }
    return own;
}

size_t count_new(const System& sys, int sp, const Vec3* newpose) {
    size_t n = 0;
    if (newpose)
        for (int s = 0; s < sys.ns(sp); ++s) n += (sys.charge(sp, s) != 0.0);
    return n;
}
}  // namespace

// ------------------------------------------------------------------ full
void RecipFull::initialize(const System& sys) {
    Q_.assign(mesh_.size(), 0.0);
    deposit_all_molecules(mesh_, sys, Q_);
    deposit_host(mesh_, sys, Q_);
    current_ = mesh_.energy(Q_, spec_buf_);
}

double RecipFull::price(const System& sys, int sp, const Vec3* newpose, const Vec3* /*oldpose*/, int mol) {
    std::fill(Q_.begin(), Q_.end(), 0.0);
    deposit_host(mesh_, sys, Q_);
    deposit_all_molecules(mesh_, sys, Q_, sp, mol);
    if (newpose) {
        const int ns = sys.ns(sp);
        for (int s = 0; s < ns; ++s) {
            const double q = sys.charge(sp, s);
            if (q != 0.0) mesh_.deposit(mesh_.stencil(newpose[s]), q, Q_);
        }
    }
    trial_ = mesh_.energy(Q_, spec_buf_);
    return trial_ - current_;
}

// ------------------------------------------------------------------ update (pure TE1 DU-PME)
void RecipUpdate::initialize(const System& sys) {
    Q_.assign(mesh_.size(), 0.0);
    deposit_all_molecules(mesh_, sys, Q_);
    deposit_host(mesh_, sys, Q_);
    mesh_.potential(Q_, phi_, spec_buf_);
    size_t max_charged = 0;
    for (int sp = 0; sp < sys.n_species(); ++sp) {
        size_t charged = 0;
        for (int s = 0; s < sys.ns(sp); ++s) charged += (sys.charge(sp, s) != 0.0);
        max_charged = std::max(max_charged, charged);
    }
    max_staged_ = 2 * max_charged;
    if (pending_capacity_ < 4 * max_staged_ + 64) pending_capacity_ = 4 * max_staged_ + 64;
    pending_.clear();
    pending_.reserve(pending_capacity_);
    accepted_since_ = 0;
    age_ = 0;
}

void RecipUpdate::stage(const System& sys, int sp, const Vec3* newpose, const Vec3* oldpose) {
    stage_charges(mesh_, sys, sp, newpose, oldpose, staged_);
}

double RecipUpdate::price(const System& sys, int sp, const Vec3* newpose, const Vec3* oldpose, int /*mol*/) {
    stage(sys, sp, newpose, oldpose);
    double first = 0.0;
    for (const auto& c : staged_) first += c.q * mesh_.charge_unit(c.s, phi_);
    const double own = own_term(mesh_, staged_);
    double held = 0.0;
    if (!pending_.empty()) {
        ++age_;
        for (const auto& c : staged_) {
            double h = 0.0;
            for (const auto& p : pending_) h += p.q * mesh_.pair_unit(c.s, p.s);
            held += c.q * h;
        }
    }
    last_first = first;
    last_own = own;
    last_held = held;
    return first + own + held;
}

void RecipUpdate::accept() {
    pending_.insert(pending_.end(), staged_.begin(), staged_.end());
    max_pending = std::max(max_pending, pending_.size());
    ++accepted_since_;
}

bool RecipUpdate::refresh_due() const {
    if (pending_.empty()) return false;
    if (accepted_since_ >= refresh_every_) return true;
    if (age_limit_ > 0 && age_ >= age_limit_) return true;
    return pending_.size() + max_staged_ > pending_capacity_;
}

void RecipUpdate::refresh() {
    if (pending_.empty()) return;
    for (const auto& p : pending_) mesh_.deposit(p.s, p.q, Q_);
    mesh_.potential(Q_, phi_, spec_buf_);
    pending_.clear();
    accepted_since_ = 0;
    age_ = 0;
    ++refreshes;
}

// ------------------------------------------------------------------ pgp_full
double RecipPgpAlgebraic::price(const System& sys, int sp, const Vec3* newpose, const Vec3* oldpose, int /*mol*/) {
    stage(sys, sp, newpose, oldpose);
    const size_t n_new = count_new(sys, sp, newpose);
    double cross = 0.0;
    for (const auto& c : staged_) cross += c.q * mesh_.charge_unit(c.s, phi_);
    if (!pending_.empty()) {
        ++age_;
        for (const auto& c : staged_) {
            double h = 0.0;
            for (const auto& p : pending_) h += p.q * mesh_.pair_unit(c.s, p.s);
            cross += c.q * h;
        }
    }
    for (const auto& c : staged_) {
        double h = 0.0;
        for (size_t o = n_new; o < staged_.size(); ++o) h -= staged_[o].q * mesh_.pair_unit(c.s, staged_[o].s);
        cross -= c.q * h;
    }
    if (restore_self_) {
        own_new_.assign(staged_.begin(), staged_.begin() + n_new);
        own_old_.assign(staged_.begin() + n_new, staged_.end());
        cross += own_term(mesh_, own_new_) - own_term(mesh_, own_old_);
    }
    return cross;
}

void RecipPgpLiteral::initialize(const System& sys) {
    Q_.assign(mesh_.size(), 0.0);
    tag_sp_ = kInvalid;
    tag_mol_ = kInvalid;
    rebuild(sys, -1, -1);
    rebuilds = 0;
    t_rebuild = 0;
}

void RecipPgpLiteral::rebuild(const System& sys, int exclude_sp, int exclude_mol) {
    const auto t0 = std::chrono::steady_clock::now();
    std::fill(Q_.begin(), Q_.end(), 0.0);
    deposit_host(mesh_, sys, Q_);
    deposit_all_molecules(mesh_, sys, Q_, exclude_sp, exclude_mol);
    mesh_.potential(Q_, phi_, spec_buf_);
    tag_sp_ = exclude_sp;
    tag_mol_ = exclude_mol;
    ++rebuilds;
    t_rebuild += std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}

double RecipPgpLiteral::price(const System& sys, int sp, const Vec3* newpose, const Vec3* oldpose, int mol) {
    const int need_sp = oldpose ? sp : -1;
    const int need_mol = oldpose ? mol : -1;
    if (tag_sp_ != need_sp || tag_mol_ != need_mol) rebuild(sys, need_sp, need_mol);
    stage_charges(mesh_, sys, sp, newpose, oldpose, staged_);
    double cross = 0.0;
    for (const auto& c : staged_) cross += c.q * mesh_.charge_unit(c.s, phi_);
    if (restore_self_) {
        const size_t n_new = count_new(sys, sp, newpose);
        own_new_.assign(staged_.begin(), staged_.begin() + n_new);
        own_old_.assign(staged_.begin() + n_new, staged_.end());
        cross += own_term(mesh_, own_new_) - own_term(mesh_, own_old_);
    }
    return cross;
}

// ------------------------------------------------------------------ static
void RecipStatic::initialize(const System& sys) {
    std::vector<double> Q(mesh_.size(), 0.0);
    deposit_host(mesh_, sys, Q);
    for (int sp = 0; sp < sys.n_species(); ++sp) {
        const int ns = sys.ns(sp);
        for (int m = 0; m < sys.n_stationary(sp); ++m) {
            const Vec3* p = sys.pose(sp, m);
            for (int s = 0; s < ns; ++s) {
                const double q = sys.charge(sp, s);
                if (q != 0.0) mesh_.deposit(mesh_.stencil(p[s]), q, Q);
            }
        }
    }
    mesh_.potential(Q, phi_static_, spec_buf_);
}

double RecipStatic::price(const System& sys, int sp, const Vec3* newpose, const Vec3* oldpose, int mol) {
    stage_charges(mesh_, sys, sp, newpose, oldpose, staged_);
    double cross = 0.0;
    for (const auto& c : staged_) cross += c.q * mesh_.charge_unit(c.s, phi_static_);
    if (restore_self_) {
        const size_t n_new = count_new(sys, sp, newpose);
        own_new_.assign(staged_.begin(), staged_.begin() + n_new);
        own_old_.assign(staged_.begin() + n_new, staged_.end());
        cross += own_term(mesh_, own_new_) - own_term(mesh_, own_old_);
    }
    double bare = 0.0;
    if (newpose) bare += sys.pose_bare_mobile_molecule(sp, newpose, mol);
    if (oldpose) bare -= sys.pose_bare_mobile_molecule(sp, oldpose, mol);
    return cross + bare;
}

// ------------------------------------------------------------------ structure factors
RecipSF::RecipSF(Vec3 box, double alpha, double tol) : box_(box) {
    require(tol > 0 && tol < 1, "sf_tol must be in (0, 1)");
    const double hmax = alpha * std::sqrt(-std::log(tol)) / kPi;
    for (int a = 0; a < 3; ++a) M_[a] = static_cast<int>(std::floor(hmax * box[a]));
    const double V = box.x * box.y * box.z;
    auto factor = [&](int mx, int my, int mz) {
        const double hx = mx / box.x, hy = my / box.y, hz = mz / box.z;
        const double h2 = hx * hx + hy * hy + hz * hz;
        return std::make_pair(std::exp(-kPi * kPi * h2 / (alpha * alpha)), h2);
    };
    for (int mx = 0; mx <= M_[0]; ++mx)
        for (int my = (mx == 0 ? 0 : -M_[1]); my <= M_[1]; ++my) {
            const int lo_allowed = (mx == 0 && my == 0) ? 1 : -M_[2];
            Row row{mx, my, 0, -1, coef_.size()};
            bool any = false;
            for (int mz = lo_allowed; mz <= M_[2]; ++mz) {
                const auto f = factor(mx, my, mz);
                if (f.first < tol) continue;
                if (!any) row.lo = mz;
                require(!any || mz == row.hi + 1, "sf: non-contiguous row");
                row.hi = mz;
                any = true;
                coef_.push_back(kCoulomb / (kPi * V) * f.first / f.second);
            }
            if (any) rows_.push_back(row);
        }
    S_.assign(coef_.size(), 0.0);
    dS_.assign(coef_.size(), 0.0);
    ex_.resize(M_[0] + 1);
    ey_.resize(2 * M_[1] + 1);
    ez_.resize(2 * M_[2] + 1);
}

void RecipSF::add_site(Vec3 r, double q, std::complex<double>* S) const {
    const double tx = 2.0 * kPi * r.x / box_.x, ty = 2.0 * kPi * r.y / box_.y, tz = 2.0 * kPi * r.z / box_.z;
    for (int m = 0; m <= M_[0]; ++m) ex_[m] = std::polar(1.0, m * tx);
    for (int m = -M_[1]; m <= M_[1]; ++m) ey_[m + M_[1]] = std::polar(1.0, m * ty);
    for (int m = -M_[2]; m <= M_[2]; ++m) ez_[m + M_[2]] = std::polar(1.0, m * tz);
    for (const auto& row : rows_) {
        const std::complex<double> qxy = q * ex_[row.mx] * ey_[row.my + M_[1]];
        std::complex<double>* out = S + row.start;
        const std::complex<double>* ez = &ez_[row.lo + M_[2]];
        const int n = row.hi - row.lo + 1;
        for (int k = 0; k < n; ++k) out[k] += qxy * ez[k];
    }
}

void RecipSF::initialize(const System& sys) {
    std::fill(S_.begin(), S_.end(), 0.0);
    for (int sp = 0; sp < sys.n_species(); ++sp) {
        const int ns = sys.ns(sp);
        for (int m = 0; m < sys.nmol(sp); ++m) {
            const Vec3* p = sys.pose(sp, m);
            for (int s = 0; s < ns; ++s) {
                const double q = sys.charge(sp, s);
                if (q != 0.0) add_site(p[s], q, S_.data());
            }
        }
    }
    for (size_t i = 0; i < sys.host_positions().size(); ++i)
        if (sys.host_charges()[i] != 0.0) add_site(sys.host_positions()[i], sys.host_charges()[i], S_.data());
}

double RecipSF::price(const System& sys, int sp, const Vec3* newpose, const Vec3* oldpose, int /*mol*/) {
    std::fill(dS_.begin(), dS_.end(), 0.0);
    const int ns = sys.ns(sp);
    for (int s = 0; s < ns; ++s) {
        const double q = sys.charge(sp, s);
        if (q == 0.0) continue;
        if (newpose) add_site(newpose[s], q, dS_.data());
        if (oldpose) add_site(oldpose[s], -q, dS_.data());
    }
    double dE = 0.0;
    for (size_t k = 0; k < coef_.size(); ++k) {
        const std::complex<double> S = S_[k], d = dS_[k];
        dE += coef_[k] * (2.0 * (S.real() * d.real() + S.imag() * d.imag()) + std::norm(d));
    }
    return dE;
}

void RecipSF::accept() {
    for (size_t k = 0; k < S_.size(); ++k) S_[k] += dS_[k];
}

double RecipSF::scratch_energy(const System& sys) const {
    std::vector<std::complex<double>> S(coef_.size(), 0.0);
    for (int sp = 0; sp < sys.n_species(); ++sp) {
        const int ns = sys.ns(sp);
        for (int m = 0; m < sys.nmol(sp); ++m) {
            const Vec3* p = sys.pose(sp, m);
            for (int s = 0; s < ns; ++s) {
                const double q = sys.charge(sp, s);
                if (q != 0.0) add_site(p[s], q, S.data());
            }
        }
    }
    for (size_t i = 0; i < sys.host_positions().size(); ++i)
        if (sys.host_charges()[i] != 0.0) add_site(sys.host_positions()[i], sys.host_charges()[i], S.data());
    double E = 0.0;
    for (size_t k = 0; k < coef_.size(); ++k) E += coef_[k] * std::norm(S[k]);
    return E;
}

}  // namespace dupme
