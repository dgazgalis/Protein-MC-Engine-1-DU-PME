// bench.cpp: per-trial timing breakdown for multi-species / polyatomic DU-PME (TE2) vs RecipFull.
#include "engine.hpp"

#include <chrono>
#include <iostream>
#include <vector>

namespace dupme {

using Clock = std::chrono::steady_clock;
static double elapsed_us(Clock::time_point t0, Clock::time_point t1) {
    return std::chrono::duration<double, std::micro>(t1 - t0).count();
}

int bench_command(const Config& cfg) {
    auto ep = load_engine(cfg, false);
    Engine& e = *ep;
    Xoshiro256 rng(cfg.seed);

    const int n_trials = 200;
    const int n_full = 20;
    double u[kDrawsPerStep];

    std::vector<Proposal> props;
    props.reserve(n_trials);
    for (int i = 0; i < n_trials * 5 && static_cast<int>(props.size()) < n_trials; ++i) {
        e.draw(rng, u);
        Proposal P = e.propose(u);
        if (P.possible) props.push_back(std::move(P));
    }
    require(!props.empty(), "bench: could not generate any valid proposals");

    // Time real-space host (CSR) + molecules.
    const auto tr0 = Clock::now();
    volatile double sink = 0.0;
    for (const auto& P : props) {
        if (P.has_new) {
            auto ps = e.sys.pose_vs_rest(P.sp, P.newpose.data(), P.mol);
            sink += ps.lj + ps.real;
        }
        if (P.has_old) {
            auto ps = e.sys.pose_vs_rest(P.sp, P.oldpose.data(), P.mol);
            sink -= ps.lj + ps.real;
        }
    }
    const double real_us = elapsed_us(tr0, Clock::now()) / static_cast<double>(props.size());

    // Time DU-PME (with ToeplitzSubBox + PatchToeplitz; coalescing disabled for synthetic non-mutating bench loop).
    const SubBoxSpec sb = subbox_for_config(cfg, e.mesh, e.sys);
    RecipUpdate dupme_rec(e.mesh, cfg.refresh_every, cfg.pending_age_limit, cfg.pending_capacity,
                          /*coalesce_pending=*/false, cfg.patch_toeplitz, cfg.patch_toeplitz_min_sites, sb);
    dupme_rec.initialize(e.sys);
    const auto tu0 = Clock::now();
    for (const auto& P : props) {
        const Vec3* np = P.has_new ? P.newpose.data() : nullptr;
        const Vec3* op = P.has_old ? P.oldpose.data() : nullptr;
        sink += dupme_rec.price(e.sys, P.sp, np, op, P.mol);
    }
    const double dupme0_us = elapsed_us(tu0, Clock::now()) / static_cast<double>(props.size());

    // Add 4 accepted proposals into pending buffer and re-time.
    for (int i = 0; i < std::min<int>(4, static_cast<int>(props.size())); ++i) {
        const auto& P = props[i];
        const Vec3* np = P.has_new ? P.newpose.data() : nullptr;
        const Vec3* op = P.has_old ? P.oldpose.data() : nullptr;
        dupme_rec.price(e.sys, P.sp, np, op, P.mol);
        dupme_rec.accept();
    }
    const size_t pend_cnt = dupme_rec.pending().size();
    const auto tu4 = Clock::now();
    for (const auto& P : props) {
        const Vec3* np = P.has_new ? P.newpose.data() : nullptr;
        const Vec3* op = P.has_old ? P.oldpose.data() : nullptr;
        sink += dupme_rec.price(e.sys, P.sp, np, op, P.mol);
    }
    const double dupme4_us = elapsed_us(tu4, Clock::now()) / static_cast<double>(props.size());

    // Time full-mesh refresh AND active (ToeplitzSubBox or full) refresh.
    const int n_ref = 10;
    const auto tref0 = Clock::now();
    std::vector<double> phi_tmp;
    std::vector<std::complex<double>> spec_tmp;
    for (int i = 0; i < n_ref; ++i) e.mesh.potential(dupme_rec.Q(), phi_tmp, spec_tmp);
    const double full_refresh_us = elapsed_us(tref0, Clock::now()) / n_ref;

    double active_refresh_us = full_refresh_us;
    if (dupme_rec.subbox_active) {
        const auto ts0 = Clock::now();
        for (int i = 0; i < n_ref; ++i) {
            const auto& P = props[i % props.size()];
            dupme_rec.price(e.sys, P.sp, P.has_new ? P.newpose.data() : nullptr,
                            P.has_old ? P.oldpose.data() : nullptr, P.mol);
            dupme_rec.accept();
            dupme_rec.refresh();
        }
        active_refresh_us = elapsed_us(ts0, Clock::now()) / n_ref;
    }

    // Time RecipFull.
    RecipFull full_rec(e.mesh);
    full_rec.initialize(e.sys);
    const int nf = std::min<int>(n_full, static_cast<int>(props.size()));
    const auto tf0 = Clock::now();
    for (int i = 0; i < nf; ++i) {
        const auto& P = props[i];
        const Vec3* np = P.has_new ? P.newpose.data() : nullptr;
        const Vec3* op = P.has_old ? P.oldpose.data() : nullptr;
        sink += full_rec.price(e.sys, P.sp, np, op, P.mol);
    }
    const double full_us = elapsed_us(tf0, Clock::now()) / nf;

    Json j;
    j.integer("n_species", e.sys.n_species())
        .integer("host_sites", e.sys.n_host())
        .integer("total_molecules", e.sys.total_molecules())
        .arr("mesh", std::vector<double>{double(cfg.mesh[0]), double(cfg.mesh[1]), double(cfg.mesh[2])})
        .boolean("subbox_active", dupme_rec.subbox_active)
        .arr("subbox_L", std::vector<double>{double(dupme_rec.subbox_L[0]), double(dupme_rec.subbox_L[1]), double(dupme_rec.subbox_L[2])})
        .arr("subbox_P", std::vector<double>{double(dupme_rec.subbox_P[0]), double(dupme_rec.subbox_P[1]), double(dupme_rec.subbox_P[2])})
        .integer("order", cfg.order)
        .integer("trials", static_cast<long long>(props.size()))
        .num("real_space_us", real_us)
        .num("dupme_0pend_us", dupme0_us)
        .integer("pend_charges_4moves", static_cast<long long>(pend_cnt))
        .num("dupme_4moves_pend_us", dupme4_us)
        .num("full_mesh_refresh_us", full_refresh_us)
        .num("mesh_refresh_us", active_refresh_us)
        .num("recip_full_us", full_us)
        .num("speedup_0pend_vs_full", full_us / std::max(1e-9, dupme0_us))
        .num("sink", static_cast<double>(sink));
    std::cout << j.dump() << std::endl;
    return 0;
}

}  // namespace dupme
