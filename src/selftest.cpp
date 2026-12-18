// selftest.cpp: built-in C++ algebraic, multi-species, charged-background, 1-4 exception,
// bit-identical trajectory, and ideal-gas Poisson verification suite.
#include "engine.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <vector>

namespace dupme {
namespace {

struct Check {
    std::string name;
    double value;
    double limit;
    bool pass;
};

MolTemplate make_tip3p() {
    MolTemplate t;
    t.name = "HOH";
    t.sites = {
        {{0.0, 0.0, 0.0}, -0.834, 0.315061, 0.636386, "O", "O"},
        {{0.075695, 0.058588, 0.0}, 0.417, 0.0, 0.0, "H1", "H"},
        {{-0.075695, 0.058588, 0.0}, 0.417, 0.0, 0.0, "H2", "H"},
    };
    t.exclude_all_intra = true;
    t.finalize();
    return t;
}

// Synthetic 6-site polar rigid fragment with 1-2/1-3 zero exceptions, 1-4 scaled exceptions,
// AND 1-5 normal nonbonded pairs — plus optional net charge!
MolTemplate make_poly_fragment(double net_q = 0.0) {
    MolTemplate t;
    t.name = net_q == 0.0 ? "FRG" : "FCH";
    const double dq = net_q / 6.0;
    t.sites = {
        {{-0.24, 0.00, 0.00}, -0.45 + dq, 0.325, 0.71, "N1", "N"},
        {{-0.12, 0.09, 0.00},  0.35 + dq, 0.340, 0.36, "C2", "C"},
        {{ 0.02, 0.08, 0.00}, -0.20 + dq, 0.340, 0.36, "C3", "C"},
        {{ 0.14, 0.00, 0.00},  0.25 + dq, 0.340, 0.36, "C4", "C"},
        {{ 0.25,-0.07, 0.02}, -0.35 + dq, 0.300, 0.65, "O5", "O"},
        {{ 0.32,-0.12,-0.02},  0.40 + dq, 0.100, 0.06, "H6", "H"},
    };
    t.exclude_all_intra = false;
    // Linear chain 0-1-2-3-4-5:
    // 1-2 and 1-3 pairs excluded (qprod=0, eps=0)
    for (int i = 0; i < 6; ++i) {
        if (i + 1 < 6) t.exceptions.push_back({i, i + 1, 0.0, 1.0, 0.0});
        if (i + 2 < 6) t.exceptions.push_back({i, i + 2, 0.0, 1.0, 0.0});
        // 1-4 pairs scaled by Amber 1/1.2 Coulomb and 0.5 LJ
        if (i + 3 < 6) {
            const auto& a = t.sites[i];
            const auto& b = t.sites[i + 3];
            t.exceptions.push_back({i, i + 3, (a.q * b.q) / 1.2, 0.5 * (a.sigma + b.sigma),
                                    0.5 * std::sqrt(a.eps * b.eps)});
        }
    }
    // Pairs (0,4), (0,5), (1,5) are 1-5 / 1-6 normal nonbonded pairs!
    t.finalize();
    return t;
}

MolTemplate make_mg2() {
    MolTemplate t;
    t.name = "MG";
    t.sites = {{{0.0, 0.0, 0.0}, 2.0, 0.2423244513341723, 0.042686716080000006, "MG", "MG"}};
    t.exclude_all_intra = true;
    t.finalize();
    return t;
}

MolTemplate make_ideal() {
    MolTemplate t;
    t.name = "IDL";
    t.sites = {{{0.0, 0.0, 0.0}, 0.0, 0.0, 0.0, "X", "X"}};
    t.exclude_all_intra = true;
    t.finalize();
    return t;
}

std::vector<HostSite> make_protein_atp_mg_host() {
    // Mini synthetic host representing protein pocket atoms + ATP(-4) + Mg(+2) => net host charge = -2.0 e.
    return {
        {{1.20, 1.20, 1.20},  0.50, 0.34, 0.36, "CA",  "LYS", 10, 'A', "C"},
        {{1.45, 1.25, 1.15}, -0.50, 0.30, 0.71, "OD1", "ASP", 11, 'A', "O"},
        {{1.10, 1.50, 1.30},  0.35, 0.32, 0.65, "N",   "GLY", 12, 'A', "N"},
        {{1.30, 1.55, 1.45}, -0.35, 0.30, 0.71, "O",   "GLY", 12, 'A', "O"},
        // ATP-like triphosphate (-4 net)
        {{1.60, 1.60, 1.60},  1.25, 0.37, 0.84, "PA",  "ATP", 500, 'B', "P"},
        {{1.75, 1.60, 1.60}, -0.90, 0.30, 0.88, "O1A", "ATP", 500, 'B', "O"},
        {{1.60, 1.75, 1.60}, -0.90, 0.30, 0.88, "O2A", "ATP", 500, 'B', "O"},
        {{1.60, 1.60, 1.85},  1.25, 0.37, 0.84, "PB",  "ATP", 500, 'B', "P"},
        {{1.75, 1.60, 1.85}, -0.90, 0.30, 0.88, "O1B", "ATP", 500, 'B', "O"},
        {{1.60, 1.75, 1.85}, -0.90, 0.30, 0.88, "O2B", "ATP", 500, 'B', "O"},
        {{1.60, 1.60, 2.10},  1.20, 0.37, 0.84, "PG",  "ATP", 500, 'B', "P"},
        {{1.75, 1.60, 2.10}, -1.00, 0.30, 0.88, "O1G", "ATP", 500, 'B', "O"},
        {{1.60, 1.75, 2.10}, -1.00, 0.30, 0.88, "O2G", "ATP", 500, 'B', "O"},
        {{1.45, 1.60, 2.10}, -1.00, 0.30, 0.88, "O3G", "ATP", 500, 'B', "O"},
        {{1.45, 1.60, 1.60}, -1.10, 0.30, 0.88, "O3A", "ATP", 500, 'B', "O"},
        // Mg2+ (+2)
        {{1.85, 1.80, 1.85},  2.00, 0.2423244513341723, 0.04268671608, "MG", "MG", 501, 'C', "MG"},
    };
}

std::vector<Vec3> place_molecules(const MolTemplate& tmpl, const std::vector<Vec3>& centers) {
    std::vector<Vec3> out;
    for (const auto& c : centers)
        for (const auto& s : tmpl.sites) out.push_back(c + (s.local - tmpl.local_com));
    return out;
}

}  // namespace

int selftest_command() {
    std::vector<Check> checks;
    auto add = [&](const std::string& name, double val, double lim) {
        checks.push_back({name, val, lim, std::isfinite(val) && val <= lim});
    };

    // 1. B-spline partition of unity (orders 3..8).
    {
        double max_err = 0.0;
        for (int ord = 3; ord <= 8; ++ord) {
            for (int k = 0; k <= 20; ++k) {
                double w[kMaxOrder];
                bspline_weights(k / 20.0, ord, w);
                double s = 0.0;
                for (int i = 0; i < ord; ++i) s += w[i];
                max_err = std::max(max_err, std::fabs(s - 1.0));
            }
        }
        add("bspline_partition_of_unity", max_err, 1e-14);
    }

    // 2. E_rec = 1/2 Q . phi and collapsed pair_unit vs direct pair_unit.
    {
        Mesh mesh({3.0, 3.2, 2.8}, {24, 24, 24}, 2.6, 5);
        std::vector<Vec3> pos = {{0.2, 0.4, 0.5}, {1.5, 2.1, 1.9}, {2.95, 3.15, 2.75}, {0.05, 3.1, 0.02}};
        std::vector<double> q = {0.8, -0.5, -0.7, 0.4};
        auto Q = mesh.spread(pos, q);
        const double E = mesh.energy(Q);
        std::vector<double> phi;
        mesh.potential(Q, phi);
        double qdot = 0.0;
        for (size_t i = 0; i < Q.size(); ++i) qdot += Q[i] * phi[i];
        add("pme_energy_vs_half_Q_phi", std::fabs(E - 0.5 * qdot), 1e-12);

        double max_pu_rel = 0.0;
        for (size_t i = 0; i < pos.size(); ++i)
            for (size_t j = 0; j < pos.size(); ++j) {
                const double c = mesh.pair_unit(mesh.stencil(pos[i]), mesh.stencil(pos[j]));
                const double d = mesh.pair_unit_direct(mesh.stencil(pos[i]), mesh.stencil(pos[j]));
                max_pu_rel = std::max(max_pu_rel, std::fabs(c - d) / std::max(1.0, std::fabs(d)));
            }
        add("pair_unit_collapsed_vs_direct_rel", max_pu_rel, 1e-13);
    }

    // 3. Multi-species + charged host + 1-4/1-5+ exceptions: cell list vs brute force & U_bg delta.
    {
        Config cfg;
        cfg.box = {3.2, 3.2, 3.2};
        cfg.cutoff = 1.0;
        cfg.alpha = 2.628260884878466;
        cfg.mesh = {32, 32, 32};
        cfg.order = 5;
        cfg.species.resize(3);
        cfg.species[0].name = "FRG"; cfg.species[0].pivot = PivotMode::COM;
        cfg.species[1].name = "HOH"; cfg.species[1].pivot = PivotMode::Site0;
        cfg.species[2].name = "FCH"; cfg.species[2].pivot = PivotMode::COM;

        auto t_frg = make_poly_fragment(0.0);
        auto t_hoh = make_tip3p();
        auto t_fch = make_poly_fragment(+1.0);  // +1 charged fragment!
        auto host = make_protein_atp_mg_host(); // -2 net host!

        auto p_frg = place_molecules(t_frg, {{0.6, 0.7, 0.8}, {2.4, 2.3, 2.5}});
        auto p_hoh = place_molecules(t_hoh, {{0.4, 1.5, 0.5}, {2.6, 0.5, 2.6}, {2.1, 1.1, 0.9}, {0.9, 2.4, 1.8}});
        auto p_fch = place_molecules(t_fch, {{2.5, 1.7, 0.7}});

        System sys(Box(cfg.box), {t_frg, t_hoh, t_fch}, {p_frg, p_hoh, p_fch}, cfg.species, cfg.cutoff, cfg.alpha);
        sys.set_host(host);
        const EnergyTerms tc = sys.terms_cells();
        const EnergyTerms tb = sys.terms_brute();
        add("multispecies_cells_vs_brute_lj", std::fabs(tc.lj - tb.lj), 1e-12);
        add("multispecies_cells_vs_brute_real", std::fabs(tc.real - tb.real), 1e-12);
        add("multispecies_cells_vs_brute_total", std::fabs(tc.total() - tb.total()), 1e-12);

        // Verify delta_bg exactness on inserting & deleting charged species (+1)
        const double bg0 = sys.bg_energy();
        const double dbg_ins = sys.delta_bg(sys.net_charge(2));
        auto extra_fch = place_molecules(t_fch, {{0.5, 2.7, 2.5}});
        sys.insert(2, extra_fch.data());
        const double bg1 = sys.bg_energy();
        add("charged_bg_delta_insert", std::fabs((bg1 - bg0) - dbg_ins), 1e-13);
        const double dbg_del = sys.delta_bg(-sys.net_charge(2));
        sys.erase_swap_last(2, sys.nmol(2) - 1);
        const double bg2 = sys.bg_energy();
        add("charged_bg_delta_delete", std::fabs((bg2 - bg1) - dbg_del), 1e-13);
    }

    // 4. Gas-phase reference cancellation for rigid polyatomic fragment with 1-4 and 1-5+ pairs.
    {
        Config cfg;
        cfg.box = {6.0, 6.0, 6.0};
        cfg.cutoff = 1.2;
        cfg.alpha = 2.6;
        cfg.mesh = {48, 48, 48};
        cfg.order = 5;
        cfg.species.resize(1);
        cfg.species[0].name = "FRG";
        cfg.species[0].pivot = PivotMode::COM;
        cfg.species[0].gas_ref_auto = true;

        auto t_frg = make_poly_fragment(0.0);
        Engine e(cfg, {t_frg}, {{}}, true, {});
        const double u_gas = e.sys.gas_ref(0);
        Proposal P;
        P.sp = 0; P.kind = MoveKind::Insertion; P.possible = true; P.has_new = true; P.u_acc = 0.0;
        P.newpose = place_molecules(t_frg, {{3.0, 3.0, 3.0}});
        const StepResult r = e.step(P);
        // u_gas is non-trivial (~tens of kJ/mol), yet dU_gcmc in empty 6 nm box should be ~0 (tiny dipole image)!
        add("polyatomic_gas_ref_nonzero", std::fabs(u_gas) > 1.0 ? 0.0 : 1.0, 0.5);
        add("polyatomic_empty_box_dU_gcmc", std::fabs(r.dU), 0.15);
    }

    // 5. Multi-species DU-PME vs RecipFull: bit-identical trajectory hash + energy drift < 1e-11
    //    with neutral fragment (1-4 + 1-5+), charged +1 fragment, TIP3P water, and Protein+ATP(-4)+Mg(+2) host!
    {
        Config base;
        base.box = {3.2, 3.2, 3.2};
        base.temperature = 300.0;
        base.cutoff = 1.0;
        base.alpha = 2.628260884878466;
        base.mesh = {32, 32, 32};
        base.order = 5;
        base.refresh_every = 5;
        base.pending_age_limit = 20;
        base.species.resize(3);
        base.species[0].name = "FRG"; base.species[0].B = 1.5; base.species[0].pivot = PivotMode::COM;
        base.species[0].move_weights = {1, 1, 2, 2}; base.species[0].max_translation = 0.08; base.species[0].max_rotation_deg = 25;
        base.species[1].name = "HOH"; base.species[1].B = 2.0; base.species[1].pivot = PivotMode::Site0;
        base.species[1].move_weights = {1, 1, 2, 2}; base.species[1].max_translation = 0.06; base.species[1].max_rotation_deg = 25;
        base.species[2].name = "FCH"; base.species[2].B = 0.5; base.species[2].pivot = PivotMode::COM;
        base.species[2].move_weights = {1, 1, 2, 2}; base.species[2].max_translation = 0.08; base.species[2].max_rotation_deg = 25;

        auto t_frg = make_poly_fragment(0.0);
        auto t_hoh = make_tip3p();
        auto t_fch = make_poly_fragment(+1.0);
        auto host = make_protein_atp_mg_host();
        auto p_frg = place_molecules(t_frg, {{0.6, 0.7, 0.8}});
        auto p_hoh = place_molecules(t_hoh, {{0.4, 2.5, 0.5}, {2.6, 0.5, 2.6}, {2.5, 2.5, 0.6}});
        auto p_fch = place_molecules(t_fch, {{2.5, 0.7, 0.8}});

        Config c_full = base; c_full.recip_mode = RecipMode::Full; c_full.recip_mode_name = "full";
        Config c_upd = base; c_upd.recip_mode = RecipMode::Update; c_upd.recip_mode_name = "update";

        Engine ef(c_full, {t_frg, t_hoh, t_fch}, {p_frg, p_hoh, p_fch}, true, host);
        Engine eu(c_upd, {t_frg, t_hoh, t_fch}, {p_frg, p_hoh, p_fch}, true, host);

        Xoshiro256 rf(20261214ULL), ru(20261214ULL);
        double uf[kDrawsPerStep], uu[kDrawsPerStep];
        double max_drec_err = 0.0;
        int mismatches = 0;
        int n_acc = 0;
        for (int s = 0; s < 250; ++s) {
            ef.draw(rf, uf);
            eu.draw(ru, uu);
            auto pf = ef.propose(uf);
            auto pu = eu.propose(uu);
            auto resf = ef.step(pf);
            auto resu = eu.step(pu);
            if (resf.accepted != resu.accepted) ++mismatches;
            if (std::isfinite(resf.dU_rec) && std::isfinite(resu.dU_rec))
                max_drec_err = std::max(max_drec_err, std::fabs(resf.dU_rec - resu.dU_rec));
            n_acc += resu.accepted;
        }
        const EnergyTerms sf = ef.scratch_pme();
        const EnergyTerms su = eu.scratch_pme();
        add("multispecies_dupme_vs_full_drec", max_drec_err, 1e-11);
        add("multispecies_dupme_vs_full_decisions", static_cast<double>(mismatches), 0.0);
        add("multispecies_dupme_running_drift", std::fabs(eu.U.total() - su.total()), 1e-11);
        add("multispecies_full_running_drift", std::fabs(ef.U.total() - sf.total()), 1e-11);
        add("multispecies_trajectory_had_accepts", n_acc >= 20 ? 0.0 : 1.0, 0.5);
    }

    // 6. RecipPgpLiteral vs RecipPgpAlgebraic (with restore_self = 1, must equal RecipFull) and RecipSF.
    {
        Config cfg;
        cfg.box = {3.0, 3.0, 3.0};
        cfg.cutoff = 1.0;
        cfg.alpha = 2.6;
        cfg.mesh = {24, 24, 24};
        cfg.order = 5;
        cfg.pgp_full_restore_self = true;
        cfg.species.resize(2);
        cfg.species[0].name = "FRG"; cfg.species[0].pivot = PivotMode::COM;
        cfg.species[1].name = "HOH"; cfg.species[1].pivot = PivotMode::Site0;

        auto t_frg = make_poly_fragment(0.0);
        auto t_hoh = make_tip3p();
        auto host = make_protein_atp_mg_host();
        auto p_frg = place_molecules(t_frg, {{0.6, 0.7, 0.8}});
        auto p_hoh = place_molecules(t_hoh, {{2.3, 0.5, 2.3}});

        Mesh mesh(cfg.box, cfg.mesh, cfg.alpha, cfg.order);
        System sys(Box(cfg.box), {t_frg, t_hoh}, {p_frg, p_hoh}, cfg.species, cfg.cutoff, cfg.alpha);
        sys.set_host(host);

        RecipFull rfull(mesh);
        RecipPgpLiteral rlit(mesh, true);
        RecipPgpAlgebraic ralg(mesh, 4, 16, 4096, true);
        RecipSF rsf(cfg.box, cfg.alpha, 1e-10);
        rfull.initialize(sys); rlit.initialize(sys); ralg.initialize(sys); rsf.initialize(sys);

        auto moved = place_molecules(t_frg, {{0.65, 0.72, 0.81}});
        const double df = rfull.price(sys, 0, moved.data(), sys.pose(0, 0), 0);
        const double dl = rlit.price(sys, 0, moved.data(), sys.pose(0, 0), 0);
        const double da = ralg.price(sys, 0, moved.data(), sys.pose(0, 0), 0);
        const double dsf = rsf.price(sys, 0, moved.data(), sys.pose(0, 0), 0);
        add("pgp_literal_restore_self_vs_full", std::fabs(dl - df), 1e-11);
        add("pgp_algebraic_restore_self_vs_full", std::fabs(da - df), 1e-11);
        // Check SF incremental delta vs scratch SF difference
        const double sf0 = rsf.scratch_energy(sys);
        rsf.accept();
        sys.replace(0, 0, moved.data());
        const double sf1 = rsf.scratch_energy(sys);
        add("sf_incremental_vs_scratch", std::fabs((sf1 - sf0) - dsf), 1e-11);
    }

    // 7. Ideal gas Poisson law & B_ref volume offset check in spherical region:
    //    <N> = (V_sphere / V_ref) * exp(B_ref), Var(N) = <N>.
    {
        Config cfg;
        cfg.box = {4.0, 4.0, 4.0};
        cfg.temperature = 300.0;
        cfg.cutoff = 1.0;
        cfg.alpha = 2.6;
        cfg.mesh = {16, 16, 16};
        cfg.order = 4;
        cfg.species.resize(1);
        cfg.species[0].name = "IDL";
        cfg.species[0].region = RegionKind::Sphere;
        cfg.species[0].sphere_center = {2.0, 2.0, 2.0};
        cfg.species[0].sphere_radius = 1.0;  // V_sphere = 4/3 pi = 4.18879 nm^3
        cfg.species[0].has_B_ref = true;
        cfg.species[0].B_ref = 0.0;          // exact <N> = V_sphere / V_ref = 2.522548...
        cfg.species[0].move_weights = {1, 1, 1, 0};

        Engine e(cfg, {make_ideal()}, {{}}, true, {});
        Xoshiro256 rng(77777ULL);
        double u[kDrawsPerStep];
        const int eq = 2000, prod = 30000;
        double meanN = 0.0, m2N = 0.0;
        for (int s = 1; s <= eq + prod; ++s) {
            e.draw(rng, u);
            e.step(e.propose(u));
            if (s > eq) {
                const int k = s - eq;
                const double x = e.sys.n_mobile(0);
                const double d = x - meanN;
                meanN += d / k;
                m2N += d * (x - meanN);
            }
        }
        const double expected_N = cfg.species[0].region_volume(cfg.box) / cfg.v_ref;
        const double varN = m2N / prod;
        add("ideal_gas_sphere_B_ref_meanN", std::fabs(meanN - expected_N) / expected_N, 0.04);
        add("ideal_gas_sphere_B_ref_varN", std::fabs(varN - expected_N) / expected_N, 0.08);
    }

    // 8. Non-neutral Mg2+ host + mobile Mg2+ ion move exactness.
    {
        Config cfg;
        cfg.box = {3.0, 3.0, 3.0};
        cfg.cutoff = 1.0;
        cfg.alpha = 2.6;
        cfg.mesh = {24, 24, 24};
        cfg.order = 5;
        cfg.species.resize(1);
        cfg.species[0].name = "MG";
        cfg.species[0].B = 0.0;
        cfg.species[0].move_weights = {1, 1, 2, 0};

        auto t_mg = make_mg2();
        auto host = make_protein_atp_mg_host();
        Config cf = cfg; cf.recip_mode = RecipMode::Full;
        Config cu = cfg; cu.recip_mode = RecipMode::Update;
        Engine ef(cf, {t_mg}, {{{0.5, 0.5, 0.5}}}, true, host);
        Engine eu(cu, {t_mg}, {{{0.5, 0.5, 0.5}}}, true, host);
        Xoshiro256 rf(999ULL), ru(999ULL);
        double uf[kDrawsPerStep], uu[kDrawsPerStep];
        double max_du = 0.0;
        int mg_mismatches = 0;
        for (int s = 0; s < 50; ++s) {
            ef.draw(rf, uf); eu.draw(ru, uu);
            auto resf = ef.step(ef.propose(uf));
            auto resu = eu.step(eu.propose(uu));
            if (resf.accepted != resu.accepted) ++mg_mismatches;
            if (std::isfinite(resf.dU) && std::isfinite(resu.dU))
                max_du = std::max(max_du, std::fabs(resf.dU - resu.dU));
        }
        add("charged_mg2_dupme_vs_full", max_du, 5e-11);
        add("charged_mg2_dupme_vs_full_decisions", static_cast<double>(mg_mismatches), 0.0);
        add("charged_mg2_running_drift", std::fabs(eu.U.total() - eu.scratch_pme().total()), 5e-11);
    }

    // 9. Fix #1: Asymmetric move_weights (w_ins != w_del) exact Hastings ratio on ideal gas!
    //    With move_weights = {3, 1, 1, 0}, omitting w_del/w_ins would shift <N> by 3x.
    {
        Config cfg;
        cfg.box = {4.0, 4.0, 4.0};
        cfg.temperature = 300.0;
        cfg.cutoff = 1.0;
        cfg.alpha = 2.6;
        cfg.mesh = {16, 16, 16};
        cfg.order = 4;
        cfg.species.resize(1);
        cfg.species[0].name = "IDL";
        cfg.species[0].region = RegionKind::Sphere;
        cfg.species[0].sphere_center = {2.0, 2.0, 2.0};
        cfg.species[0].sphere_radius = 1.0;
        cfg.species[0].has_B_ref = true;
        cfg.species[0].B_ref = 0.0;
        cfg.species[0].move_weights = {3.0, 1.0, 1.0, 0.0};  // 3:1 asymmetric proposal!

        Engine e(cfg, {make_ideal()}, {{}}, true, {});
        Xoshiro256 rng(1357911ULL);
        double u[kDrawsPerStep];
        const int eq = 3000, prod = 40000;
        double meanN = 0.0;
        for (int s = 1; s <= eq + prod; ++s) {
            e.draw(rng, u);
            e.step(e.propose(u));
            if (s > eq) meanN += (e.sys.n_mobile(0) - meanN) / static_cast<double>(s - eq);
        }
        const double expected_N = cfg.species[0].region_volume(cfg.box) / cfg.v_ref;
        add("asymmetric_weights_hastings_meanN_rel", std::fabs(meanN - expected_N) / expected_N, 0.04);
    }

    // 10. Fix #2 & #3A: Exact r2 == 0 overlap + hard steric clash short-circuit (zero NaN poisoning,
    //     no recip->price() call on dead clashes).
    {
        Config cfg;
        cfg.box = {3.2, 3.2, 3.2};
        cfg.temperature = 300.0;
        cfg.cutoff = 1.0;
        cfg.alpha = 2.6;
        cfg.mesh = {24, 24, 24};
        cfg.order = 5;
        cfg.cavity_bias = false;
        cfg.species.resize(1);
        cfg.species[0].name = "HOH";
        cfg.species[0].B = 5.0;
        cfg.species[0].pivot = PivotMode::Site0;

        auto t_hoh = make_tip3p();
        auto host = make_protein_atp_mg_host();
        auto p_hoh = place_molecules(t_hoh, {{0.5, 0.5, 0.5}});
        Engine e(cfg, {t_hoh}, {p_hoh}, true, host);
        const double u0 = e.U.total();
        const long long priced0 = e.n_priced;

        // Exact r2 == 0 on top of host atom 0
        Proposal P0;
        P0.sp = 0; P0.kind = MoveKind::Insertion; P0.possible = true; P0.has_new = true; P0.u_acc = 0.0;
        P0.newpose = {host[0].r, host[0].r + Vec3{0.0757, 0.0586, 0.0}, host[0].r + Vec3{-0.0757, 0.0586, 0.0}};
        const StepResult r0 = e.step(P0);

        // Exact r2 == 0 on top of existing mobile water O
        Proposal P1;
        P1.sp = 0; P1.kind = MoveKind::Insertion; P1.possible = true; P1.has_new = true; P1.u_acc = 0.0;
        P1.newpose = {e.sys.pose(0, 0)[0], e.sys.pose(0, 0)[1], e.sys.pose(0, 0)[2]};
        const StepResult r1 = e.step(P1);

        // Hard steric clash at r = 0.08 nm from host atom 0 (u_lj ~ 1e7 kJ/mol): must short-circuit BEFORE recip->price()!
        Proposal P2;
        P2.sp = 0; P2.kind = MoveKind::Insertion; P2.possible = true; P2.has_new = true; P2.u_acc = 0.0;
        const Vec3 c2 = host[0].r + Vec3{0.08, 0.0, 0.0};
        P2.newpose = {c2, c2 + Vec3{0.0757, 0.0586, 0.0}, c2 + Vec3{-0.0757, 0.0586, 0.0}};
        const StepResult r2 = e.step(P2);

        add("r2_zero_host_overlap_rejected", r0.accepted ? 1.0 : 0.0, 0.0);
        add("r2_zero_mol_overlap_rejected", r1.accepted ? 1.0 : 0.0, 0.0);
        add("steric_clash_rejected_before_recip",
            (!r2.accepted && e.n_priced == priced0 && e.n_clash_rejected == 3) ? 0.0 : 1.0, 0.0);
        add("overlap_does_not_poison_U", (std::isfinite(e.U.total()) && e.U.total() == u0) ? 0.0 : 1.0, 0.0);
    }

    // 11. Fix #3B: Exact fixed-host CavityGrid detailed balance on ideal gas inside a protein host sphere!
    //     An ideal gas samples both cavity (w=1.0) and host-core (w=0.01) voxels, so any bias in the
    //     Hastings factor immediately shifts <N> away from exact V_sphere / V_ref.
    {
        Config cfg;
        cfg.box = {4.0, 4.0, 4.0};
        cfg.temperature = 300.0;
        cfg.cutoff = 1.0;
        cfg.alpha = 2.6;
        cfg.mesh = {16, 16, 16};
        cfg.order = 4;
        cfg.cavity_bias = true;
        cfg.cavity_grid_spacing = 0.08;
        cfg.cavity_core_radius = 0.25;
        cfg.cavity_min_weight = 0.01;
        cfg.species.resize(1);
        cfg.species[0].name = "IDL";
        cfg.species[0].region = RegionKind::Sphere;
        cfg.species[0].sphere_center = {1.55, 1.55, 1.65};
        cfg.species[0].sphere_radius = 0.9;
        cfg.species[0].has_B_ref = true;
        cfg.species[0].B_ref = 0.0;
        cfg.species[0].move_weights = {1.0, 1.0, 1.0, 0.0};

        auto host = make_protein_atp_mg_host();
        Engine e(cfg, {make_ideal()}, {{}}, true, host);
        const bool active = e.cavity_bias_active(0) && e.cavity_grid(0)->open_fraction < 0.95;
        Xoshiro256 rng(24681012ULL);
        double u[kDrawsPerStep];
        const int eq = 15000, prod = 300000;
        double meanN = 0.0, m2N = 0.0;
        for (int s = 1; s <= eq + prod; ++s) {
            e.draw(rng, u);
            e.step(e.propose(u));
            if (s > eq) {
                const int k = s - eq;
                const double x = e.sys.n_mobile(0);
                const double d = x - meanN;
                meanN += d / k;
                m2N += d * (x - meanN);
            }
        }
        const double expected_N = cfg.species[0].region_volume(cfg.box) / cfg.v_ref;
        const double varN = m2N / prod;
        add("cavity_bias_active_with_host", active ? 0.0 : 1.0, 0.0);
        add("cavity_bias_ideal_gas_meanN_rel", std::fabs(meanN - expected_N) / expected_N, 0.04);
        add("cavity_bias_ideal_gas_varN_rel", std::fabs(varN - expected_N) / expected_N, 0.08);
    }

    // 12. Fix #4: TE2 ToeplitzSubBox + PendingBuffer coalescing + PatchToeplitz exactness vs RecipFull!
    //     Tested both in an interior pocket AND straddling the periodic box boundary, with a 18-site
    //     fragment so PatchToeplitz own_term triggers alongside water and charged host.
    {
        // Build an 18-site rigid neutral fragment (3 copies of 6-site chain shifted slightly)
        auto base6 = make_poly_fragment(0.0);
        MolTemplate t18;
        t18.name = "L18";
        t18.exclude_all_intra = true;
        for (int c = 0; c < 3; ++c) {
            for (const auto& st : base6.sites) {
                SiteType s2 = st;
                s2.local = s2.local + Vec3{0.0, 0.0, (c - 1) * 0.14};
                t18.sites.push_back(s2);
            }
        }
        t18.finalize();

        // Direct PatchToeplitz own_term & cross_term vs pair_unit check
        {
            Mesh mesh({6.4, 6.4, 6.4}, {64, 64, 64}, 2.6, 5);
            PatchToeplitz pt(mesh);
            auto pA = place_molecules(t18, {{3.1, 3.2, 3.0}});
            auto pB = place_molecules(t18, {{3.3, 3.0, 3.2}});
            std::vector<MeshCharge> A, B;
            for (size_t i = 0; i < pA.size(); ++i) A.push_back({mesh.stencil(pA[i]), t18.sites[i].q});
            for (size_t i = 0; i < pB.size(); ++i) B.push_back({mesh.stencil(pB[i]), t18.sites[i].q});

            double own_ref = 0.0;
            for (size_t i = 0; i < A.size(); ++i) {
                own_ref += 0.5 * A[i].q * A[i].q * mesh.pair_unit(A[i].s, A[i].s);
                for (size_t j = i + 1; j < A.size(); ++j)
                    own_ref += A[i].q * A[j].q * mesh.pair_unit(A[i].s, A[j].s);
            }
            double cross_ref = 0.0;
            for (const auto& ca : A)
                for (const auto& cb : B) cross_ref += ca.q * cb.q * mesh.pair_unit(ca.s, cb.s);

            add("patch_toeplitz_own_vs_direct", std::fabs(pt.own_term(A) - own_ref), 1e-11);
            add("patch_toeplitz_cross_vs_direct", std::fabs(pt.cross_term(A, B) - cross_ref), 1e-11);
        }

        // Full multi-species spherical-pocket trajectory: ToeplitzSubBox + coalescing + PatchToeplitz vs RecipFull
        auto run_subbox_vs_full = [&](Vec3 center, const std::string& tag) {
            Config base;
            base.box = {6.4, 6.4, 6.4};
            base.temperature = 300.0;
            base.cutoff = 1.0;
            base.alpha = 2.628260884878466;
            base.mesh = {64, 64, 64};
            base.order = 5;
            base.refresh_every = 8;
            base.pending_age_limit = 32;
            base.use_subbox = true;
            base.coalesce_pending = true;
            base.patch_toeplitz = true;
            base.patch_toeplitz_min_sites = 12;
            base.cavity_bias = true;
            base.dispersion_correction = true;
            base.species.resize(2);
            base.species[0].name = "L18";
            base.species[0].region = RegionKind::Sphere;
            base.species[0].sphere_center = center;
            base.species[0].sphere_radius = 0.75;
            base.species[0].B = 2.0;
            base.species[0].pivot = PivotMode::COM;
            base.species[0].move_weights = {1, 1, 3, 3};
            base.species[0].max_translation = 0.06;
            base.species[0].max_rotation_deg = 20.0;

            base.species[1].name = "HOH";
            base.species[1].region = RegionKind::Sphere;
            base.species[1].sphere_center = center;
            base.species[1].sphere_radius = 0.75;
            base.species[1].B = 2.5;
            base.species[1].pivot = PivotMode::Site0;
            base.species[1].move_weights = {1, 1, 3, 3};
            base.species[1].max_translation = 0.06;
            base.species[1].max_rotation_deg = 20.0;

            auto t_hoh = make_tip3p();
            // Place host near center + initial molecules inside sphere
            auto host = make_protein_atp_mg_host();
            for (auto& h : host) h.r = h.r - Vec3{1.5, 1.5, 1.5} + center + Vec3{0.45, 0.45, 0.45};
            auto p_l18 = place_molecules(t18, {center + Vec3{-0.25, -0.20, -0.15}});
            auto p_hoh = place_molecules(t_hoh, {center + Vec3{-0.35, 0.25, -0.25}, center + Vec3{0.25, -0.35, -0.25}});

            Config cf = base; cf.recip_mode = RecipMode::Full; cf.recip_mode_name = "full";
            Config cu = base; cu.recip_mode = RecipMode::Update; cu.recip_mode_name = "update";
            Engine ef(cf, {t18, t_hoh}, {p_l18, p_hoh}, true, host);
            Engine eu(cu, {t18, t_hoh}, {p_l18, p_hoh}, true, host);

            Xoshiro256 rf(20261218ULL), ru(20261218ULL);
            double uf[kDrawsPerStep], uu[kDrawsPerStep];
            double max_drec = 0.0;
            int mismatches = 0;
            for (int s = 0; s < 120; ++s) {
                ef.draw(rf, uf); eu.draw(ru, uu);
                auto resf = ef.step(ef.propose(uf));
                auto resu = eu.step(eu.propose(uu));
                if (resf.accepted != resu.accepted) ++mismatches;
                if (std::isfinite(resf.dU_rec) && std::isfinite(resu.dU_rec))
                    max_drec = std::max(max_drec, std::fabs(resf.dU_rec - resu.dU_rec));
            }
            add(tag + "_subbox_was_reduced", eu.recip->subbox_active ? 0.0 : 1.0, 0.0);
            add(tag + "_vs_full_drec", max_drec, 1e-11);
            add(tag + "_vs_full_decisions", static_cast<double>(mismatches), 0.0);
            add(tag + "_running_drift", std::fabs(eu.U.total() - eu.scratch_pme().total()), 1e-11);
            if (tag == "te2_subbox_interior") {
                add("te2_pending_coalescing_triggered", eu.recip->coalesced_eliminations > 0 ? 0.0 : 1.0, 0.0);
            }
        };

        run_subbox_vs_full({3.2, 3.2, 3.2}, "te2_subbox_interior");
        run_subbox_vs_full({0.05, 6.35, 0.02}, "te2_subbox_pbc_wrap");
    }

    // 13. Fix #6: Exact incremental dispersion correction delta_disp vs scratch disp_energy!
    {
        Config cfg;
        cfg.box = {3.2, 3.2, 3.2};
        cfg.cutoff = 1.0;
        cfg.alpha = 2.6;
        cfg.mesh = {24, 24, 24};
        cfg.order = 5;
        cfg.dispersion_correction = true;
        cfg.species.resize(2);
        cfg.species[0].name = "FRG"; cfg.species[0].pivot = PivotMode::COM;
        cfg.species[1].name = "HOH"; cfg.species[1].pivot = PivotMode::Site0;

        auto t_frg = make_poly_fragment(0.0);
        auto t_hoh = make_tip3p();
        auto host = make_protein_atp_mg_host();
        auto p_frg = place_molecules(t_frg, {{0.6, 0.7, 0.8}});
        auto p_hoh = place_molecules(t_hoh, {{2.4, 0.5, 2.4}, {0.5, 2.5, 0.6}});

        System sys(Box(cfg.box), {t_frg, t_hoh}, {p_frg, p_hoh}, cfg.species, cfg.cutoff, cfg.alpha, true);
        sys.set_host(host);
        const double d0 = sys.disp_energy();
        const double dd_ins = sys.delta_disp(1, +1);
        auto extra_w = place_molecules(t_hoh, {{2.6, 2.6, 2.6}});
        sys.insert(1, extra_w.data());
        const double d1 = sys.disp_energy();
        const double dd_del = sys.delta_disp(0, -1);
        sys.erase_swap_last(0, 0);
        const double d2 = sys.disp_energy();
        add("dispersion_nonzero", d0 < -1e-4 ? 0.0 : 1.0, 0.0);
        add("dispersion_delta_insert", std::fabs((d1 - d0) - dd_ins), 1e-13);
        add("dispersion_delta_delete", std::fabs((d2 - d1) - dd_del), 1e-13);
    }

    // 14. Fix #5: Parallel B-REX titration (titration_threads = 4) bit-identical to serial (= 1)
    //     with shared immutable SharedHost, Mesh, and CavityGrid!
    {
        Config cfg;
        cfg.box = {4.0, 4.0, 4.0};
        cfg.temperature = 300.0;
        cfg.cutoff = 1.0;
        cfg.alpha = 2.6;
        cfg.mesh = {32, 32, 32};
        cfg.order = 5;
        cfg.seed = 20261218ULL;
        cfg.dispersion_correction = true;
        cfg.cavity_bias = true;
        cfg.use_subbox = true;
        cfg.sacp_species = "HOH";
        cfg.sacp_b_axis = BAxis::Ref;
        cfg.sacp_b_ladder = {2.0, 1.0, 0.0, -1.0, -2.0, -3.0};
        cfg.sacp_steps_per_window = 200;
        cfg.sacp_equil_per_window = 50;
        cfg.sacp_blocks = 5;
        cfg.rex_every = 25;
        cfg.species.resize(1);
        cfg.species[0].name = "HOH";
        cfg.species[0].region = RegionKind::Sphere;
        cfg.species[0].sphere_center = {2.0, 2.0, 2.0};
        cfg.species[0].sphere_radius = 0.7;
        cfg.species[0].pivot = PivotMode::Site0;
        cfg.species[0].move_weights = {1, 1, 2, 2};
        cfg.species[0].max_molecules = 10;

        auto t_hoh = make_tip3p();
        auto host = make_protein_atp_mg_host();
        auto shared = build_shared_resources(cfg, {t_hoh}, {{}}, host);

        Config c1 = cfg; c1.titration_threads = 1;
        Config c4 = cfg; c4.titration_threads = 4;
        const TitrationResult r1 = run_titration(c1, shared);
        const TitrationResult r4 = run_titration(c4, shared);

        double max_mean_diff = 0.0;
        double max_swap_diff = 0.0;
        int acc_diff = 0;
        for (size_t w = 0; w < r1.mean_N.size(); ++w) {
            max_mean_diff = std::max(max_mean_diff, std::fabs(r1.mean_N[w] - r4.mean_N[w]));
            acc_diff += (r1.acc_ins[w] != r4.acc_ins[w]) + (r1.acc_del[w] != r4.acc_del[w]);
        }
        for (size_t w = 0; w < r1.swap_rates.size(); ++w)
            max_swap_diff = std::max(max_swap_diff, std::fabs(r1.swap_rates[w] - r4.swap_rates[w]));

        add("parallel_brex_vs_serial_meanN", max_mean_diff, 0.0);
        add("parallel_brex_vs_serial_accepts", static_cast<double>(acc_diff), 0.0);
        add("parallel_brex_vs_serial_swaps", max_swap_diff, 0.0);
        add("parallel_brex_running_drift", r4.max_drift_U, 1e-11);
    }

    bool all_ok = true;
    std::vector<Json> cj;
    for (const auto& c : checks) {
        all_ok = all_ok && c.pass;
        Json j;
        j.str("name", c.name).num("value", c.value).num("limit", c.limit).boolean("pass", c.pass);
        cj.push_back(j);
    }
    Json out;
    out.boolean("pass", all_ok).integer("n_checks", static_cast<long long>(checks.size())).arr("checks", cj);
    std::cout << out.dump() << std::endl;
    return all_ok ? 0 : 1;
}

}  // namespace dupme
