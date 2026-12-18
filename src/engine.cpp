// engine.cpp: multi-species GCMC/NVT driver with exact w_del/w_ins Hastings ratio, NaN-proof
// acceptance, steric clash short-circuit, exact fixed-host cavity bias, OpenDX occupancy grid,
// SACP sweep runner, and shared-memory multi-threaded B-REX equilibrium titration.
#include "engine.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <condition_variable>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <mutex>
#include <thread>

namespace dupme {

using Clock = std::chrono::steady_clock;
static double seconds(Clock::duration d) { return std::chrono::duration<double>(d).count(); }

const char* kind_name(MoveKind k) {
    switch (k) {
        case MoveKind::Insertion: return "insertion";
        case MoveKind::Deletion: return "deletion";
        case MoveKind::Translation: return "translation";
        case MoveKind::Rotation: return "rotation";
    }
    return "?";
}

// ------------------------------------------------------------------ CavityGrid
std::shared_ptr<const CavityGrid> CavityGrid::build(const Box& box, const SpeciesConfig& sc,
                                                    const SharedHost& host, double spacing,
                                                    double core_radius, double min_weight) {
    if (host.atoms.empty() || sc.move_weights[0] <= 0.0 || sc.move_weights[1] <= 0.0) return nullptr;
    const double r_core = std::min(core_radius, host.cutoff);
    auto cg = std::make_shared<CavityGrid>();
    cg->box = box;
    cg->region = sc.region;
    cg->center = sc.sphere_center;
    cg->radius = sc.sphere_radius;

    if (sc.region == RegionKind::Sphere) {
        for (int a = 0; a < 3; ++a) {
            if (2.0 * sc.sphere_radius >= box.L[a] - 2.0 * spacing) {
                return nullptr;  // sphere nearly fills periodic box; fall back to uniform sphere
            }
        }
        cg->h = {spacing, spacing, spacing};
        for (int a = 0; a < 3; ++a) {
            cg->n[a] = std::max(1, static_cast<int>(std::ceil(2.0 * sc.sphere_radius / spacing)));
            cg->half_span[a] = 0.5 * static_cast<double>(cg->n[a]) * spacing;
        }
        cg->vox_vol = spacing * spacing * spacing;
    } else {
        for (int a = 0; a < 3; ++a) {
            cg->n[a] = std::max(1, static_cast<int>(std::round(box.L[a] / spacing)));
            cg->h[a] = box.L[a] / static_cast<double>(cg->n[a]);
            cg->half_span[a] = 0.5 * box.L[a];
        }
        cg->vox_vol = cg->h[0] * cg->h[1] * cg->h[2];
    }

    const size_t total_vox = static_cast<size_t>(cg->n[0]) * cg->n[1] * cg->n[2];
    cg->weights.assign(total_vox, 0.0);
    cg->active_idx.reserve(total_vox);
    cg->active_cdf.reserve(total_vox);

    const double r_pad2 = (sc.sphere_radius + 1e-9) * (sc.sphere_radius + 1e-9);
    size_t n_open = 0, n_active = 0;
    double cum = 0.0;

    for (int ix = 0; ix < cg->n[0]; ++ix) {
        for (int iy = 0; iy < cg->n[1]; ++iy) {
            for (int iz = 0; iz < cg->n[2]; ++iz) {
                const size_t flat = (static_cast<size_t>(ix) * cg->n[1] + iy) * cg->n[2] + iz;
                Vec3 vc;
                if (sc.region == RegionKind::Sphere) {
                    const double lo_x = -cg->half_span.x + ix * cg->h.x, hi_x = lo_x + cg->h.x;
                    const double lo_y = -cg->half_span.y + iy * cg->h.y, hi_y = lo_y + cg->h.y;
                    const double lo_z = -cg->half_span.z + iz * cg->h.z, hi_z = lo_z + cg->h.z;
                    const double dx = (0.0 < lo_x) ? lo_x : (0.0 > hi_x ? -hi_x : 0.0);
                    const double dy = (0.0 < lo_y) ? lo_y : (0.0 > hi_y ? -hi_y : 0.0);
                    const double dz = (0.0 < lo_z) ? lo_z : (0.0 > hi_z ? -hi_z : 0.0);
                    if (dx * dx + dy * dy + dz * dz > r_pad2) continue;  // 100% outside sphere
                    vc = sc.sphere_center + Vec3{lo_x + 0.5 * cg->h.x, lo_y + 0.5 * cg->h.y, lo_z + 0.5 * cg->h.z};
                } else {
                    vc = Vec3{(ix + 0.5) * cg->h.x, (iy + 0.5) * cg->h.y, (iz + 0.5) * cg->h.z};
                }
                const bool blocked = host.any_lj_within(vc, r_core);
                const double w = blocked ? min_weight : 1.0;
                cg->weights[flat] = w;
                cum += w;
                cg->active_idx.push_back(static_cast<int>(flat));
                cg->active_cdf.push_back(cum);
                ++n_active;
                if (!blocked) ++n_open;
            }
        }
    }
    if (n_active == 0 || cum <= 0.0) return nullptr;
    cg->total_W = cum;
    cg->eff_volume = cum * cg->vox_vol;
    cg->open_fraction = static_cast<double>(n_open) / static_cast<double>(n_active);
    return cg;
}

bool CavityGrid::sample(double u_vox, double ux, double uy, double uz, Vec3& out_origin) const {
    const double target = u_vox * total_W;
    auto it = std::upper_bound(active_cdf.begin(), active_cdf.end(), target);
    const size_t pos = (it == active_cdf.end()) ? (active_idx.size() - 1)
                                                : static_cast<size_t>(it - active_cdf.begin());
    const int flat = active_idx[pos];
    const int iz = flat % n[2];
    const int iy = (flat / n[2]) % n[1];
    const int ix = flat / (n[1] * n[2]);

    if (region == RegionKind::Sphere) {
        const Vec3 d{-half_span.x + (ix + ux) * h.x,
                     -half_span.y + (iy + uy) * h.y,
                     -half_span.z + (iz + uz) * h.z};
        if (dot(d, d) > radius * radius) return false;
        out_origin = center + d;
        return true;
    }
    out_origin = Vec3{(ix + ux) * h.x, (iy + uy) * h.y, (iz + uz) * h.z};
    return true;
}

double CavityGrid::weight_of(Vec3 origin) const {
    int idx[3];
    if (region == RegionKind::Sphere) {
        const Vec3 d = box.minimg(origin - center);
        for (int a = 0; a < 3; ++a) {
            int i = static_cast<int>(std::floor((d[a] + half_span[a]) / h[a]));
            idx[a] = std::max(0, std::min(n[a] - 1, i));
        }
    } else {
        for (int a = 0; a < 3; ++a) {
            double t = origin[a] * box.invL[a];
            t -= std::floor(t);
            idx[a] = std::max(0, std::min(n[a] - 1, static_cast<int>(t * n[a])));
        }
    }
    return weights[(static_cast<size_t>(idx[0]) * n[1] + idx[1]) * n[2] + idx[2]];
}

// ------------------------------------------------------------------ OccupancyGrid (OpenDX)
OccupancyGrid::OccupancyGrid(Vec3 box, Vec3 origin, Vec3 extent, double spacing)
    : box_(box), origin_(origin), spacing_(spacing) {
    for (int a = 0; a < 3; ++a) n_[a] = std::max(1, static_cast<int>(std::ceil(extent[a] / spacing)));
    counts_.assign(static_cast<size_t>(n_[0]) * n_[1] * n_[2], 0.0);
}

void OccupancyGrid::accumulate(Vec3 pos) {
    if (counts_.empty()) return;
    int idx[3];
    for (int a = 0; a < 3; ++a) {
        double d = pos[a] - origin_[a];
        if (n_[a] * spacing_ >= box_[a] - 1e-9) {
            d -= box_[a] * std::floor(d / box_[a]);
        } else {
            const double center = origin_[a] + 0.5 * n_[a] * spacing_;
            double dc = pos[a] - center;
            dc -= box_[a] * std::nearbyint(dc / box_[a]);
            d = dc + 0.5 * n_[a] * spacing_;
        }
        const int i = static_cast<int>(std::floor(d / spacing_));
        if (i < 0 || i >= n_[a]) return;
        idx[a] = i;
    }
    counts_[(static_cast<size_t>(idx[0]) * n_[1] + idx[1]) * n_[2] + idx[2]] += 1.0;
}

void OccupancyGrid::write_dx(const std::string& path, const std::string& label) const {
    if (path.empty() || counts_.empty()) return;
    FILE* fp = std::fopen(path.c_str(), "w");
    require(fp != nullptr, "cannot write OpenDX grid " + path);
    const double hA = spacing_ * 10.0;
    const double norm = n_frames_ > 0 ? 1.0 / static_cast<double>(n_frames_) : 1.0;
    std::fprintf(fp, "# dupme_gcmc occupancy grid (%s, frames=%lld, units=molecules/voxel/frame)\n",
                 label.c_str(), n_frames_);
    std::fprintf(fp, "object 1 class gridpositions counts %d %d %d\n", n_[0], n_[1], n_[2]);
    std::fprintf(fp, "origin %.6f %.6f %.6f\n", origin_.x * 10.0, origin_.y * 10.0, origin_.z * 10.0);
    std::fprintf(fp, "delta %.6f 0.000000 0.000000\n", hA);
    std::fprintf(fp, "delta 0.000000 %.6f 0.000000\n", hA);
    std::fprintf(fp, "delta 0.000000 0.000000 %.6f\n", hA);
    std::fprintf(fp, "object 2 class gridconnections counts %d %d %d\n", n_[0], n_[1], n_[2]);
    std::fprintf(fp, "object 3 class array type double rank 0 items %zu data follows\n", counts_.size());
    for (size_t i = 0; i < counts_.size(); ++i) {
        std::fprintf(fp, "%.8g%c", counts_[i] * norm, ((i + 1) % 3 == 0 || i + 1 == counts_.size()) ? '\n' : ' ');
    }
    std::fprintf(fp, "attribute \"dep\" string \"positions\"\n");
    std::fprintf(fp, "object \"regular positions regular connections\" class field\n");
    std::fprintf(fp, "component \"positions\" value 1\n");
    std::fprintf(fp, "component \"connections\" value 2\n");
    std::fprintf(fp, "component \"data\" value 3\n");
    std::fclose(fp);
}

static OccupancyGrid make_grid_for_species(const Config& cfg, int sp) {
    if (cfg.grid_dx.empty()) return OccupancyGrid();
    const auto& sc = cfg.species[sp];
    if (sc.region == RegionKind::Sphere) {
        const double r = sc.sphere_radius + cfg.grid_spacing;
        Vec3 orig{sc.sphere_center.x - r, sc.sphere_center.y - r, sc.sphere_center.z - r};
        Vec3 ext{2.0 * r, 2.0 * r, 2.0 * r};
        return OccupancyGrid(cfg.box, orig, ext, cfg.grid_spacing);
    }
    return OccupancyGrid(cfg.box, Vec3{0, 0, 0}, cfg.box, cfg.grid_spacing);
}

// ------------------------------------------------------------------ SharedResources
SharedResources build_shared_resources(const Config& cfg, std::vector<MolTemplate> templates,
                                       std::vector<std::vector<Vec3>> positions,
                                       const std::vector<HostSite>& host) {
    SharedResources res;
    res.templates = std::move(templates);
    res.initial_positions = std::move(positions);
    const Box box(cfg.box);
    if (!host.empty()) res.host = SharedHost::build(box, cfg.cutoff, cfg.alpha, host);
    res.mesh = std::make_shared<Mesh>(cfg.box, cfg.mesh, cfg.alpha, cfg.order);
    res.cavities.resize(cfg.species.size());
    if (cfg.cavity_bias && res.host) {
        for (size_t sp = 0; sp < cfg.species.size(); ++sp) {
            res.cavities[sp] = CavityGrid::build(box, cfg.species[sp], *res.host,
                                                 cfg.cavity_grid_spacing, cfg.cavity_core_radius,
                                                 cfg.cavity_min_weight);
        }
    }
    return res;
}

SharedResources load_shared_resources(const Config& cfg) {
    std::vector<MolTemplate> tmpls;
    std::vector<std::vector<Vec3>> pos_list;
    tmpls.reserve(cfg.species.size());
    pos_list.reserve(cfg.species.size());
    for (const auto& sc : cfg.species) {
        tmpls.push_back(read_template(sc.template_file, sc.name));
        std::vector<Vec3> pos;
        if (!sc.positions_file.empty()) pos = read_positions(sc.positions_file);
        pos_list.push_back(std::move(pos));
    }
    std::vector<HostSite> host;
    if (!cfg.host_file.empty()) host = read_host(cfg.host_file);
    return build_shared_resources(cfg, std::move(tmpls), std::move(pos_list), host);
}

// ------------------------------------------------------------------ Engine
Engine::Engine(const Config& c, std::vector<MolTemplate> templates,
               std::vector<std::vector<Vec3>> positions, bool compute_energy,
               const std::vector<HostSite>& host)
    : cfg(c),
      sys(Box(c.box), std::move(templates), std::move(positions), c.species, c.cutoff, c.alpha,
          c.dispersion_correction),
      mesh_ptr(std::make_shared<Mesh>(c.box, c.mesh, c.alpha, c.order)),
      mesh(*mesh_ptr),
      beta(1.0 / (kBoltzmann * c.temperature)) {
    if (!host.empty()) sys.set_host(host);
    cavities_.resize(cfg.species.size());
    if (cfg.cavity_bias && sys.shared_host()) {
        for (size_t sp = 0; sp < cfg.species.size(); ++sp) {
            cavities_[sp] = CavityGrid::build(sys.box(), cfg.species[sp], *sys.shared_host(),
                                              cfg.cavity_grid_spacing, cfg.cavity_core_radius,
                                              cfg.cavity_min_weight);
        }
    }
    finish_init(compute_energy);
}

Engine::Engine(const Config& c, const SharedResources& shared, bool compute_energy)
    : cfg(c),
      sys(Box(c.box), shared.templates, shared.initial_positions, c.species, c.cutoff, c.alpha,
          c.dispersion_correction),
      mesh_ptr(shared.mesh),
      mesh(*mesh_ptr),
      beta(1.0 / (kBoltzmann * c.temperature)),
      cavities_(shared.cavities) {
    if (shared.host) sys.set_shared_host(shared.host);
    finish_init(compute_energy);
}

void Engine::finish_init(bool compute_energy) {
    species_B_.resize(cfg.species.size());
    for (size_t sp = 0; sp < cfg.species.size(); ++sp)
        species_B_[sp] = cfg.species[sp].effective_B(cfg.box, cfg.v_ref);
    for (int sp = 0; sp < sys.n_species(); ++sp) {
        if (cfg.species[sp].region == RegionKind::Sphere) {
            require(cfg.species[sp].sphere_radius > 0.0, "sphere radius must be > 0");
            sys.partition_stationary(sp, [this, sp](Vec3 p) { return in_region(sp, p); });
        }
    }
    recip = make_recip(cfg, mesh, sys);
    recip->initialize(sys);
    if (compute_energy) U = scratch_mode();
}

void Engine::reset_species_empty(int sp) {
    sys.clear_mobile(sp);
    recip->initialize(sys);
    U = scratch_mode();
}

bool Engine::in_region(int sp, Vec3 p) const {
    const auto& sc = cfg.species[sp];
    if (sc.region == RegionKind::Box) return true;
    const Vec3 d = sys.box().minimg(p - sc.sphere_center);
    return dot(d, d) <= sc.sphere_radius * sc.sphere_radius;
}

EnergyTerms Engine::scratch_pme() const {
    EnergyTerms t = sys.terms_cells();
    t.rec = pme_energy(mesh, sys);
    return t;
}

EnergyTerms Engine::scratch_mode() const {
    EnergyTerms t = sys.terms_cells();
    t.rec = recip->scratch_energy(sys);
    return t;
}

void Engine::draw(Xoshiro256& rng, double* u) const {
    for (int i = 0; i < kDrawsPerStep; ++i) u[i] = rng.uniform();
}

void Engine::wrap(int sp, std::vector<Vec3>& pose) const {
    const Box& b = sys.box();
    const Vec3 orig = sys.pose_origin(sp, pose.data());
    for (int a = 0; a < 3; ++a) {
        const double n = std::floor(orig[a] * b.invL[a]);
        if (n != 0.0)
            for (auto& p : pose) p[a] -= n * b.L[a];
    }
}

Proposal Engine::propose(const double* u) const {
    Proposal P;
    const int nsp = sys.n_species();
    double total_w = 0.0;
    for (int sp = 0; sp < nsp; ++sp) total_w += cfg.species[sp].total_move_weight();

    const double x = u[0] * total_w;
    double c = 0.0;
    int chosen_sp = nsp - 1;
    int chosen_k = 3;
    bool found = false;
    for (int sp = 0; sp < nsp && !found; ++sp) {
        const auto& w = cfg.species[sp].move_weights;
        for (int k = 0; k < 4; ++k) {
            c += w[k];
            if (w[k] > 0.0 && x < c) {
                chosen_sp = sp;
                chosen_k = k;
                found = true;
                break;
            }
        }
    }
    P.sp = chosen_sp;
    P.kind = static_cast<MoveKind>(chosen_k);
    P.u_acc = u[8];

    const auto& sc = cfg.species[P.sp];
    const int N = sys.n_mobile(P.sp);
    const int ns = sys.ns(P.sp);
    const auto& tmpl = sys.tmpl(P.sp);
    const auto& T = tmpl.sites;

    if (P.kind == MoveKind::Insertion) {
        if (sc.max_molecules > 0 && N >= sc.max_molecules) {
            P.possible = false;
            P.saturated = true;
            return P;
        }
        Vec3 o;
        if (cavity_bias_active(P.sp)) {
            if (!cavities_[P.sp]->sample(u[9], u[2], u[3], u[4], o)) {
                P.possible = false;
                return P;
            }
        } else if (sc.region == RegionKind::Box) {
            o = {u[2] * cfg.box.x, u[3] * cfg.box.y, u[4] * cfg.box.z};
        } else {
            const double r = sc.sphere_radius * std::cbrt(u[2]);
            const double cz = 2.0 * u[3] - 1.0, ph = 2.0 * kPi * u[4];
            const double sz = std::sqrt(std::max(0.0, 1.0 - cz * cz));
            o = sc.sphere_center + r * Vec3{sz * std::cos(ph), sz * std::sin(ph), cz};
        }
        // Uniform random unit quaternion (Shoemake) from u[5..7].
        const double a = std::sqrt(1.0 - u[5]), b = std::sqrt(u[5]);
        const double qx = a * std::sin(2 * kPi * u[6]), qy = a * std::cos(2 * kPi * u[6]);
        const double qz = b * std::sin(2 * kPi * u[7]), qw = b * std::cos(2 * kPi * u[7]);
        const double R[3][3] = {
            {1 - 2 * (qy * qy + qz * qz), 2 * (qx * qy - qz * qw), 2 * (qx * qz + qy * qw)},
            {2 * (qx * qy + qz * qw), 1 - 2 * (qx * qx + qz * qz), 2 * (qy * qz - qx * qw)},
            {2 * (qx * qz - qy * qw), 2 * (qy * qz + qx * qw), 1 - 2 * (qx * qx + qy * qy)}};
        const Vec3 anchor = (sys.pivot(P.sp) == PivotMode::COM) ? tmpl.local_com : T[0].local;
        P.newpose.resize(ns);
        for (int s = 0; s < ns; ++s) {
            const Vec3 l = T[s].local - anchor;
            P.newpose[s] = o + Vec3{R[0][0] * l.x + R[0][1] * l.y + R[0][2] * l.z,
                                    R[1][0] * l.x + R[1][1] * l.y + R[1][2] * l.z,
                                    R[2][0] * l.x + R[2][1] * l.y + R[2][2] * l.z};
        }
        if (sys.pivot(P.sp) == PivotMode::Site0) P.newpose[0] = o;
        wrap(P.sp, P.newpose);
        if (sc.region == RegionKind::Sphere && !in_region(P.sp, sys.pose_origin(P.sp, P.newpose.data()))) {
            P.possible = false;
            return P;
        }
        P.has_new = true;
        return P;
    }

    if (N == 0) {
        P.possible = false;
        return P;
    }
    P.mol = sys.n_stationary(P.sp) + std::min(N - 1, static_cast<int>(u[1] * N));
    P.oldpose.assign(sys.pose(P.sp, P.mol), sys.pose(P.sp, P.mol) + ns);
    P.has_old = true;
    if (P.kind == MoveKind::Deletion) return P;

    P.newpose = P.oldpose;
    if (P.kind == MoveKind::Translation) {
        const Vec3 d{(2.0 * u[2] - 1.0) * sc.max_translation,
                     (2.0 * u[3] - 1.0) * sc.max_translation,
                     (2.0 * u[4] - 1.0) * sc.max_translation};
        for (auto& p : P.newpose) p = p + d;
    } else if (ns > 1) {
        const double theta = (2.0 * u[2] - 1.0) * sc.max_rotation_deg * kPi / 180.0;
        const double cz = 2.0 * u[3] - 1.0, ph = 2.0 * kPi * u[4];
        const double sz = std::sqrt(std::max(0.0, 1.0 - cz * cz));
        const Vec3 axis{sz * std::cos(ph), sz * std::sin(ph), cz};
        const double ct = std::cos(theta), st = std::sin(theta);
        const Vec3 o = sys.pose_origin(P.sp, P.oldpose.data());
        for (int s = 0; s < ns; ++s) {
            if (sys.pivot(P.sp) == PivotMode::Site0 && s == 0) continue;
            const Vec3 v = P.oldpose[s] - o;
            P.newpose[s] = o + (ct * v + st * cross(axis, v) + ((1.0 - ct) * dot(axis, v)) * axis);
        }
    }
    wrap(P.sp, P.newpose);
    P.has_new = true;
    if (!in_region(P.sp, sys.pose_origin(P.sp, P.newpose.data()))) P.possible = false;
    return P;
}

StepResult Engine::step(const Proposal& P) {
    StepResult r;
    r.sp = P.sp;
    r.kind = P.kind;
    r.saturated = P.saturated;
    const double nan = std::numeric_limits<double>::quiet_NaN();
    r.dU = r.dU_rec = r.dU_real = r.dU_lj = r.dU_bg = nan;
    const int N = sys.n_mobile(P.sp);
    r.n_after = N;
    if (!P.possible) return r;

    const auto& sc = cfg.species[P.sp];
    const double B = species_B_[P.sp];
    const Vec3* np = P.has_new ? P.newpose.data() : nullptr;
    const Vec3* op = P.has_old ? P.oldpose.data() : nullptr;

    // Conservative hard steric-clash early-rejection threshold (kJ/mol):
    // far above any physically possible electrostatic stabilization, guaranteeing exp(-beta * dU) == 0.0
    // in IEEE-754 double while short-circuiting dead protein clashes BEFORE recip->price().
    const double min_box = std::min({cfg.box.x, cfg.box.y, cfg.box.z});
    const double q_scale = 10.0 * std::fabs(sys.self_per_molecule(P.sp)) +
                           20.0 * kCoulomb * std::fabs(sys.net_charge(P.sp)) *
                               (std::fabs(sys.total_charge()) + std::fabs(sys.net_charge(P.sp))) / min_box;
    const double clash_lj_limit = std::max(1.0e4, (std::max(0.0, B) + 2000.0) / beta + q_scale + 5000.0);

    PairSums pn, po;
    if (P.kind == MoveKind::Insertion) {
        if (np) {
            pn = sys.pose_vs_rest(P.sp, np, P.mol, clash_lj_limit);
            if (pn.overlap) {
                ++n_clash_rejected;
                r.dU = std::numeric_limits<double>::infinity();
                return r;
            }
        }
    } else {
        if (op) {
            po = sys.pose_vs_rest(P.sp, op, P.mol, 0.0);
            if (po.overlap || !std::isfinite(po.lj) || !std::isfinite(po.real)) {
                return r;
            }
        }
        if (np) {
            const double disp_clash = po.lj + clash_lj_limit;
            pn = sys.pose_vs_rest(P.sp, np, P.mol, disp_clash > 0.0 ? disp_clash : clash_lj_limit);
            if (pn.overlap) {
                ++n_clash_rejected;
                r.dU = std::numeric_limits<double>::infinity();
                return r;
            }
        }
    }

    const double dlj = pn.lj - po.lj;
    const double dreal = pn.real - po.real;

    double dexcl = 0.0, de14 = 0.0, dintra_nb = 0.0;
    if (P.kind == MoveKind::Insertion) {
        const IntraTerms it = sys.intra_terms(P.sp, np);
        dexcl = it.excl; de14 = it.e14; dintra_nb = it.intra_nb;
    } else if (P.kind == MoveKind::Deletion) {
        const IntraTerms it = sys.intra_terms(P.sp, op);
        dexcl = -it.excl; de14 = -it.e14; dintra_nb = -it.intra_nb;
    }

    const double ddisp = P.kind == MoveKind::Insertion ? sys.delta_disp(P.sp, +1)
                         : P.kind == MoveKind::Deletion ? sys.delta_disp(P.sp, -1) : 0.0;
    const double dself = P.kind == MoveKind::Insertion ? sys.self_per_molecule(P.sp)
                         : P.kind == MoveKind::Deletion ? -sys.self_per_molecule(P.sp) : 0.0;
    const double dq = P.kind == MoveKind::Insertion ? sys.net_charge(P.sp)
                      : P.kind == MoveKind::Deletion ? -sys.net_charge(P.sp) : 0.0;
    const double dbg = sys.delta_bg(dq);

    const auto t0 = Clock::now();
    const double drec = recip->price(sys, P.sp, np, op, P.mol);
    t_rec += seconds(Clock::now() - t0);
    ++n_priced;

    const double dU_sys = dlj + dreal + dexcl + de14 + dintra_nb + ddisp + dself + dbg + drec;
    const double dgas = P.kind == MoveKind::Insertion ? -sys.gas_ref(P.sp)
                        : P.kind == MoveKind::Deletion ? +sys.gas_ref(P.sp) : 0.0;
    const double dU_gcmc = dU_sys + dgas;

    r.dU = dU_gcmc;
    r.dU_rec = drec;
    r.dU_real = dreal;
    r.dU_lj = dlj;
    r.dU_bg = dbg;

    // Guard against NaN / +/-inf energy poisoning (std::min(1.0, NaN) would return 1.0!).
    if (!std::isfinite(dU_gcmc)) return r;

    const double w_ins = sc.move_weights[0];
    const double w_del = sc.move_weights[1];
    double acc = 0.0;
    switch (P.kind) {
        case MoveKind::Insertion: {
            const double w_ratio = (w_ins > 0.0 && w_del > 0.0) ? (w_del / w_ins) : 1.0;
            double cav_ratio = 1.0;
            if (cavity_bias_active(P.sp)) {
                const double w_vox = cavities_[P.sp]->weight_of(sys.pose_origin(P.sp, np));
                if (w_vox <= 0.0) return r;
                cav_ratio = cavities_[P.sp]->eff_volume / (sc.region_volume(cfg.box) * w_vox);
            }
            acc = w_ratio * cav_ratio * std::exp(B - beta * dU_gcmc) / static_cast<double>(N + 1);
            break;
        }
        case MoveKind::Deletion: {
            const double w_ratio = (w_ins > 0.0 && w_del > 0.0) ? (w_ins / w_del) : 1.0;
            double cav_ratio = 1.0;
            if (cavity_bias_active(P.sp)) {
                const double w_vox = cavities_[P.sp]->weight_of(sys.pose_origin(P.sp, op));
                if (w_vox <= 0.0) return r;
                cav_ratio = (sc.region_volume(cfg.box) * w_vox) / cavities_[P.sp]->eff_volume;
            }
            acc = w_ratio * cav_ratio * static_cast<double>(N) * std::exp(-B - beta * dU_gcmc);
            break;
        }
        default:
            acc = std::exp(-beta * dU_gcmc);
            break;
    }
    if (std::isnan(acc)) return r;
    r.accepted = (acc >= 1.0) || (P.u_acc < acc);

    if (r.accepted) {
        recip->accept();
        if (P.kind == MoveKind::Insertion) sys.insert(P.sp, np);
        else if (P.kind == MoveKind::Deletion) sys.erase_swap_last(P.sp, P.mol);
        else sys.replace(P.sp, P.mol, np);
        U.lj += dlj;
        U.real += dreal;
        U.excl += dexcl;
        U.e14 += de14;
        U.intra_nb += dintra_nb;
        U.disp += ddisp;
        U.self += dself;
        U.bg += dbg;
        U.rec += drec;
    }
    const auto t1 = Clock::now();
    if (recip->refresh_due()) recip->refresh();
    t_refresh += seconds(Clock::now() - t1);
    r.n_after = sys.n_mobile(P.sp);
    return r;
}

std::string terms_json(const EnergyTerms& t, int nmol_total) {
    Json j;
    j.num("U_LJ", t.lj)
        .num("U_real", t.real)
        .num("U_excl", t.excl)
        .num("U_14", t.e14)
        .num("U_intra_nb", t.intra_nb)
        .num("U_disp", t.disp)
        .num("U_self", t.self)
        .num("U_host_self", t.host_self)
        .num("U_bg", t.bg)
        .num("U_rec", t.rec)
        .num("U_openmm_direct", t.openmm_direct())
        .num("U_openmm_recip", t.openmm_recip())
        .num("U_total", t.total())
        .integer("n_molecules", nmol_total);
    return j.dump();
}

static void write_text(const std::string& path, const std::string& text) {
    if (path.empty()) return;
    std::ofstream out(path);
    require(static_cast<bool>(out), "cannot write " + path);
    out << text << '\n';
}

std::unique_ptr<Engine> load_engine(const Config& cfg, bool compute_energy) {
    const SharedResources shared = load_shared_resources(cfg);
    return std::make_unique<Engine>(cfg, shared, compute_energy);
}

// ------------------------------------------------------------------ energy
int energy_command(const Config& cfg) {
    auto ep = load_engine(cfg, true);
    Engine& e = *ep;
    const EnergyTerms t = e.scratch_pme();
    std::vector<Json> sp_info;
    for (int sp = 0; sp < e.sys.n_species(); ++sp) {
        Json sj;
        sj.str("name", cfg.species[sp].name)
            .integer("sites_per_mol", e.sys.ns(sp))
            .integer("n_molecules", e.sys.nmol(sp))
            .integer("n_mobile", e.sys.n_mobile(sp))
            .num("net_charge", e.sys.net_charge(sp))
            .num("gas_reference", e.sys.gas_ref(sp))
            .num("B", e.species_B(sp))
            .num("B_ref", e.species_B_ref(sp));
        sp_info.push_back(sj);
    }
    Json j;
    j.num("U_LJ", t.lj)
        .num("U_real", t.real)
        .num("U_excl", t.excl)
        .num("U_14", t.e14)
        .num("U_intra_nb", t.intra_nb)
        .num("U_disp", t.disp)
        .num("U_self", t.self)
        .num("U_host_self", t.host_self)
        .num("U_bg", t.bg)
        .num("U_rec", t.rec)
        .num("U_openmm_direct", t.openmm_direct())
        .num("U_openmm_recip", t.openmm_recip())
        .num("U_total", t.total())
        .boolean("dispersion_correction", cfg.dispersion_correction)
        .integer("n_molecules", e.sys.total_molecules())
        .integer("host_sites", e.sys.n_host())
        .num("host_net_charge", e.sys.host_net_charge())
        .num("total_net_charge", e.sys.total_charge())
        .arr("species", sp_info);
    if (cfg.recip_mode == RecipMode::SF) j.num("U_rec_sf", e.recip->scratch_energy(e.sys));
    const std::string s = j.dump();
    std::cout << s << std::endl;
    write_text(cfg.summary_file, s);
    return 0;
}

// ------------------------------------------------------------------ run
int run_command(const Config& cfg) {
    auto ep = load_engine(cfg, true);
    Engine& e = *ep;
    Xoshiro256 rng(cfg.seed);

    FILE* log = nullptr;
    if (!cfg.moves_log.empty()) {
        log = std::fopen(cfg.moves_log.c_str(), "w");
        require(log != nullptr, "cannot write " + cfg.moves_log);
        std::setvbuf(log, nullptr, _IOFBF, 1 << 20);
        std::fprintf(log, "# step species kind accepted N dU_total dU_rec dU_real dU_lj\n");
    }
    FILE* trace = nullptr;
    if (!cfg.trace_file.empty()) {
        trace = std::fopen(cfg.trace_file.c_str(), "w");
        require(trace != nullptr, "cannot write " + cfg.trace_file);
        std::fprintf(trace, "# step");
        for (const auto& sc : cfg.species) std::fprintf(trace, " N_%s", sc.name.c_str());
        std::fprintf(trace, " U_total\n");
    }
    FILE* pdb = nullptr;
    if (!cfg.pdb_file.empty() && cfg.pdb_every > 0) {
        pdb = std::fopen(cfg.pdb_file.c_str(), "w");
        require(pdb != nullptr, "cannot write " + cfg.pdb_file);
    }

    const int grid_sp = cfg.resolve_species_index(cfg.grid_species.empty() ? cfg.sacp_species : cfg.grid_species);
    OccupancyGrid grid = make_grid_for_species(cfg, grid_sp);

    const EnergyTerms U0 = e.U;
    const int nmol0 = e.sys.total_molecules();
    const int nsp = e.sys.n_species();

    std::vector<std::array<long long, 4>> attempted(nsp, {0, 0, 0, 0}), accepted(nsp, {0, 0, 0, 0});
    std::vector<std::array<long long, 4>> p_attempted(nsp, {0, 0, 0, 0}), p_accepted(nsp, {0, 0, 0, 0});
    std::vector<long long> saturated(nsp, 0);
    std::vector<double> meanN(nsp, 0.0), m2N(nsp, 0.0), p_meanN(nsp, 0.0), p_m2N(nsp, 0.0);
    double meanU = 0.0;
    long long p_steps = 0, p_priced0 = 0;
    double p_rec0 = 0.0, p_ref0 = 0.0;
    int pdb_model = 0;

    std::uint64_t hash = 1469598103934665603ULL;
    auto mix = [&hash](std::uint64_t v) {
        for (int b = 0; b < 8; ++b) { hash ^= (v >> (8 * b)) & 0xff; hash *= 1099511628211ULL; }
    };

    double u[kDrawsPerStep];
    Clock::time_point p_start;
    const auto start = Clock::now();
    if (cfg.equilibration_steps <= 0) p_start = start;

    for (long long step = 1; step <= cfg.steps; ++step) {
        if (step == cfg.equilibration_steps + 1 && cfg.equilibration_steps > 0) {
            p_start = Clock::now();
            p_rec0 = e.t_rec;
            p_ref0 = e.t_refresh;
            p_priced0 = e.n_priced;
        }
        e.draw(rng, u);
        const Proposal P = e.propose(u);
        const StepResult r = e.step(P);
        const int k = static_cast<int>(r.kind);
        ++attempted[r.sp][k];
        accepted[r.sp][k] += r.accepted;
        if (r.saturated) ++saturated[r.sp];

        mix(static_cast<std::uint64_t>(step));
        mix(static_cast<std::uint64_t>(r.sp) * 8 + static_cast<std::uint64_t>(k) * 2 + (r.accepted ? 1 : 0));

        for (int sp = 0; sp < nsp; ++sp) {
            const double x = e.sys.n_mobile(sp);
            const double d = x - meanN[sp];
            meanN[sp] += d / step;
            m2N[sp] += d * (x - meanN[sp]);
        }
        meanU += (e.U.total() - meanU) / step;

        if (step > cfg.equilibration_steps) {
            ++p_steps;
            ++p_attempted[r.sp][k];
            p_accepted[r.sp][k] += r.accepted;
            for (int sp = 0; sp < nsp; ++sp) {
                const double x = e.sys.n_mobile(sp);
                const double dp = x - p_meanN[sp];
                p_meanN[sp] += dp / p_steps;
                p_m2N[sp] += dp * (x - p_meanN[sp]);
            }
            if (grid.active() && (cfg.pdb_every <= 0 || step % std::max<long long>(1, cfg.pdb_every / 10) == 0)) {
                for (int m = e.sys.n_stationary(grid_sp); m < e.sys.nmol(grid_sp); ++m)
                    grid.accumulate(e.sys.pose_origin(grid_sp, e.sys.pose(grid_sp, m)));
                grid.next_frame();
            }
        }
        if (trace && cfg.trace_every > 0 && step % cfg.trace_every == 0) {
            std::fprintf(trace, "%lld", step);
            for (int sp = 0; sp < nsp; ++sp) std::fprintf(trace, " %d", e.sys.n_mobile(sp));
            std::fprintf(trace, " %s\n", fmt17(e.U.total()).c_str());
        }
        if (pdb && step % cfg.pdb_every == 0) {
            ++pdb_model;
            char rem[256];
            std::snprintf(rem, sizeof rem, "step=%lld N0=%d B0=%.4f B_ref0=%.4f U=%.6f",
                          step, e.sys.n_mobile(0), e.species_B(0), e.species_B_ref(0), e.U.total());
            e.sys.write_pdb_model(pdb, pdb_model, rem, cfg.pdb_include_host);
        }
        if (log && (cfg.moves_log_max_steps < 0 || step <= cfg.moves_log_max_steps)) {
            std::fprintf(log, "%lld %s %s %d %d %s %s %s %s\n", step, cfg.species[r.sp].name.c_str(),
                         kind_name(r.kind), r.accepted ? 1 : 0, r.n_after, fmt17(r.dU).c_str(),
                         fmt17(r.dU_rec).c_str(), fmt17(r.dU_real).c_str(), fmt17(r.dU_lj).c_str());
        }
    }
    const auto end = Clock::now();
    const double wall = seconds(end - start);
    const double p_wall = p_steps > 0 ? seconds(end - p_start) : 0.0;
    if (log) std::fclose(log);
    if (trace) std::fclose(trace);
    if (pdb) std::fclose(pdb);
    if (grid.active()) grid.write_dx(cfg.grid_dx, cfg.species[grid_sp].name);

    char hbuf[32];
    std::snprintf(hbuf, sizeof hbuf, "%016llx", static_cast<unsigned long long>(hash));

    const EnergyTerms scratch = e.scratch_mode();
    const EnergyTerms scratch_pme = e.scratch_pme();

    long long tot_att[4] = {0, 0, 0, 0}, tot_acc[4] = {0, 0, 0, 0};
    long long tot_patt[4] = {0, 0, 0, 0}, tot_pacc[4] = {0, 0, 0, 0};
    std::vector<Json> sp_json;
    for (int sp = 0; sp < nsp; ++sp) {
        Json sa, sc, psa, psc;
        for (int k = 0; k < 4; ++k) {
            tot_att[k] += attempted[sp][k];
            tot_acc[k] += accepted[sp][k];
            tot_patt[k] += p_attempted[sp][k];
            tot_pacc[k] += p_accepted[sp][k];
            sa.integer(kind_name(static_cast<MoveKind>(k)), attempted[sp][k]);
            sc.integer(kind_name(static_cast<MoveKind>(k)), accepted[sp][k]);
            psa.integer(kind_name(static_cast<MoveKind>(k)), p_attempted[sp][k]);
            psc.integer(kind_name(static_cast<MoveKind>(k)), p_accepted[sp][k]);
        }
        Json sj;
        sj.str("name", cfg.species[sp].name)
            .num("B", e.species_B(sp))
            .num("B_ref", e.species_B_ref(sp))
            .integer("n_stationary", e.sys.n_stationary(sp))
            .integer("final_N", e.sys.n_mobile(sp))
            .integer("final_molecules", e.sys.nmol(sp))
            .num("mean_N", meanN[sp])
            .num("var_N", cfg.steps > 0 ? m2N[sp] / cfg.steps : 0.0)
            .num("prod_mean_N", p_meanN[sp])
            .num("prod_var_N", p_steps > 0 ? p_m2N[sp] / p_steps : 0.0)
            .integer("saturated_attempts", saturated[sp])
            .boolean("cavity_bias_active", e.cavity_bias_active(sp))
            .obj("attempted", sa)
            .obj("accepted", sc)
            .obj("prod_attempted", psa)
            .obj("prod_accepted", psc);
        sp_json.push_back(sj);
        if (!cfg.species[sp].final_positions.empty())
            write_positions(cfg.species[sp].final_positions, e.sys.positions(sp));
    }

    Json att, acc, patt, pacc, prod;
    for (int k = 0; k < 4; ++k) {
        att.integer(kind_name(static_cast<MoveKind>(k)), tot_att[k]);
        acc.integer(kind_name(static_cast<MoveKind>(k)), tot_acc[k]);
        patt.integer(kind_name(static_cast<MoveKind>(k)), tot_patt[k]);
        pacc.integer(kind_name(static_cast<MoveKind>(k)), tot_pacc[k]);
    }
    prod.integer("steps", p_steps)
        .obj("attempted", patt)
        .obj("accepted", pacc)
        .num("mean_N", p_meanN[0])
        .num("var_N", p_steps > 0 ? p_m2N[0] / p_steps : 0.0)
        .num("wall_time_s", p_wall)
        .num("wall_time_recip_pricing_s", e.t_rec - p_rec0)
        .num("wall_time_refresh_s", e.t_refresh - p_ref0)
        .integer("priced_trials", e.n_priced - p_priced0);

    Json j;
    j.str("recip_mode", cfg.recip_mode_name)
        .integer("steps", cfg.steps)
        .integer("seed", static_cast<long long>(cfg.seed))
        .integer("order", cfg.order)
        .arr("mesh", std::vector<double>{double(cfg.mesh[0]), double(cfg.mesh[1]), double(cfg.mesh[2])})
        .boolean("subbox_active", e.recip->subbox_active)
        .arr("subbox_L", std::vector<double>{double(e.recip->subbox_L[0]), double(e.recip->subbox_L[1]), double(e.recip->subbox_L[2])})
        .arr("subbox_P", std::vector<double>{double(e.recip->subbox_P[0]), double(e.recip->subbox_P[1]), double(e.recip->subbox_P[2])})
        .integer("refresh_every", cfg.refresh_every)
        .integer("pending_age_limit", cfg.pending_age_limit)
        .boolean("dispersion_correction", cfg.dispersion_correction)
        .num("B", e.species_B(0))
        .num("B_ref", e.species_B_ref(0))
        .integer("n_species", nsp)
        .arr("species", sp_json)
        .obj("attempted", att)
        .obj("accepted", acc)
        .integer("n_stationary", e.sys.n_stationary(0))
        .integer("host_sites", e.sys.n_host())
        .num("host_net_charge", e.sys.host_net_charge())
        .num("total_net_charge", e.sys.total_charge())
        .integer("final_N", e.sys.n_mobile(0))
        .integer("final_molecules", e.sys.total_molecules())
        .num("mean_N", meanN[0])
        .num("var_N", cfg.steps > 0 ? m2N[0] / cfg.steps : 0.0)
        .num("mean_U", meanU)
        .raw("initial_U_terms", terms_json(U0, nmol0))
        .raw("running_U_terms", terms_json(e.U, e.sys.total_molecules()))
        .raw("scratch_U_terms", terms_json(scratch, e.sys.total_molecules()))
        .num("running_final_U", e.U.total())
        .num("scratch_final_U", scratch.total())
        .num("running_minus_scratch_U", e.U.total() - scratch.total())
        .num("running_minus_scratch_U_rec", e.U.rec - scratch.rec)
        .num("scratch_final_U_pme", scratch_pme.total())
        .num("running_minus_scratch_U_pme", e.U.total() - scratch_pme.total())
        .integer("refreshes", e.recip->refreshes)
        .integer("coalesced_eliminations", e.recip->coalesced_eliminations)
        .integer("clash_rejected", e.n_clash_rejected)
        .integer("pgp_grid_rebuilds", e.recip->rebuilds)
        .num("wall_time_pgp_rebuild_s", e.recip->t_rebuild)
        .integer("max_pending_charges", static_cast<long long>(e.recip->max_pending))
        .num("wall_time_s", wall)
        .num("wall_time_recip_pricing_s", e.t_rec)
        .num("wall_time_refresh_s", e.t_refresh)
        .num("wall_time_other_s", wall - e.t_rec - e.t_refresh)
        .integer("priced_trials", e.n_priced)
        .integer("equilibration_steps", cfg.equilibration_steps)
        .obj("production", prod)
        .str("decision_hash", hbuf);

    const std::string s = j.dump();
    std::cout << s << std::endl;
    write_text(cfg.summary_file, s);
    return 0;
}

// ------------------------------------------------------------------ SACP & parallel pool helpers
namespace {

std::vector<double> build_b_schedule(const Config& cfg) {
    if (!cfg.sacp_b_ladder.empty()) return cfg.sacp_b_ladder;
    require(cfg.sacp_b_step > 0.0, "sacp_b_step must be > 0");
    std::vector<double> out;
    const double sgn = (cfg.sacp_b_end >= cfg.sacp_b_start) ? 1.0 : -1.0;
    const double span = std::fabs(cfg.sacp_b_end - cfg.sacp_b_start);
    const int nsteps = static_cast<int>(std::floor(span / cfg.sacp_b_step + 1e-9));
    for (int i = 0; i <= nsteps; ++i) out.push_back(cfg.sacp_b_start + sgn * i * cfg.sacp_b_step);
    if (out.empty() || std::fabs(out.back() - cfg.sacp_b_end) > 1e-7 * std::max(1.0, cfg.sacp_b_step))
        out.push_back(cfg.sacp_b_end);
    return out;
}

struct WindowStats {
    int window_idx = 0;
    double B = 0.0;
    double B_ref = 0.0;
    long long steps = 0;
    long long prod_steps = 0;
    double mean_N = 0.0;
    double se_N = 0.0;
    double var_N = 0.0;
    double mean_U = 0.0;
    int final_N = 0;
    long long att_ins = 0, acc_ins = 0, att_del = 0, acc_del = 0;
    long long att_tr = 0, acc_tr = 0, att_rot = 0, acc_rot = 0;
    long long saturated = 0;
    double drift_U = 0.0;
    double wall_s = 0.0;
};

double block_se(const std::vector<double>& block_means) {
    const size_t nb = block_means.size();
    if (nb < 2) return 0.0;
    double m = 0.0;
    for (double x : block_means) m += x;
    m /= static_cast<double>(nb);
    double s2 = 0.0;
    for (double x : block_means) s2 += (x - m) * (x - m);
    return std::sqrt(s2 / (static_cast<double>(nb) * static_cast<double>(nb - 1)));
}

/// Reusable lightweight fork-join thread pool for parallel B-REX epochs (zero per-epoch thread spawn overhead).
class ParallelForPool {
public:
    explicit ParallelForPool(size_t n_threads) : n_workers_(n_threads > 1 ? n_threads - 1 : 0) {
        workers_.reserve(n_workers_);
        for (size_t i = 0; i < n_workers_; ++i) {
            workers_.emplace_back([this]() { worker_loop(); });
        }
    }
    ~ParallelForPool() {
        {
            std::lock_guard<std::mutex> lk(mu_);
            stop_ = true;
            ++gen_;
        }
        cv_start_.notify_all();
        for (auto& t : workers_) t.join();
    }

    void run(size_t count, const std::function<void(size_t)>& fn) {
        if (n_workers_ == 0 || count <= 1) {
            for (size_t i = 0; i < count; ++i) fn(i);
            return;
        }
        {
            std::lock_guard<std::mutex> lk(mu_);
            fn_ = &fn;
            count_ = count;
            next_.store(0, std::memory_order_relaxed);
            done_workers_ = 0;
            ++gen_;
        }
        cv_start_.notify_all();
        // Main thread also executes tasks.
        execute_tasks();
        std::unique_lock<std::mutex> lk(mu_);
        cv_done_.wait(lk, [this]() { return done_workers_ == n_workers_; });
    }

private:
    void execute_tasks() {
        const auto& fn = *fn_;
        const size_t n = count_;
        while (true) {
            const size_t idx = next_.fetch_add(1, std::memory_order_relaxed);
            if (idx >= n) break;
            fn(idx);
        }
    }

    void worker_loop() {
        size_t my_gen = 0;
        while (true) {
            {
                std::unique_lock<std::mutex> lk(mu_);
                cv_start_.wait(lk, [this, my_gen]() { return gen_ != my_gen; });
                my_gen = gen_;
                if (stop_) return;
            }
            execute_tasks();
            {
                std::lock_guard<std::mutex> lk(mu_);
                if (++done_workers_ == n_workers_) cv_done_.notify_one();
            }
        }
    }

    size_t n_workers_ = 0;
    std::vector<std::thread> workers_;
    std::mutex mu_;
    std::condition_variable cv_start_, cv_done_;
    bool stop_ = false;
    size_t gen_ = 0;
    size_t done_workers_ = 0;
    size_t count_ = 0;
    std::atomic<size_t> next_{0};
    const std::function<void(size_t)>* fn_ = nullptr;
};

}  // namespace

// ------------------------------------------------------------------ sacp
int sacp_command(const Config& cfg) {
    const int target_sp = cfg.resolve_species_index(cfg.sacp_species);
    const int grid_sp = cfg.resolve_species_index(cfg.grid_species.empty() ? cfg.sacp_species : cfg.grid_species);
    const std::vector<double> base_sched = build_b_schedule(cfg);
    require(!base_sched.empty(), "SACP schedule is empty");
    require(cfg.sacp_steps_per_window > 0, "sacp_steps_per_window must be > 0");
    require(cfg.sacp_equil_per_window >= 0 && cfg.sacp_equil_per_window < cfg.sacp_steps_per_window,
            "sacp_equil_per_window must be in [0, sacp_steps_per_window)");

    struct SweepSpec {
        std::string dir;
        int replicate;
        unsigned long long seed;
        std::vector<double> sched;
        bool start_empty;
    };
    std::vector<SweepSpec> sweeps;
    unsigned long long seed_cursor = cfg.seed;

    auto add_sweeps = [&](const std::string& dir, const std::vector<double>& sched, bool start_empty) {
        for (int r = 0; r < cfg.sacp_replicates; ++r) {
            sweeps.push_back({dir, r + 1, seed_cursor, sched, start_empty});
            seed_cursor += 104729ULL;
        }
    };
    if (cfg.sacp_direction == SacpDirection::Down || cfg.sacp_direction == SacpDirection::Both)
        add_sweeps("down", base_sched, false);
    if (cfg.sacp_direction == SacpDirection::Up || cfg.sacp_direction == SacpDirection::Both) {
        std::vector<double> rev = base_sched;
        std::reverse(rev.begin(), rev.end());
        add_sweeps("up", rev, true);
    }

    FILE* pdb = nullptr;
    if (!cfg.pdb_file.empty() && cfg.pdb_every > 0) {
        pdb = std::fopen(cfg.pdb_file.c_str(), "w");
        require(pdb != nullptr, "cannot write " + cfg.pdb_file);
    }
    FILE* csv = nullptr;
    if (!cfg.windows_csv.empty()) {
        csv = std::fopen(cfg.windows_csv.c_str(), "w");
        require(csv != nullptr, "cannot write " + cfg.windows_csv);
        std::fprintf(csv, "direction,replicate,window,B_ref,B,mean_N,se_N,var_N,final_N,acc_ins,acc_del,saturated,drift_U,wall_s\n");
    }

    OccupancyGrid grid = make_grid_for_species(cfg, grid_sp);
    int pdb_model = 0;

    // Load immutable host, mesh, templates, and cavity grids once and share across all sweeps.
    const SharedResources shared = load_shared_resources(cfg);

    std::vector<Json> sweep_jsons;
    std::map<long long, std::vector<std::pair<double, double>>> down_obs, up_obs;
    std::map<long long, double> key_to_bref;

    const auto grand_t0 = Clock::now();
    for (const auto& sw : sweeps) {
        auto ep = std::make_unique<Engine>(cfg, shared, true);
        Engine& e = *ep;
        if (sw.start_empty) e.reset_species_empty(target_sp);
        Xoshiro256 rng(sw.seed);

        std::vector<Json> win_jsons;
        double u[kDrawsPerStep];
        long long global_step = 0;
        const auto sw_t0 = Clock::now();

        Json load_json;
        if (cfg.sacp_load_steps > 0) {
            const double b_load = sw.sched.front();
            if (cfg.sacp_b_axis == BAxis::Ref) e.set_species_B_ref(target_sp, b_load);
            else e.set_species_B(target_sp, b_load);
            const double b_load_adams = e.species_B(target_sp);
            const double b_load_ref = e.species_B_ref(target_sp);
            long long load_acc_ins = 0, load_acc_del = 0, load_sat = 0;
            const auto lt0 = Clock::now();
            const long long report_every = std::max<long long>(250000, cfg.sacp_load_steps / 20);
            for (long long st = 1; st <= cfg.sacp_load_steps; ++st) {
                ++global_step;
                e.draw(rng, u);
                const Proposal P = e.propose(u);
                const StepResult r = e.step(P);
                if (r.sp == target_sp) {
                    if (r.saturated) ++load_sat;
                    if (r.accepted && r.kind == MoveKind::Insertion) ++load_acc_ins;
                    if (r.accepted && r.kind == MoveKind::Deletion) ++load_acc_del;
                }
                if (pdb && cfg.pdb_all_steps && global_step % cfg.pdb_every == 0) {
                    ++pdb_model;
                    char rem[256];
                    std::snprintf(rem, sizeof rem,
                                  "phase=load sweep=%s rep=%d window=-1 step=%lld global_step=%lld species=%s N=%d B_ref=%.4f B=%.4f U=%.6f",
                                  sw.dir.c_str(), sw.replicate, st, global_step,
                                  cfg.species[target_sp].name.c_str(), e.sys.n_mobile(target_sp),
                                  b_load_ref, b_load_adams, e.U.total());
                    e.sys.write_pdb_model(pdb, pdb_model, rem, cfg.pdb_include_host);
                    std::fflush(pdb);
                }
                if (st % report_every == 0 || st == cfg.sacp_load_steps) {
                    std::fprintf(stderr,
                                 "[sacp] %s rep=%d LOAD %lld/%lld B_ref=%.2f N=%d acc_ins=%lld acc_del=%lld wall=%.1fs\n",
                                 sw.dir.c_str(), sw.replicate, st, cfg.sacp_load_steps, b_load_ref,
                                 e.sys.n_mobile(target_sp), load_acc_ins, load_acc_del, seconds(Clock::now() - lt0));
                    std::fflush(stderr);
                }
            }
            const EnergyTerms lsc = e.scratch_mode();
            load_json.integer("steps", cfg.sacp_load_steps)
                .num("B_ref", b_load_ref)
                .num("B", b_load_adams)
                .integer("final_N", e.sys.n_mobile(target_sp))
                .integer("acc_ins", load_acc_ins)
                .integer("acc_del", load_acc_del)
                .integer("saturated_attempts", load_sat)
                .num("running_minus_scratch_U", e.U.total() - lsc.total())
                .num("wall_time_s", seconds(Clock::now() - lt0));
        }

        for (size_t wi = 0; wi < sw.sched.size(); ++wi) {
            const double bval = sw.sched[wi];
            if (cfg.sacp_b_axis == BAxis::Ref) e.set_species_B_ref(target_sp, bval);
            else e.set_species_B(target_sp, bval);

            WindowStats ws;
            ws.window_idx = static_cast<int>(wi);
            ws.B = e.species_B(target_sp);
            ws.B_ref = e.species_B_ref(target_sp);
            ws.steps = cfg.sacp_steps_per_window;

            const long long prod_total = cfg.sacp_steps_per_window - cfg.sacp_equil_per_window;
            const int nb = std::max(1, std::min<int>(cfg.sacp_blocks, static_cast<int>(prod_total)));
            const long long bsize = std::max<long long>(1, prod_total / nb);
            std::vector<double> block_means;
            block_means.reserve(nb);
            double cur_block_sum = 0.0;
            long long cur_block_n = 0;

            double meanN = 0.0, m2N = 0.0, meanU = 0.0;
            const auto wt0 = Clock::now();

            for (long long st = 1; st <= cfg.sacp_steps_per_window; ++st) {
                ++global_step;
                e.draw(rng, u);
                const Proposal P = e.propose(u);
                const StepResult r = e.step(P);
                if (r.sp == target_sp) {
                    if (r.saturated) ++ws.saturated;
                    switch (r.kind) {
                        case MoveKind::Insertion: ++ws.att_ins; ws.acc_ins += r.accepted; break;
                        case MoveKind::Deletion: ++ws.att_del; ws.acc_del += r.accepted; break;
                        case MoveKind::Translation: ++ws.att_tr; ws.acc_tr += r.accepted; break;
                        case MoveKind::Rotation: ++ws.att_rot; ws.acc_rot += r.accepted; break;
                    }
                }
                if (pdb && cfg.pdb_all_steps && global_step % cfg.pdb_every == 0) {
                    ++pdb_model;
                    char rem[256];
                    std::snprintf(rem, sizeof rem,
                                  "phase=window sweep=%s rep=%d window=%d step=%lld global_step=%lld species=%s N=%d B_ref=%.4f B=%.4f U=%.6f",
                                  sw.dir.c_str(), sw.replicate, ws.window_idx, st, global_step,
                                  cfg.species[target_sp].name.c_str(), e.sys.n_mobile(target_sp),
                                  ws.B_ref, ws.B, e.U.total());
                    e.sys.write_pdb_model(pdb, pdb_model, rem, cfg.pdb_include_host);
                    std::fflush(pdb);
                }
                if (st > cfg.sacp_equil_per_window) {
                    ++ws.prod_steps;
                    const double x = e.sys.n_mobile(target_sp);
                    const double d = x - meanN;
                    meanN += d / ws.prod_steps;
                    m2N += d * (x - meanN);
                    meanU += (e.U.total() - meanU) / ws.prod_steps;

                    cur_block_sum += x;
                    ++cur_block_n;
                    if (cur_block_n == bsize && static_cast<int>(block_means.size()) < nb) {
                        block_means.push_back(cur_block_sum / static_cast<double>(cur_block_n));
                        cur_block_sum = 0.0;
                        cur_block_n = 0;
                    }
                    const long long prod_st = st - cfg.sacp_equil_per_window;
                    if (pdb && !cfg.pdb_all_steps && prod_st % cfg.pdb_every == 0) {
                        ++pdb_model;
                        char rem[256];
                        std::snprintf(rem, sizeof rem,
                                      "sweep=%s rep=%d window=%d step=%lld species=%s N=%d B_ref=%.4f B=%.4f U=%.6f",
                                      sw.dir.c_str(), sw.replicate, ws.window_idx, st,
                                      cfg.species[target_sp].name.c_str(), e.sys.n_mobile(target_sp),
                                      ws.B_ref, ws.B, e.U.total());
                        e.sys.write_pdb_model(pdb, pdb_model, rem, cfg.pdb_include_host);
                        std::fflush(pdb);
                    }
                    if (grid.active() && (cfg.pdb_every <= 0 || prod_st % std::max<long long>(1, cfg.pdb_every / 5) == 0)) {
                        for (int m = e.sys.n_stationary(grid_sp); m < e.sys.nmol(grid_sp); ++m)
                            grid.accumulate(e.sys.pose_origin(grid_sp, e.sys.pose(grid_sp, m)));
                        grid.next_frame();
                    }
                }
            }
            ws.wall_s = seconds(Clock::now() - wt0);
            ws.mean_N = meanN;
            ws.var_N = ws.prod_steps > 0 ? m2N / ws.prod_steps : 0.0;
            ws.se_N = block_se(block_means);
            ws.mean_U = meanU;
            ws.final_N = e.sys.n_mobile(target_sp);
            const EnergyTerms sc_e = e.scratch_mode();
            ws.drift_U = e.U.total() - sc_e.total();

            Json wj;
            wj.integer("window", ws.window_idx)
                .num("B_ref", ws.B_ref)
                .num("B", ws.B)
                .integer("steps", ws.steps)
                .integer("prod_steps", ws.prod_steps)
                .num("mean_N", ws.mean_N)
                .num("se_N", ws.se_N)
                .num("var_N", ws.var_N)
                .num("mean_U", ws.mean_U)
                .integer("final_N", ws.final_N)
                .integer("att_ins", ws.att_ins)
                .integer("acc_ins", ws.acc_ins)
                .integer("att_del", ws.att_del)
                .integer("acc_del", ws.acc_del)
                .integer("att_trans", ws.att_tr)
                .integer("acc_trans", ws.acc_tr)
                .integer("att_rot", ws.att_rot)
                .integer("acc_rot", ws.acc_rot)
                .integer("saturated_attempts", ws.saturated)
                .num("running_minus_scratch_U", ws.drift_U)
                .num("wall_time_s", ws.wall_s);
            win_jsons.push_back(wj);

            if (csv) {
                std::fprintf(csv, "%s,%d,%d,%.6f,%.6f,%.8f,%.8f,%.8f,%d,%lld,%lld,%lld,%.6e,%.6f\n",
                             sw.dir.c_str(), sw.replicate, ws.window_idx, ws.B_ref, ws.B, ws.mean_N, ws.se_N,
                             ws.var_N, ws.final_N, ws.acc_ins, ws.acc_del, ws.saturated, ws.drift_U, ws.wall_s);
                std::fflush(csv);
            }
            if (cfg.sacp_steps_per_window >= 50000) {
                std::fprintf(stderr,
                             "[sacp] %s rep=%d win=%zu/%zu B_ref=%.2f mean_N=%.3f final_N=%d acc_ins=%lld acc_del=%lld drift=%.2e wall=%.1fs\n",
                             sw.dir.c_str(), sw.replicate, wi + 1, sw.sched.size(), ws.B_ref, ws.mean_N, ws.final_N,
                             ws.acc_ins, ws.acc_del, ws.drift_U, ws.wall_s);
                std::fflush(stderr);
            }
            const long long bkey = static_cast<long long>(std::llround(ws.B_ref * 1e6));
            key_to_bref[bkey] = ws.B_ref;
            if (sw.dir == "down") down_obs[bkey].push_back({ws.mean_N, ws.se_N});
            else up_obs[bkey].push_back({ws.mean_N, ws.se_N});
        }

        if (&sw == &sweeps.back()) {
            for (int sp = 0; sp < e.sys.n_species(); ++sp) {
                if (!cfg.species[sp].final_positions.empty())
                    write_positions(cfg.species[sp].final_positions, e.sys.positions(sp));
            }
        }

        Json swj;
        swj.str("direction", sw.dir)
            .integer("replicate", sw.replicate)
            .integer("seed", static_cast<long long>(sw.seed))
            .integer("refreshes", e.recip->refreshes)
            .integer("coalesced_eliminations", e.recip->coalesced_eliminations)
            .integer("clash_rejected", e.n_clash_rejected)
            .boolean("subbox_active", e.recip->subbox_active)
            .integer("max_pending_charges", static_cast<long long>(e.recip->max_pending))
            .num("wall_time_s", seconds(Clock::now() - sw_t0))
            .num("wall_time_recip_pricing_s", e.t_rec)
            .num("wall_time_refresh_s", e.t_refresh);
        if (cfg.sacp_load_steps > 0) swj.obj("load", load_json);
        swj.arr("windows", win_jsons);
        sweep_jsons.push_back(swj);
    }

    if (pdb) std::fclose(pdb);
    if (csv) std::fclose(csv);
    if (grid.active()) grid.write_dx(cfg.grid_dx, cfg.species[grid_sp].name);

    std::vector<Json> hyst_jsons;
    double max_abs_z = 0.0;
    for (const auto& kv : key_to_bref) {
        const auto id = down_obs.find(kv.first);
        const auto iu = up_obs.find(kv.first);
        if (id == down_obs.end() || iu == up_obs.end()) continue;
        auto pool = [](const std::vector<std::pair<double, double>>& v) {
            double m = 0.0, var = 0.0;
            for (auto& p : v) { m += p.first; var += p.second * p.second; }
            const double n = static_cast<double>(v.size());
            return std::make_pair(m / n, std::sqrt(var) / n);
        };
        const auto pd = pool(id->second);
        const auto pu = pool(iu->second);
        const double denom = std::sqrt(pd.second * pd.second + pu.second * pu.second);
        const double z = denom > 1e-12 ? (pd.first - pu.first) / denom : 0.0;
        max_abs_z = std::max(max_abs_z, std::fabs(z));
        Json hj;
        hj.num("B_ref", kv.second)
            .num("mean_N_down", pd.first)
            .num("se_N_down", pd.second)
            .num("mean_N_up", pu.first)
            .num("se_N_up", pu.second)
            .num("z", z);
        hyst_jsons.push_back(hj);
    }

    Json out;
    out.str("protocol", "sacp")
        .str("recip_mode", cfg.recip_mode_name)
        .str("target_species", cfg.species[target_sp].name)
        .boolean("dispersion_correction", cfg.dispersion_correction)
        .num("temperature", cfg.temperature)
        .num("kT_kJ_mol", kBoltzmann * cfg.temperature)
        .num("v_ref", cfg.v_ref)
        .num("region_volume_nm3", cfg.species[target_sp].region_volume(cfg.box))
        .num("volume_offset_ln_V_Vref", cfg.species[target_sp].volume_offset(cfg.box, cfg.v_ref))
        .integer("n_windows", static_cast<long long>(base_sched.size()))
        .integer("n_sweeps", static_cast<long long>(sweeps.size()))
        .num("max_hysteresis_z", max_abs_z)
        .num("wall_time_s", seconds(Clock::now() - grand_t0))
        .arr("sweeps", sweep_jsons)
        .arr("hysteresis", hyst_jsons);

    const std::string s = out.dump();
    std::cout << s << std::endl;
    write_text(cfg.summary_file, s);
    return 0;
}

// ------------------------------------------------------------------ titration (shared host/mesh + parallel B-REX)
TitrationResult run_titration(const Config& cfg, const SharedResources& shared) {
    const int target_sp = cfg.resolve_species_index(cfg.sacp_species);
    std::vector<double> ladder = build_b_schedule(cfg);
    require(!ladder.empty(), "titration ladder is empty");
    require(cfg.sacp_steps_per_window > 0, "sacp_steps_per_window must be > 0");
    require(cfg.sacp_equil_per_window >= 0 && cfg.sacp_equil_per_window < cfg.sacp_steps_per_window,
            "sacp_equil_per_window must be in [0, sacp_steps_per_window)");

    std::sort(ladder.begin(), ladder.end(), std::greater<double>());
    const size_t R = ladder.size();
    const double v_off = cfg.species[target_sp].volume_offset(cfg.box, cfg.v_ref);

    TitrationResult out;
    out.rung_B.resize(R);
    out.rung_Bref.resize(R);
    for (size_t r = 0; r < R; ++r) {
        if (cfg.sacp_b_axis == BAxis::Ref) {
            out.rung_Bref[r] = ladder[r];
            out.rung_B[r] = ladder[r] + v_off;
        } else {
            out.rung_B[r] = ladder[r];
            out.rung_Bref[r] = ladder[r] - v_off;
        }
    }

    const size_t hw = std::max<size_t>(1, static_cast<size_t>(std::thread::hardware_concurrency()));
    const size_t n_threads = (cfg.titration_threads > 0)
                                 ? std::min<size_t>(R, static_cast<size_t>(cfg.titration_threads))
                                 : std::min<size_t>(R, hw);
    out.threads_used = n_threads;
    ParallelForPool pool(n_threads);

    // Construct all R replicas sharing immutable SharedHost, Mesh, and CavityGrids (in parallel!).
    std::vector<std::unique_ptr<Engine>> reps(R);
    std::vector<Xoshiro256> rngs;
    rngs.reserve(R);
    std::vector<size_t> replica_at_rung(R), rung_of_replica(R);
    for (size_t r = 0; r < R; ++r) {
        rngs.emplace_back(cfg.seed + static_cast<unsigned long long>(r) * 104729ULL);
        replica_at_rung[r] = r;
        rung_of_replica[r] = r;
    }
    pool.run(R, [&](size_t r) {
        reps[r] = std::make_unique<Engine>(cfg, shared, true);
        reps[r]->set_species_B(target_sp, out.rung_B[r]);
    });
    Xoshiro256 rex_rng(cfg.seed + 999983ULL);

    const long long prod_total = cfg.sacp_steps_per_window - cfg.sacp_equil_per_window;
    const int nb = std::max(1, std::min<int>(cfg.sacp_blocks, static_cast<int>(prod_total)));
    const long long bsize = std::max<long long>(1, prod_total / nb);

    std::vector<double> meanN(R, 0.0), m2N(R, 0.0);
    std::vector<long long> prodN(R, 0), acc_ins(R, 0), acc_del(R, 0), sat_cnt(R, 0);
    std::vector<std::vector<double>> block_means(R);
    std::vector<double> blk_sum(R, 0.0);
    std::vector<long long> blk_cnt(R, 0);
    std::vector<long long> swap_att(R > 1 ? R - 1 : 0, 0), swap_acc(R > 1 ? R - 1 : 0, 0);

    const auto t0 = Clock::now();
    long long rex_phase = 0;
    long long st = 0;

    // Run independent replica epochs in parallel between exact O(R) B-REX swap barriers.
    // Because rung_of_replica[r] is a bijection, each thread updates disjoint rung slots
    // and produces bit-identical results for any value of titration_threads.
    while (st < cfg.sacp_steps_per_window) {
        const long long remaining = cfg.sacp_steps_per_window - st;
        const long long epoch = (cfg.rex_every > 0 && R > 1) ? std::min(cfg.rex_every, remaining) : remaining;
        const long long st_begin = st + 1;
        const long long st_end = st + epoch;

        pool.run(R, [&](size_t r) {
            Engine& e = *reps[r];
            Xoshiro256& rng = rngs[r];
            const size_t w = rung_of_replica[r];
            double u[kDrawsPerStep];
            for (long long s = st_begin; s <= st_end; ++s) {
                e.draw(rng, u);
                const Proposal P = e.propose(u);
                const StepResult res = e.step(P);
                if (res.sp == target_sp) {
                    if (res.saturated) ++sat_cnt[w];
                    if (res.accepted && res.kind == MoveKind::Insertion) ++acc_ins[w];
                    if (res.accepted && res.kind == MoveKind::Deletion) ++acc_del[w];
                }
                if (s > cfg.sacp_equil_per_window) {
                    ++prodN[w];
                    const double x = e.sys.n_mobile(target_sp);
                    const double d = x - meanN[w];
                    meanN[w] += d / prodN[w];
                    m2N[w] += d * (x - meanN[w]);
                    blk_sum[w] += x;
                    ++blk_cnt[w];
                    if (blk_cnt[w] == bsize && static_cast<int>(block_means[w].size()) < nb) {
                        block_means[w].push_back(blk_sum[w] / static_cast<double>(blk_cnt[w]));
                        blk_sum[w] = 0.0;
                        blk_cnt[w] = 0;
                    }
                }
            }
        });

        st = st_end;

        if (cfg.rex_every > 0 && R > 1 && st % cfg.rex_every == 0) {
            const size_t start_w = static_cast<size_t>(rex_phase % 2);
            ++rex_phase;
            for (size_t w = start_w; w + 1 < R; w += 2) {
                const size_t ra = replica_at_rung[w];
                const size_t rb = replica_at_rung[w + 1];
                const int Na = reps[ra]->sys.n_mobile(target_sp);
                const int Nb = reps[rb]->sys.n_mobile(target_sp);
                const double arg = (out.rung_B[w] - out.rung_B[w + 1]) * static_cast<double>(Nb - Na);
                ++swap_att[w];
                if (arg >= 0.0 || rex_rng.uniform() < std::exp(arg)) {
                    ++swap_acc[w];
                    std::swap(replica_at_rung[w], replica_at_rung[w + 1]);
                    rung_of_replica[ra] = w + 1;
                    rung_of_replica[rb] = w;
                    reps[ra]->set_species_B(target_sp, out.rung_B[w + 1]);
                    reps[rb]->set_species_B(target_sp, out.rung_B[w]);
                }
            }
        }
    }

    out.wall_s = seconds(Clock::now() - t0);

    std::vector<double> drifts(R, 0.0);
    pool.run(R, [&](size_t r) {
        const EnergyTerms sc = reps[r]->scratch_mode();
        drifts[r] = std::fabs(reps[r]->U.total() - sc.total());
    });
    for (double d : drifts) out.max_drift_U = std::max(out.max_drift_U, d);

    out.mean_N = std::move(meanN);
    out.acc_ins = std::move(acc_ins);
    out.acc_del = std::move(acc_del);
    out.sat_cnt = std::move(sat_cnt);
    out.var_N.resize(R);
    out.se_N.resize(R);
    out.se_B.resize(R);

    double max_mean_N = 0.0;
    for (size_t w = 0; w < R; ++w) {
        out.var_N[w] = prodN[w] > 0 ? m2N[w] / prodN[w] : 0.0;
        out.se_N[w] = block_se(block_means[w]);
        out.se_B[w] = out.var_N[w] > 1e-12 ? out.se_N[w] / out.var_N[w] : std::numeric_limits<double>::quiet_NaN();
        max_mean_N = std::max(max_mean_N, out.mean_N[w]);
    }

    out.langmuir_ok = (max_mean_N <= 1.05);
    out.b_ref_half = std::numeric_limits<double>::quiet_NaN();
    if (out.langmuir_ok) {
        double best_b = out.rung_Bref[R / 2];
        double best_loss = 1e300;
        const double lo = out.rung_Bref.back() - 5.0, hi = out.rung_Bref.front() + 5.0;
        for (int i = 0; i <= 400; ++i) {
            const double bh = lo + (hi - lo) * i / 400.0;
            double loss = 0.0;
            for (size_t w = 0; w < R; ++w) {
                const double th = 1.0 / (1.0 + std::exp(-(out.rung_Bref[w] - bh)));
                const double e = out.mean_N[w] - th;
                loss += e * e;
            }
            if (loss < best_loss) { best_loss = loss; best_b = bh; }
        }
        for (int it = 0; it < 30; ++it) {
            double g = 0.0, h = 0.0;
            for (size_t w = 0; w < R; ++w) {
                const double th = 1.0 / (1.0 + std::exp(-(out.rung_Bref[w] - best_b)));
                const double dth = -th * (1.0 - th);
                const double r = th - out.mean_N[w];
                g += r * dth;
                h += dth * dth;
            }
            if (h <= 1e-18) break;
            best_b -= g / h;
        }
        out.b_ref_half = best_b;
    }

    for (size_t w = 0; w + 1 < R; ++w)
        out.swap_rates.push_back(swap_att[w] > 0 ? static_cast<double>(swap_acc[w]) / swap_att[w] : 0.0);

    return out;
}

int titration_command(const Config& cfg) {
    const int target_sp = cfg.resolve_species_index(cfg.sacp_species);
    const SharedResources shared = load_shared_resources(cfg);
    const TitrationResult res = run_titration(cfg, shared);
    const size_t R = res.rung_B.size();
    const double v_off = cfg.species[target_sp].volume_offset(cfg.box, cfg.v_ref);

    FILE* csv = nullptr;
    if (!cfg.windows_csv.empty()) {
        csv = std::fopen(cfg.windows_csv.c_str(), "w");
        require(csv != nullptr, "cannot write " + cfg.windows_csv);
        std::fprintf(csv, "window,B_ref,B,mean_N,se_N,var_N,se_B,acc_ins,acc_del,saturated\n");
    }

    std::vector<Json> win_jsons;
    for (size_t w = 0; w < R; ++w) {
        Json wj;
        wj.integer("window", static_cast<long long>(w))
            .num("B_ref", res.rung_Bref[w])
            .num("B", res.rung_B[w])
            .num("mean_N", res.mean_N[w])
            .num("se_N", res.se_N[w])
            .num("var_N", res.var_N[w])
            .num("se_B", res.se_B[w])
            .integer("acc_ins", res.acc_ins[w])
            .integer("acc_del", res.acc_del[w])
            .integer("saturated_attempts", res.sat_cnt[w]);
        win_jsons.push_back(wj);
        if (csv) {
            std::fprintf(csv, "%zu,%.6f,%.6f,%.8f,%.8f,%.8f,%.8f,%lld,%lld,%lld\n",
                         w, res.rung_Bref[w], res.rung_B[w], res.mean_N[w], res.se_N[w], res.var_N[w],
                         std::isfinite(res.se_B[w]) ? res.se_B[w] : -1.0,
                         res.acc_ins[w], res.acc_del[w], res.sat_cnt[w]);
        }
    }
    if (csv) std::fclose(csv);

    const double kT = kBoltzmann * cfg.temperature;
    Json fit;
    fit.boolean("single_site_valid", res.langmuir_ok)
        .num("B_ref_half", res.b_ref_half)
        .num("B_adams_half", res.b_ref_half + v_off)
        .num("dG_gas_to_site_kJ_mol", res.langmuir_ok ? kT * res.b_ref_half : std::numeric_limits<double>::quiet_NaN());

    Json out;
    out.str("protocol", "titration")
        .str("recip_mode", cfg.recip_mode_name)
        .str("target_species", cfg.species[target_sp].name)
        .boolean("dispersion_correction", cfg.dispersion_correction)
        .num("temperature", cfg.temperature)
        .num("kT_kJ_mol", kT)
        .num("v_ref", cfg.v_ref)
        .num("region_volume_nm3", cfg.species[target_sp].region_volume(cfg.box))
        .num("volume_offset_ln_V_Vref", v_off)
        .integer("n_windows", static_cast<long long>(R))
        .integer("titration_threads", static_cast<long long>(res.threads_used))
        .integer("rex_every", cfg.rex_every)
        .arr("rex_swap_acceptance", res.swap_rates)
        .obj("langmuir_fit", fit)
        .num("max_running_minus_scratch_U", res.max_drift_U)
        .num("wall_time_s", res.wall_s)
        .arr("windows", win_jsons);

    const std::string s = out.dump();
    std::cout << s << std::endl;
    write_text(cfg.summary_file, s);
    return 0;
}

}  // namespace dupme
