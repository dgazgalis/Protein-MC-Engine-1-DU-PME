// system.cpp: multi-species I/O, CSR SharedHost, per-species cell lists, exact 1-4/1-5+
// intramolecular terms, exact Ewald background term, exact OpenMM isotropic LJ dispersion
// correction, early-return overlap/clash rejection, and PDB trajectory export.
#include "system.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <fstream>
#include <set>
#include <sstream>

namespace dupme {

namespace {
constexpr double kBinom6[7] = {1.0, 6.0, 15.0, 20.0, 15.0, 6.0, 1.0};
constexpr double kBinom12[13] = {1.0, 12.0, 66.0, 220.0, 495.0, 792.0, 924.0, 792.0, 495.0, 220.0, 66.0, 12.0, 1.0};

double disp_pair_sum(const std::array<double, 13>& A, const std::array<double, 13>& B, double cutoff) {
    const double rc3 = cutoff * cutoff * cutoff;
    const double rc9 = rc3 * rc3 * rc3;
    double s6 = 0.0;
    for (int m = 0; m <= 6; ++m) s6 += kBinom6[m] * A[m] * B[6 - m];
    double s12 = 0.0;
    for (int m = 0; m <= 12; ++m) s12 += kBinom12[m] * A[m] * B[12 - m];
    const double c6 = (4.0 / 64.0) * s6;
    const double c12 = (4.0 / 4096.0) * s12;
    return c12 / (9.0 * rc9) - c6 / (3.0 * rc3);
}

void accumulate_disp_site(double sig, double eps, double cutoff, std::array<double, 13>& moments, double& diag_sum) {
    if (eps <= 0.0) return;
    const double se = std::sqrt(eps);
    double p = 1.0;
    for (int m = 0; m <= 12; ++m) {
        moments[m] += se * p;
        p *= sig;
    }
    const double s2 = sig * sig;
    const double s6 = s2 * s2 * s2;
    const double s12 = s6 * s6;
    const double rc3 = cutoff * cutoff * cutoff;
    const double rc9 = rc3 * rc3 * rc3;
    diag_sum += 4.0 * eps * (s12 / (9.0 * rc9) - s6 / (3.0 * rc3));
}

std::string guess_element(const std::string& atom_name) {
    std::string letters;
    for (char c : atom_name) {
        if (std::isalpha(static_cast<unsigned char>(c))) {
            letters.push_back(static_cast<char>(std::toupper(static_cast<unsigned char>(c))));
            if (letters.size() == 2) break;
        }
    }
    if (letters == "MG" || letters == "CL" || letters == "NA" || letters == "CA" || letters == "ZN" ||
        letters == "BR" || letters == "FE" || letters == "MN" || letters == "SI")
        return letters;
    if (!letters.empty()) return letters.substr(0, 1);
    return "C";
}

std::string pad_atom_name(const std::string& name) {
    if (name.size() >= 4) return name.substr(0, 4);
    if (name.size() == 3) return " " + name;
    if (name.size() == 2) return " " + name + " ";
    if (name.size() == 1) return " " + name + "  ";
    return " X  ";
}

std::string pad_res_name(const std::string& name) {
    if (name.size() >= 3) return name.substr(0, 3);
    return std::string(3 - name.size(), ' ') + name;
}
}  // namespace

void MolTemplate::finalize() {
    require(!sites.empty(), "template has no sites: " + name);
    Vec3 sum{0, 0, 0};
    double qtot = 0.0;
    for (size_t i = 0; i < sites.size(); ++i) {
        sum = sum + sites[i].local;
        qtot += sites[i].q;
        require(sites[i].sigma >= 0.0 && sites[i].eps >= 0.0,
                "template site sigma and epsilon must be >= 0 in " + name);
        if (sites[i].atom_name.empty()) sites[i].atom_name = "A" + std::to_string(i + 1);
        if (sites[i].element.empty()) sites[i].element = guess_element(sites[i].atom_name);
    }
    local_com = (1.0 / static_cast<double>(sites.size())) * sum;
    net_charge = qtot;
    for (auto& ex : exceptions) {
        if (ex.i > ex.j) std::swap(ex.i, ex.j);
        require(ex.i >= 0 && ex.j < n() && ex.i < ex.j, "invalid exception indices in template " + name);
        require(ex.sigma >= 0.0 && ex.eps >= 0.0, "exception sigma and epsilon must be >= 0 in " + name);
    }
}

double MolTemplate::max_site_radius(PivotMode pivot) const {
    if (sites.empty()) return 0.0;
    const Vec3 anchor = (pivot == PivotMode::COM) ? local_com : sites[0].local;
    double r2max = 0.0;
    for (const auto& s : sites) {
        const Vec3 d = s.local - anchor;
        r2max = std::max(r2max, dot(d, d));
    }
    return std::sqrt(r2max);
}

double MolTemplate::auto_gas_energy() const {
    if (exclude_all_intra) return 0.0;
    const int ns = n();
    std::vector<int> emap(static_cast<size_t>(ns) * ns, -1);
    for (size_t k = 0; k < exceptions.size(); ++k) {
        emap[static_cast<size_t>(exceptions[k].i) * ns + exceptions[k].j] = static_cast<int>(k);
    }
    double u = 0.0;
    for (int i = 0; i < ns; ++i) {
        for (int j = i + 1; j < ns; ++j) {
            const Vec3 d = sites[i].local - sites[j].local;
            const double r2 = dot(d, d);
            const double r = std::sqrt(r2);
            require(r > 0.0, "zero distance between intramolecular sites in " + name);
            const int idx = emap[static_cast<size_t>(i) * ns + j];
            if (idx >= 0) {
                const auto& ex = exceptions[idx];
                if (ex.qprod != 0.0) u += kCoulomb * ex.qprod / r;
                if (ex.eps != 0.0) {
                    const double x = (ex.sigma * ex.sigma) / r2;
                    const double x3 = x * x * x;
                    u += 4.0 * ex.eps * (x3 * x3 - x3);
                }
            } else {
                const double qq = kCoulomb * sites[i].q * sites[j].q;
                if (qq != 0.0) u += qq / r;
                const double eps = std::sqrt(sites[i].eps * sites[j].eps);
                if (eps != 0.0) {
                    const double sig = 0.5 * (sites[i].sigma + sites[j].sigma);
                    const double x = (sig * sig) / r2;
                    const double x3 = x * x * x;
                    u += 4.0 * eps * (x3 * x3 - x3);
                }
            }
        }
    }
    return u;
}

MolTemplate read_template(const std::string& path, const std::string& fallback_name) {
    std::ifstream in(path);
    require(static_cast<bool>(in), "cannot open template file " + path);
    MolTemplate t;
    t.name = fallback_name;
    bool intra_mode_set = false;
    std::string line;
    while (std::getline(in, line)) {
        const auto hash = line.find('#');
        if (hash != std::string::npos) line = line.substr(0, hash);
        std::istringstream is(line);
        std::string tok;
        if (!(is >> tok)) continue;
        if (tok == "name") {
            require(static_cast<bool>(is >> t.name), "template directive 'name' missing value: " + line);
            continue;
        }
        if (tok == "intra_mode") {
            std::string mode;
            require(static_cast<bool>(is >> mode), "template directive 'intra_mode' missing value: " + line);
            if (mode == "all_excluded") t.exclude_all_intra = true;
            else if (mode == "exceptions") t.exclude_all_intra = false;
            else throw std::runtime_error("unknown intra_mode: " + mode);
            intra_mode_set = true;
            continue;
        }
        if (tok == "excl") {
            IntraException ex;
            require(static_cast<bool>(is >> ex.i >> ex.j >> ex.qprod >> ex.sigma >> ex.eps),
                    "template 'excl' needs: excl i j qprod sigma eps: " + line);
            t.exceptions.push_back(ex);
            if (!intra_mode_set) t.exclude_all_intra = false;
            continue;
        }
        SiteType s;
        try {
            s.local.x = std::stod(tok);
        } catch (...) {
            throw std::runtime_error("template line must start with x coordinate or directive: " + line);
        }
        require(static_cast<bool>(is >> s.local.y >> s.local.z >> s.q >> s.sigma >> s.eps),
                "template line needs x y z q sigma epsilon: " + line);
        if (is >> s.atom_name) {
            if (!(is >> s.element)) s.element = guess_element(s.atom_name);
        }
        t.sites.push_back(s);
    }
    t.finalize();
    return t;
}

std::vector<HostSite> read_host(const std::string& path) {
    std::ifstream in(path);
    require(static_cast<bool>(in), "cannot open host file " + path);
    std::vector<HostSite> out;
    std::string line;
    int idx = 0;
    while (std::getline(in, line)) {
        const auto hash = line.find('#');
        if (hash != std::string::npos) line = line.substr(0, hash);
        std::istringstream is(line);
        HostSite h;
        if (!(is >> h.r.x)) continue;
        require(static_cast<bool>(is >> h.r.y >> h.r.z >> h.q >> h.sigma >> h.eps),
                "host line needs x y z q sigma epsilon: " + line);
        require(h.eps >= 0.0 && h.sigma >= 0.0, "host line: sigma and epsilon must not be negative: " + line);
        ++idx;
        std::string aname, rname, ch, elem;
        int rid = 1;
        if (is >> aname) {
            h.atom_name = aname;
            if (is >> rname) h.res_name = rname;
            if (is >> rid) h.res_id = rid;
            if (is >> ch && !ch.empty()) h.chain = ch[0];
            if (is >> elem) h.element = elem;
            else h.element = guess_element(h.atom_name);
        } else {
            h.atom_name = "H" + std::to_string(idx % 1000);
            h.res_id = 1;
            h.element = "C";
        }
        out.push_back(h);
    }
    return out;
}

std::vector<Vec3> read_positions(const std::string& path) {
    std::ifstream in(path);
    require(static_cast<bool>(in), "cannot open positions file " + path);
    std::vector<Vec3> out;
    std::string line;
    while (std::getline(in, line)) {
        const auto hash = line.find('#');
        if (hash != std::string::npos) line = line.substr(0, hash);
        std::istringstream is(line);
        Vec3 p;
        if (!(is >> p.x)) continue;
        require(static_cast<bool>(is >> p.y >> p.z), "positions line needs x y z: " + line);
        out.push_back(p);
    }
    return out;
}

void write_positions(const std::string& path, const std::vector<Vec3>& pos) {
    std::ofstream out(path);
    require(static_cast<bool>(out), "cannot write " + path);
    for (const auto& p : pos) out << fmt17(p.x) << ' ' << fmt17(p.y) << ' ' << fmt17(p.z) << '\n';
}

// ---------------------------------------------------------------- SharedHost (CSR)
int SharedHost::cell_of(Vec3 p) const {
    int c[3];
    for (int a = 0; a < 3; ++a) {
        double t = p[a] * box.invL[a];
        t -= std::floor(t);
        c[a] = std::min(nc[a] - 1, static_cast<int>(t * nc[a]));
    }
    return (c[0] * nc[1] + c[1]) * nc[2] + c[2];
}

bool SharedHost::any_lj_within(Vec3 p, double r_cut) const {
    if (atoms.empty() || r_cut <= 0.0) return false;
    require(r_cut <= cutoff, "SharedHost::any_lj_within: r_cut must be <= cutoff");
    const double r2cut = r_cut * r_cut;
    const int c0 = cell_of(p);
    const int nb_beg = nbr_off[c0], nb_end = nbr_off[c0 + 1];
    for (int ni = nb_beg; ni < nb_end; ++ni) {
        const int c = nbr_cells[ni];
        const int a_beg = cell_off[c], a_end = cell_off[c + 1];
        for (int idx = a_beg; idx < a_end; ++idx) {
            const auto& ha = atoms[idx];
            if (ha.seps == 0.0) continue;
            const Vec3 d = box.minimg({p.x - ha.x, p.y - ha.y, p.z - ha.z});
            if (dot(d, d) < r2cut) return true;
        }
    }
    return false;
}

std::shared_ptr<const SharedHost> SharedHost::build(const Box& box, double cutoff, double alpha,
                                                    const std::vector<HostSite>& host) {
    auto sh = std::make_shared<SharedHost>();
    sh->box = box;
    sh->cutoff = cutoff;
    sh->alpha = alpha;
    for (int a = 0; a < 3; ++a) sh->nc[a] = std::max(1, static_cast<int>(std::floor(box.L[a] / cutoff)));
    const int n_cells = sh->nc[0] * sh->nc[1] * sh->nc[2];

    sh->meta = host;
    const size_t nh = host.size();
    sh->pos.reserve(nh);
    sh->q.reserve(nh);
    sh->hsig.reserve(nh);
    sh->seps.reserve(nh);

    std::vector<int> counts(n_cells, 0);
    std::vector<int> hcell(nh);
    double qsum = 0.0, q2 = 0.0, diag_sum = 0.0;
    sh->moments.fill(0.0);

    for (size_t i = 0; i < nh; ++i) {
        const auto& h = host[i];
        sh->pos.push_back(h.r);
        sh->q.push_back(h.q);
        sh->hsig.push_back(0.5 * h.sigma);
        sh->seps.push_back(2.0 * std::sqrt(h.eps));
        qsum += h.q;
        q2 += h.q * h.q;
        accumulate_disp_site(h.sigma, h.eps, cutoff, sh->moments, diag_sum);
        const int c = sh->cell_of(h.r);
        hcell[i] = c;
        ++counts[c];
    }
    sh->net_q = qsum;
    sh->self_e = -kCoulomb * alpha / std::sqrt(kPi) * q2;
    sh->disp_S_host = 0.5 * (disp_pair_sum(sh->moments, sh->moments, cutoff) + diag_sum);
    if (nh > 0) {
        sh->disp_host_only =
            (4.0 * kPi / box.volume()) * (static_cast<double>(nh) / static_cast<double>(nh + 1)) * sh->disp_S_host;
    }

    // Build contiguous CSR cell offsets and scatter atoms into cell-sorted compact array.
    sh->cell_off.assign(n_cells + 1, 0);
    for (int c = 0; c < n_cells; ++c) sh->cell_off[c + 1] = sh->cell_off[c] + counts[c];
    std::vector<int> cursor = sh->cell_off;
    sh->atoms.resize(nh);
    for (size_t i = 0; i < nh; ++i) {
        const int dst = cursor[hcell[i]]++;
        sh->atoms[dst] = CompactHostAtom{sh->pos[i].x, sh->pos[i].y, sh->pos[i].z,
                                         sh->q[i], sh->hsig[i], sh->seps[i]};
    }

    // Build flat contiguous CSR neighbor cell list.
    sh->nbr_off.assign(n_cells + 1, 0);
    sh->nbr_cells.reserve(static_cast<size_t>(n_cells) * 27);
    for (int cx = 0; cx < sh->nc[0]; ++cx) {
        for (int cy = 0; cy < sh->nc[1]; ++cy) {
            for (int cz = 0; cz < sh->nc[2]; ++cz) {
                const int cid = (cx * sh->nc[1] + cy) * sh->nc[2] + cz;
                sh->nbr_off[cid] = static_cast<int>(sh->nbr_cells.size());
                std::set<int> uniq;
                for (int dx = -1; dx <= 1; ++dx)
                    for (int dy = -1; dy <= 1; ++dy)
                        for (int dz = -1; dz <= 1; ++dz) {
                            const int x = ((cx + dx) % sh->nc[0] + sh->nc[0]) % sh->nc[0];
                            const int y = ((cy + dy) % sh->nc[1] + sh->nc[1]) % sh->nc[1];
                            const int z = ((cz + dz) % sh->nc[2] + sh->nc[2]) % sh->nc[2];
                            const int nid = (x * sh->nc[1] + y) * sh->nc[2] + z;
                            // Skip empty cells in the static host CSR neighbor list!
                            if (sh->cell_off[nid + 1] > sh->cell_off[nid]) uniq.insert(nid);
                        }
                sh->nbr_cells.insert(sh->nbr_cells.end(), uniq.begin(), uniq.end());
            }
        }
    }
    sh->nbr_off[n_cells] = static_cast<int>(sh->nbr_cells.size());
    return sh;
}

// ---------------------------------------------------------------- cell list
void CellList::setup(const Box& box, double cutoff, size_t site_capacity_hint) {
    box_ = box;
    for (int a = 0; a < 3; ++a) nc_[a] = std::max(1, static_cast<int>(std::floor(box.L[a] / cutoff)));
    const int total = nc_[0] * nc_[1] * nc_[2];
    members_.assign(total, {});
    neighbours_.assign(total, {});
    for (int cx = 0; cx < nc_[0]; ++cx)
        for (int cy = 0; cy < nc_[1]; ++cy)
            for (int cz = 0; cz < nc_[2]; ++cz) {
                std::set<int> uniq;
                for (int dx = -1; dx <= 1; ++dx)
                    for (int dy = -1; dy <= 1; ++dy)
                        for (int dz = -1; dz <= 1; ++dz) {
                            const int x = ((cx + dx) % nc_[0] + nc_[0]) % nc_[0];
                            const int y = ((cy + dy) % nc_[1] + nc_[1]) % nc_[1];
                            const int z = ((cz + dz) % nc_[2] + nc_[2]) % nc_[2];
                            uniq.insert((x * nc_[1] + y) * nc_[2] + z);
                        }
                neighbours_[(cx * nc_[1] + cy) * nc_[2] + cz].assign(uniq.begin(), uniq.end());
            }
    site_cell_.clear();
    site_cell_.reserve(site_capacity_hint);
}

void CellList::clear() {
    for (auto& m : members_) m.clear();
    site_cell_.clear();
}

int CellList::cell_of(Vec3 p) const {
    int c[3];
    for (int a = 0; a < 3; ++a) {
        double t = p[a] * box_.invL[a];
        t -= std::floor(t);
        c[a] = std::min(nc_[a] - 1, static_cast<int>(t * nc_[a]));
    }
    return (c[0] * nc_[1] + c[1]) * nc_[2] + c[2];
}

void CellList::add(int site, Vec3 p) {
    if (static_cast<int>(site_cell_.size()) <= site) site_cell_.resize(site + 1, -1);
    const int c = cell_of(p);
    site_cell_[site] = c;
    members_[c].push_back(site);
}

void CellList::remove(int site) {
    auto& v = members_[site_cell_[site]];
    auto it = std::find(v.begin(), v.end(), site);
    require(it != v.end(), "cell list: site not found");
    *it = v.back();
    v.pop_back();
    site_cell_[site] = -1;
}

void CellList::relabel(int old_site, int new_site) {
    const int c = site_cell_[old_site];
    auto& v = members_[c];
    auto it = std::find(v.begin(), v.end(), old_site);
    require(it != v.end(), "cell list: site not found");
    *it = new_site;
    if (static_cast<int>(site_cell_.size()) <= new_site) site_cell_.resize(new_site + 1, -1);
    site_cell_[new_site] = c;
    site_cell_[old_site] = -1;
}

void CellList::move(int site, Vec3 p) {
    const int c = cell_of(p);
    if (c == site_cell_[site]) return;
    remove(site);
    site_cell_[site] = c;
    members_[c].push_back(site);
}

// ---------------------------------------------------------------- system
System::System(const Box& box, std::vector<MolTemplate> templates,
               std::vector<std::vector<Vec3>> initial_positions,
               const std::vector<SpeciesConfig>& sp_cfg,
               double cutoff, double alpha, bool dispersion_correction)
    : box_(box),
      cutoff_(cutoff),
      cutoff2_(cutoff * cutoff),
      alpha_(alpha),
      bg_coeff_(-kCoulomb * kPi / (2.0 * alpha * alpha * box.volume())),
      dispersion_correction_(dispersion_correction) {
    require(!templates.empty(), "System requires at least one species");
    require(templates.size() == initial_positions.size() && templates.size() == sp_cfg.size(),
            "System: species vector size mismatch");
    for (int a = 0; a < 3; ++a)
        require(2.0 * cutoff <= box.L[a], "cutoff must not exceed half of every box edge (minimum image)");

    const int nsp = static_cast<int>(templates.size());
    sp_.resize(nsp);
    total_q_ = 0.0;

    for (int s = 0; s < nsp; ++s) {
        auto& S = sp_[s];
        S.tmpl = std::move(templates[s]);
        S.tmpl.finalize();
        S.ns = S.tmpl.n();
        S.pos = std::move(initial_positions[s]);
        require(S.pos.size() % static_cast<size_t>(S.ns) == 0,
                "positions file for species " + S.tmpl.name + " is not a multiple of template size");
        S.nmol = static_cast<int>(S.pos.size() / static_cast<size_t>(S.ns));
        S.pivot = sp_cfg[s].pivot;
        double q2 = 0.0;
        S.disp_moments.fill(0.0);
        S.disp_diag = 0.0;
        for (const auto& st : S.tmpl.sites) {
            q2 += st.q * st.q;
            S.kq.push_back(kCoulomb * st.q);
            S.hsig.push_back(0.5 * st.sigma);
            S.seps.push_back(2.0 * std::sqrt(st.eps));
            accumulate_disp_site(st.sigma, st.eps, cutoff_, S.disp_moments, S.disp_diag);
        }
        S.self_mol = -kCoulomb * alpha_ / std::sqrt(kPi) * q2;
        S.gas_ref = sp_cfg[s].gas_ref_auto ? S.tmpl.auto_gas_energy() : sp_cfg[s].gas_reference;
        S.excl_idx.assign(static_cast<size_t>(S.ns) * S.ns, -1);
        for (size_t k = 0; k < S.tmpl.exceptions.size(); ++k) {
            const auto& ex = S.tmpl.exceptions[k];
            S.excl_idx[static_cast<size_t>(ex.i) * S.ns + ex.j] = static_cast<int>(k);
            S.excl_idx[static_cast<size_t>(ex.j) * S.ns + ex.i] = static_cast<int>(k);
        }
        total_q_ += S.nmol * S.tmpl.net_charge;
        S.cells.setup(box_, cutoff_, S.pos.size() + 1024);
        rebuild_cells(s);
    }

    // Build all cross-species Lorentz-Berthelot pair tables and molecule-molecule dispersion tables.
    cross_.resize(static_cast<size_t>(nsp) * nsp);
    disp_sp_sp_.assign(static_cast<size_t>(nsp) * nsp, 0.0);
    for (int sa = 0; sa < nsp; ++sa) {
        for (int sb = 0; sb < nsp; ++sb) {
            auto& T = cross_[static_cast<size_t>(sa) * nsp + sb];
            const int na = sp_[sa].ns, nb = sp_[sb].ns;
            T.ns_a = na;
            T.ns_b = nb;
            T.qq.resize(static_cast<size_t>(na) * nb);
            T.sig2.resize(static_cast<size_t>(na) * nb);
            T.eps4.resize(static_cast<size_t>(na) * nb);
            for (int i = 0; i < na; ++i) {
                const auto& a = sp_[sa].tmpl.sites[i];
                for (int j = 0; j < nb; ++j) {
                    const auto& b = sp_[sb].tmpl.sites[j];
                    const size_t idx = static_cast<size_t>(i) * nb + j;
                    T.qq[idx] = kCoulomb * a.q * b.q;
                    const double sig = 0.5 * (a.sigma + b.sigma);
                    T.sig2[idx] = sig * sig;
                    T.eps4[idx] = 4.0 * std::sqrt(a.eps * b.eps);
                }
            }
            disp_sp_sp_[static_cast<size_t>(sa) * nsp + sb] =
                disp_pair_sum(sp_[sa].disp_moments, sp_[sb].disp_moments, cutoff_);
        }
    }
}

void System::update_species_host_disp() {
    for (auto& S : sp_) {
        S.disp_vs_host = host_ ? disp_pair_sum(S.disp_moments, host_->moments, cutoff_) : 0.0;
    }
}

void System::set_host(const std::vector<HostSite>& host) {
    require(!host_, "set_host: the host is already set");
    if (host.empty()) return;
    set_shared_host(SharedHost::build(box_, cutoff_, alpha_, host));
}

void System::set_shared_host(std::shared_ptr<const SharedHost> shared) {
    require(!host_, "set_shared_host: the host is already set");
    if (!shared || shared->pos.empty()) return;
    host_ = std::move(shared);
    total_q_ += host_->net_q;
    update_species_host_disp();
}

const std::vector<Vec3>& System::host_positions() const {
    static const std::vector<Vec3> empty;
    return host_ ? host_->pos : empty;
}

const std::vector<double>& System::host_charges() const {
    static const std::vector<double> empty;
    return host_ ? host_->q : empty;
}

const std::vector<HostSite>& System::host_meta() const {
    static const std::vector<HostSite> empty;
    return host_ ? host_->meta : empty;
}

double System::disp_energy_for_delta(int sp_delta, int dn) const {
    if (!dispersion_correction_) return 0.0;
    const int nsp = n_species();
    long long n_tot = host_ ? static_cast<long long>(host_->pos.size()) : 0;
    double S = host_ ? host_->disp_S_host : 0.0;

    for (int sa = 0; sa < nsp; ++sa) {
        const long long na = sp_[sa].nmol + (sa == sp_delta ? dn : 0);
        if (na == 0) continue;
        const double dna = static_cast<double>(na);
        n_tot += na * sp_[sa].ns;
        S += dna * (sp_[sa].disp_vs_host + 0.5 * sp_[sa].disp_diag);
        S += 0.5 * dna * dna * disp_sp_sp_[static_cast<size_t>(sa) * nsp + sa];
        for (int sb = sa + 1; sb < nsp; ++sb) {
            const long long nb = sp_[sb].nmol + (sb == sp_delta ? dn : 0);
            if (nb == 0) continue;
            S += dna * static_cast<double>(nb) * disp_sp_sp_[static_cast<size_t>(sa) * nsp + sb];
        }
    }
    const double u_full =
        (n_tot > 0)
            ? (4.0 * kPi / box_.volume()) * (static_cast<double>(n_tot) / static_cast<double>(n_tot + 1)) * S
            : 0.0;
    const double u_host = host_ ? host_->disp_host_only : 0.0;
    return u_full - u_host;
}

double System::disp_energy() const {
    return disp_energy_for_delta(-1, 0);
}

double System::delta_disp(int sp, int dn) const {
    if (!dispersion_correction_ || dn == 0) return 0.0;
    return disp_energy_for_delta(sp, dn) - disp_energy_for_delta(-1, 0);
}

void System::rebuild_cells(int sp) {
    auto& S = sp_[sp];
    S.cells.clear();
    for (int i = 0; i < static_cast<int>(S.pos.size()); ++i) S.cells.add(i, S.pos[i]);
}

int System::total_molecules() const {
    int n = 0;
    for (const auto& S : sp_) n += S.nmol;
    return n;
}

int System::total_mobile() const {
    int n = 0;
    for (const auto& S : sp_) n += (S.nmol - S.n_stationary);
    return n;
}

Vec3 System::pose_origin(int sp, const Vec3* pose) const {
    if (sp_[sp].pivot == PivotMode::Site0 || sp_[sp].ns == 1) return pose[0];
    Vec3 sum{0, 0, 0};
    const int ns = sp_[sp].ns;
    for (int s = 0; s < ns; ++s) sum = sum + pose[s];
    return (1.0 / static_cast<double>(ns)) * sum;
}

PairSums System::pose_vs_rest(int sp, const Vec3* pose, int exclude_mol, double clash_lj_limit) const {
    PairSums out;
    if (host_) {
        out = pose_vs_host(sp, pose, clash_lj_limit);
        if (out.overlap) return out;
    }
    const double rem_limit = (clash_lj_limit > 0.0) ? std::max(1.0, clash_lj_limit - out.lj) : 0.0;
    const PairSums m = pose_vs_molecules(sp, pose, exclude_mol, rem_limit);
    out.lj += m.lj;
    out.real += m.real;
    out.overlap = out.overlap || m.overlap;
    return out;
}

PairSums System::pose_vs_host(int sp, const Vec3* pose, double clash_lj_limit) const {
    PairSums out;
    if (!host_) return out;
    const SharedHost& H = *host_;
    const auto& S = sp_[sp];
    const double ov2 = kOverlapDistance * kOverlapDistance;
    const CompactHostAtom* atoms = H.atoms.data();
    const int* cell_off = H.cell_off.data();
    const int* nbr_off = H.nbr_off.data();
    const int* nbr_cells = H.nbr_cells.data();

    for (int a = 0; a < S.ns; ++a) {
        const Vec3 pa = pose[a];
        const double kq = S.kq[a], hs = S.hsig[a], se = S.seps[a];
        const int c0 = H.cell_of(pa);
        const int nb_beg = nbr_off[c0], nb_end = nbr_off[c0 + 1];
        for (int ni = nb_beg; ni < nb_end; ++ni) {
            const int c = nbr_cells[ni];
            const int a_beg = cell_off[c], a_end = cell_off[c + 1];
            for (int idx = a_beg; idx < a_end; ++idx) {
                const CompactHostAtom& ha = atoms[idx];
                const Vec3 d = box_.minimg({pa.x - ha.x, pa.y - ha.y, pa.z - ha.z});
                const double r2 = dot(d, d);
                if (r2 < ov2) {
                    out.overlap = true;
                    return out;
                }
                if (r2 >= cutoff2_) continue;
                const double e4 = se * ha.seps;
                if (e4 != 0.0) {
                    const double sig = hs + ha.hsig;
                    const double x = sig * sig / r2;
                    const double x3 = x * x * x;
                    const double ulj = e4 * (x3 * x3 - x3);
                    out.lj += ulj;
                    if (clash_lj_limit > 0.0 && (ulj > clash_lj_limit || out.lj > clash_lj_limit)) {
                        out.overlap = true;
                        return out;
                    }
                }
                if (ha.q != 0.0 && kq != 0.0) {
                    const double r = std::sqrt(r2);
                    out.real += kq * ha.q * std::erfc(alpha_ * r) / r;
                }
            }
        }
    }
    return out;
}

PairSums System::pose_vs_molecules(int sp, const Vec3* pose, int exclude_mol, double clash_lj_limit) const {
    PairSums out;
    const int nsa = sp_[sp].ns;
    const double ov2 = kOverlapDistance * kOverlapDistance;
    const int nsp = n_species();

    for (int sp2 = 0; sp2 < nsp; ++sp2) {
        const auto& S2 = sp_[sp2];
        if (S2.nmol == 0) continue;
        const int nsb = S2.ns;
        const auto& T = cross(sp, sp2);
        const bool same_sp = (sp == sp2);
        for (int a = 0; a < nsa; ++a) {
            const Vec3 pa = pose[a];
            const double* qq = &T.qq[static_cast<size_t>(a) * nsb];
            const double* s2 = &T.sig2[static_cast<size_t>(a) * nsb];
            const double* e4 = &T.eps4[static_cast<size_t>(a) * nsb];
            for (int c : S2.cells.neighbours(S2.cells.cell_of(pa))) {
                for (int b : S2.cells.members(c)) {
                    const int mb = b / nsb;
                    if (same_sp && mb == exclude_mol) continue;
                    const Vec3 d = box_.minimg(pa - S2.pos[b]);
                    const double r2 = dot(d, d);
                    if (r2 < ov2) {
                        out.overlap = true;
                        return out;
                    }
                    if (r2 >= cutoff2_) continue;
                    const int sb = b - mb * nsb;
                    if (e4[sb] != 0.0) {
                        const double x = s2[sb] / r2;
                        const double x3 = x * x * x;
                        const double ulj = e4[sb] * (x3 * x3 - x3);
                        out.lj += ulj;
                        if (clash_lj_limit > 0.0 && (ulj > clash_lj_limit || out.lj > clash_lj_limit)) {
                            out.overlap = true;
                            return out;
                        }
                    }
                    if (qq[sb] != 0.0) {
                        const double r = std::sqrt(r2);
                        out.real += qq[sb] * std::erfc(alpha_ * r) / r;
                    }
                }
            }
        }
    }
    return out;
}

double System::pose_bare_mobile_molecule(int sp, const Vec3* pose, int exclude_mol) const {
    double sum = 0.0;
    const int nsa = sp_[sp].ns;
    const Vec3 o = pose[0];
    const int nsp = n_species();
    for (int sp2 = 0; sp2 < nsp; ++sp2) {
        const auto& S2 = sp_[sp2];
        if (S2.nmol == S2.n_stationary) continue;
        const int nsb = S2.ns;
        const auto& T = cross(sp, sp2);
        const bool same_sp = (sp == sp2);
        for (int c : S2.cells.neighbours(S2.cells.cell_of(o))) {
            for (int b : S2.cells.members(c)) {
                const int mb = b / nsb;
                if (b != mb * nsb || mb < S2.n_stationary || (same_sp && mb == exclude_mol)) continue;
                const Vec3 d0 = box_.minimg(o - S2.pos[b]);
                if (dot(d0, d0) >= cutoff2_) continue;
                const Vec3* other = &S2.pos[b];
                for (int i = 0; i < nsa; ++i) {
                    const double* qq = &T.qq[static_cast<size_t>(i) * nsb];
                    for (int j = 0; j < nsb; ++j) {
                        if (qq[j] == 0.0) continue;
                        const Vec3 d = box_.minimg(pose[i] - other[j]);
                        const double r2 = dot(d, d);
                        const double r = std::sqrt(r2);
                        sum += r2 < cutoff2_ ? qq[j] * std::erf(alpha_ * r) / r : qq[j] / r;
                    }
                }
            }
        }
    }
    return sum;
}

IntraTerms System::intra_terms(int sp, const Vec3* pose) const {
    IntraTerms out;
    const auto& S = sp_[sp];
    const int ns = S.ns;
    if (ns <= 1) return out;
    const auto& T = cross(sp, sp);

    if (S.tmpl.exclude_all_intra) {
        for (int i = 0; i < ns; ++i) {
            const double* qq = &T.qq[static_cast<size_t>(i) * ns];
            for (int j = i + 1; j < ns; ++j) {
                if (qq[j] == 0.0) continue;
                const Vec3 d = pose[i] - pose[j];
                const double r = std::sqrt(dot(d, d));
                out.excl -= qq[j] * std::erf(alpha_ * r) / r;
            }
        }
        return out;
    }

    for (int i = 0; i < ns; ++i) {
        const double* qq = &T.qq[static_cast<size_t>(i) * ns];
        const double* s2 = &T.sig2[static_cast<size_t>(i) * ns];
        const double* e4 = &T.eps4[static_cast<size_t>(i) * ns];
        for (int j = i + 1; j < ns; ++j) {
            const Vec3 d = pose[i] - pose[j];
            const double r2 = dot(d, d);
            const double r = std::sqrt(r2);
            const int eidx = S.excl_idx[static_cast<size_t>(i) * ns + j];
            if (eidx >= 0) {
                if (qq[j] != 0.0) out.excl -= qq[j] * std::erf(alpha_ * r) / r;
                const auto& ex = S.tmpl.exceptions[eidx];
                if (ex.qprod != 0.0) out.e14 += kCoulomb * ex.qprod / r;
                if (ex.eps != 0.0) {
                    const double x = (ex.sigma * ex.sigma) / r2;
                    const double x3 = x * x * x;
                    out.e14 += 4.0 * ex.eps * (x3 * x3 - x3);
                }
            } else {
                if (r2 < cutoff2_) {
                    if (qq[j] != 0.0) out.intra_nb += qq[j] * std::erfc(alpha_ * r) / r;
                    if (e4[j] != 0.0) {
                        const double x = s2[j] / r2;
                        const double x3 = x * x * x;
                        out.intra_nb += e4[j] * (x3 * x3 - x3);
                    }
                }
            }
        }
    }
    return out;
}

void System::replace(int sp, int mol, const Vec3* pose) {
    auto& S = sp_[sp];
    for (int s = 0; s < S.ns; ++s) {
        const int id = mol * S.ns + s;
        S.pos[id] = pose[s];
        S.cells.move(id, pose[s]);
    }
}

void System::insert(int sp, const Vec3* pose) {
    auto& S = sp_[sp];
    for (int s = 0; s < S.ns; ++s) {
        S.pos.push_back(pose[s]);
        S.cells.add(S.nmol * S.ns + s, pose[s]);
    }
    ++S.nmol;
    total_q_ += S.tmpl.net_charge;
}

void System::erase_swap_last(int sp, int mol) {
    auto& S = sp_[sp];
    require(mol >= S.n_stationary && mol < S.nmol, "erase: molecule is not mobile");
    const int last = S.nmol - 1;
    for (int s = 0; s < S.ns; ++s) S.cells.remove(mol * S.ns + s);
    if (mol != last) {
        for (int s = 0; s < S.ns; ++s) {
            S.cells.relabel(last * S.ns + s, mol * S.ns + s);
            S.pos[mol * S.ns + s] = S.pos[last * S.ns + s];
        }
    }
    S.pos.resize(static_cast<size_t>(last) * S.ns);
    --S.nmol;
    total_q_ -= S.tmpl.net_charge;
}

void System::clear_mobile(int sp) {
    auto& S = sp_[sp];
    const int removed = S.nmol - S.n_stationary;
    if (removed <= 0) return;
    S.pos.resize(static_cast<size_t>(S.n_stationary) * S.ns);
    S.nmol = S.n_stationary;
    total_q_ -= removed * S.tmpl.net_charge;
    rebuild_cells(sp);
}

EnergyTerms System::terms_cells() const {
    EnergyTerms t;
    for (int sp = 0; sp < n_species(); ++sp) {
        const auto& S = sp_[sp];
        for (int m = 0; m < S.nmol; ++m) {
            const Vec3* p = pose(sp, m);
            const PairSums pm = pose_vs_molecules(sp, p, m);
            const PairSums ph = pose_vs_host(sp, p);
            t.lj += 0.5 * pm.lj + ph.lj;
            t.real += 0.5 * pm.real + ph.real;
            const IntraTerms it = intra_terms(sp, p);
            t.excl += it.excl;
            t.e14 += it.e14;
            t.intra_nb += it.intra_nb;
        }
        t.self += S.self_mol * S.nmol;
    }
    t.disp = disp_energy();
    t.host_self = host_self_energy();
    t.bg = bg_energy();
    return t;
}

EnergyTerms System::terms_brute() const {
    EnergyTerms t;
    const int nsp = n_species();
    for (int sa = 0; sa < nsp; ++sa) {
        const auto& Sa = sp_[sa];
        for (int sb = sa; sb < nsp; ++sb) {
            const auto& Sb = sp_[sb];
            const auto& T = cross(sa, sb);
            for (int ma = 0; ma < Sa.nmol; ++ma) {
                const Vec3* pa = pose(sa, ma);
                const int mb_start = (sa == sb) ? (ma + 1) : 0;
                for (int mb = mb_start; mb < Sb.nmol; ++mb) {
                    const Vec3* pb = pose(sb, mb);
                    for (int i = 0; i < Sa.ns; ++i) {
                        const double* qq = &T.qq[static_cast<size_t>(i) * Sb.ns];
                        const double* s2 = &T.sig2[static_cast<size_t>(i) * Sb.ns];
                        const double* e4 = &T.eps4[static_cast<size_t>(i) * Sb.ns];
                        for (int j = 0; j < Sb.ns; ++j) {
                            const Vec3 d = box_.minimg(pa[i] - pb[j]);
                            const double r2 = dot(d, d);
                            if (r2 >= cutoff2_) continue;
                            const double r = std::sqrt(r2);
                            if (qq[j] != 0.0) t.real += qq[j] * std::erfc(alpha_ * r) / r;
                            if (e4[j] != 0.0) {
                                const double x = s2[j] / r2;
                                const double x3 = x * x * x;
                                t.lj += e4[j] * (x3 * x3 - x3);
                            }
                        }
                    }
                }
            }
        }
    }
    const auto& hpos = host_positions();
    const auto& hq = host_charges();
    for (int sp = 0; sp < nsp; ++sp) {
        const auto& S = sp_[sp];
        for (int m = 0; m < S.nmol; ++m) {
            const Vec3* p = pose(sp, m);
            if (host_) {
                for (int i = 0; i < S.ns; ++i) {
                    for (size_t h = 0; h < hpos.size(); ++h) {
                        const Vec3 d = box_.minimg(p[i] - hpos[h]);
                        const double r2 = dot(d, d);
                        if (r2 >= cutoff2_) continue;
                        const double r = std::sqrt(r2);
                        if (hq[h] != 0.0 && S.kq[i] != 0.0)
                            t.real += S.kq[i] * hq[h] * std::erfc(alpha_ * r) / r;
                        const double e4 = S.seps[i] * host_->seps[h];
                        if (e4 != 0.0) {
                            const double sig = S.hsig[i] + host_->hsig[h];
                            const double x = sig * sig / r2;
                            const double x3 = x * x * x;
                            t.lj += e4 * (x3 * x3 - x3);
                        }
                    }
                }
            }
            const IntraTerms it = intra_terms(sp, p);
            t.excl += it.excl;
            t.e14 += it.e14;
            t.intra_nb += it.intra_nb;
        }
        t.self += S.self_mol * S.nmol;
    }
    t.disp = disp_energy();
    t.host_self = host_self_energy();
    t.bg = bg_energy();
    return t;
}

void System::write_pdb_model(FILE* fp, int model_idx, const std::string& remark, bool include_host) const {
    if (!fp) return;
    std::fprintf(fp, "MODEL %8d\n", model_idx);
    if (!remark.empty()) std::fprintf(fp, "REMARK %s\n", remark.c_str());
    std::fprintf(fp, "CRYST1%9.3f%9.3f%9.3f%7.2f%7.2f%7.2f P 1           1\n",
                 box_.L.x * 10.0, box_.L.y * 10.0, box_.L.z * 10.0, 90.0, 90.0, 90.0);
    int serial = 0;
    if (include_host && host_) {
        for (const auto& h : host_->meta) {
            ++serial;
            const std::string an = pad_atom_name(h.atom_name);
            const std::string rn = pad_res_name(h.res_name);
            const int rid = h.res_id % 10000;
            std::fprintf(fp, "ATOM  %5d %4s %3s %c%4d    %8.3f%8.3f%8.3f%6.2f%6.2f          %2s\n",
                         serial % 100000, an.c_str(), rn.c_str(), h.chain, rid,
                         h.r.x * 10.0, h.r.y * 10.0, h.r.z * 10.0, 1.0, h.q, h.element.c_str());
        }
    }
    for (int sp = 0; sp < n_species(); ++sp) {
        const auto& S = sp_[sp];
        const char chain = static_cast<char>('L' + (sp % 14));
        const std::string rn = pad_res_name(S.tmpl.name);
        for (int m = 0; m < S.nmol; ++m) {
            const Vec3* p = pose(sp, m);
            const int rid = (m + 1) % 10000;
            const double occ = mobile(sp, m) ? 1.0 : 0.0;
            for (int s = 0; s < S.ns; ++s) {
                ++serial;
                const auto& st = S.tmpl.sites[s];
                const std::string an = pad_atom_name(st.atom_name);
                std::fprintf(fp, "HETATM%5d %4s %3s %c%4d    %8.3f%8.3f%8.3f%6.2f%6.2f          %2s\n",
                             serial % 100000, an.c_str(), rn.c_str(), chain, rid,
                             p[s].x * 10.0, p[s].y * 10.0, p[s].z * 10.0, occ, st.q, st.element.c_str());
            }
        }
    }
    std::fprintf(fp, "ENDMDL\n");
}

}  // namespace dupme
