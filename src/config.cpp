// config.cpp: parser for global and per-species "[species NAME]" configuration files.
#include "config.hpp"

#include <algorithm>
#include <cctype>
#include <fstream>
#include <functional>
#include <sstream>

namespace dupme {

RecipMode parse_recip_mode(const std::string& s) {
    if (s == "full") return RecipMode::Full;
    if (s == "update") return RecipMode::Update;
    if (s == "static") return RecipMode::Static;
    if (s == "sf") return RecipMode::SF;
    if (s == "pgp_full") return RecipMode::PgpFull;
    throw std::runtime_error("unknown recip_mode: " + s);
}

int Config::resolve_species_index(const std::string& spec) const {
    if (spec.empty()) return 0;
    for (size_t i = 0; i < species.size(); ++i)
        if (species[i].name == spec) return static_cast<int>(i);
    // Try integer index.
    std::istringstream is(spec);
    int idx = -1;
    std::string extra;
    if ((is >> idx) && !(is >> extra) && idx >= 0 && idx < static_cast<int>(species.size())) return idx;
    throw std::runtime_error("unknown species selector: " + spec);
}

namespace {

std::string trim(const std::string& s) {
    const auto b = s.find_first_not_of(" \t\r\n");
    if (b == std::string::npos) return "";
    const auto e = s.find_last_not_of(" \t\r\n");
    return s.substr(b, e - b + 1);
}

std::string directory_of(const std::string& path) {
    const auto p = path.find_last_of("/\\");
    return p == std::string::npos ? std::string() : path.substr(0, p + 1);
}

bool is_absolute(const std::string& p) {
    return !p.empty() && (p[0] == '/' || p[0] == '\\' || (p.size() > 1 && p[1] == ':'));
}

template <class T>
T one(const std::string& key, const std::string& v) {
    std::istringstream is(v);
    T out{};
    require(static_cast<bool>(is >> out), "bad value for " + key + ": " + v);
    std::string extra;
    require(!(is >> extra), "too many values for " + key + ": " + v);
    return out;
}

template <class T, size_t N>
std::array<T, N> several(const std::string& key, const std::string& v) {
    std::istringstream is(v);
    std::array<T, N> out{};
    for (auto& x : out) require(static_cast<bool>(is >> x), "bad value for " + key + ": " + v);
    std::string extra;
    require(!(is >> extra), "too many values for " + key + ": " + v);
    return out;
}

std::vector<double> double_list(const std::string& key, const std::string& v) {
    std::istringstream is(v);
    std::vector<double> out;
    double x = 0;
    while (is >> x) out.push_back(x);
    require(!out.empty(), "empty list for " + key);
    return out;
}

bool parse_species_key(const std::string& key, const std::string& val, SpeciesConfig& sp,
                       const std::function<std::string(const std::string&)>& resolve) {
    if (key == "template_file") { sp.template_file = resolve(val); return true; }
    if (key == "positions_file") { sp.positions_file = resolve(val); return true; }
    if (key == "final_positions") { sp.final_positions = resolve(val); return true; }
    if (key == "region") {
        std::istringstream is(val);
        std::string kind;
        is >> kind;
        if (kind == "box") {
            sp.region = RegionKind::Box;
        } else if (kind == "sphere") {
            sp.region = RegionKind::Sphere;
            require(static_cast<bool>(is >> sp.sphere_center.x >> sp.sphere_center.y >> sp.sphere_center.z >>
                                      sp.sphere_radius),
                    "region = sphere needs cx cy cz r");
            require(sp.sphere_radius > 0.0, "sphere radius must be > 0");
        } else {
            throw std::runtime_error("unknown region: " + val);
        }
        return true;
    }
    if (key == "B") { sp.B = one<double>(key, val); sp.has_B_ref = false; return true; }
    if (key == "B_ref" || key == "b_ref") { sp.B_ref = one<double>(key, val); sp.has_B_ref = true; return true; }
    if (key == "move_weights") { sp.move_weights = several<double, 4>(key, val); return true; }
    if (key == "max_translation") { sp.max_translation = one<double>(key, val); return true; }
    if (key == "max_rotation_deg") { sp.max_rotation_deg = one<double>(key, val); return true; }
    if (key == "max_molecules") { sp.max_molecules = one<int>(key, val); return true; }
    if (key == "pivot") {
        if (val == "site0") sp.pivot = PivotMode::Site0;
        else if (val == "com") sp.pivot = PivotMode::COM;
        else throw std::runtime_error("pivot must be site0 or com: " + val);
        sp.pivot_explicit = true;
        return true;
    }
    if (key == "gas_reference") {
        if (val == "auto") {
            sp.gas_ref_auto = true;
        } else {
            sp.gas_ref_auto = false;
            sp.gas_reference = one<double>(key, val);
        }
        return true;
    }
    return false;
}

}  // namespace

Config read_config(const std::string& path) {
    std::ifstream in(path);
    require(static_cast<bool>(in), "cannot open config file " + path);
    const std::string dir = directory_of(path);
    std::function<std::string(const std::string&)> resolve = [&](const std::string& p) {
        return (p.empty() || is_absolute(p)) ? p : dir + p;
    };

    Config c;
    SpeciesConfig legacy_sp;
    bool used_legacy_species = false;
    bool in_species_section = false;
    bool have_box = false, have_alpha = false;

    std::string line;
    while (std::getline(in, line)) {
        const auto hash = line.find('#');
        if (hash != std::string::npos) line = line.substr(0, hash);
        line = trim(line);
        if (line.empty()) continue;

        // Section header: [species NAME] or [global]
        if (line.front() == '[' && line.back() == ']') {
            const std::string inner = trim(line.substr(1, line.size() - 2));
            std::istringstream is(inner);
            std::string sec, name;
            is >> sec;
            if (sec == "species") {
                SpeciesConfig sp;
                if (is >> name) sp.name = name;
                else sp.name = "SP" + std::to_string(c.species.size());
                sp.pivot = PivotMode::COM;  // default to COM for explicit multi-species blocks
                c.species.push_back(sp);
                in_species_section = true;
                continue;
            }
            if (sec == "global") {
                in_species_section = false;
                continue;
            }
            throw std::runtime_error("unknown config section: [" + inner + "]");
        }

        const auto eq = line.find('=');
        require(eq != std::string::npos, "config line without '=': " + line);
        const std::string key = trim(line.substr(0, eq));
        const std::string val = trim(line.substr(eq + 1));

        if (in_species_section) {
            if (parse_species_key(key, val, c.species.back(), resolve)) continue;
            throw std::runtime_error("unknown key inside [species " + c.species.back().name + "]: " + key);
        }

        if (key == "box") {
            auto b = several<double, 3>(key, val);
            c.box = {b[0], b[1], b[2]};
            have_box = true;
        } else if (key == "temperature") c.temperature = one<double>(key, val);
        else if (key == "cutoff") c.cutoff = one<double>(key, val);
        else if (key == "alpha") { c.alpha = one<double>(key, val); have_alpha = true; }
        else if (key == "mesh") c.mesh = several<int, 3>(key, val);
        else if (key == "order") c.order = one<int>(key, val);
        else if (key == "v_ref") c.v_ref = one<double>(key, val);
        else if (key == "recip_mode") { c.recip_mode_name = val; c.recip_mode = parse_recip_mode(val); }
        else if (key == "refresh_every") c.refresh_every = one<int>(key, val);
        else if (key == "pending_age_limit") c.pending_age_limit = one<int>(key, val);
        else if (key == "pending_capacity") c.pending_capacity = static_cast<size_t>(one<long long>(key, val));
        else if (key == "use_subbox") c.use_subbox = one<int>(key, val) != 0;
        else if (key == "coalesce_pending") c.coalesce_pending = one<int>(key, val) != 0;
        else if (key == "patch_toeplitz") c.patch_toeplitz = one<int>(key, val) != 0;
        else if (key == "patch_toeplitz_min_sites") c.patch_toeplitz_min_sites = one<int>(key, val);
        else if (key == "dispersion_correction") c.dispersion_correction = one<int>(key, val) != 0;
        else if (key == "cavity_bias") c.cavity_bias = one<int>(key, val) != 0;
        else if (key == "cavity_grid_spacing") c.cavity_grid_spacing = one<double>(key, val);
        else if (key == "cavity_core_radius") c.cavity_core_radius = one<double>(key, val);
        else if (key == "cavity_min_weight") c.cavity_min_weight = one<double>(key, val);
        else if (key == "static_restore_self") c.static_restore_self = one<int>(key, val) != 0;
        else if (key == "pgp_full_restore_self") c.pgp_full_restore_self = one<int>(key, val) != 0;
        else if (key == "pgp_full_grid") {
            require(val == "literal" || val == "algebraic", "pgp_full_grid must be literal or algebraic");
            c.pgp_full_literal = (val == "literal");
        }
        else if (key == "sf_tol") c.sf_tol = one<double>(key, val);
        else if (key == "host_file") c.host_file = resolve(val);
        else if (key == "host_pdb") c.host_pdb = resolve(val);
        else if (key == "steps") c.steps = one<long long>(key, val);
        else if (key == "equilibration_steps") c.equilibration_steps = one<long long>(key, val);
        else if (key == "seed") c.seed = one<unsigned long long>(key, val);
        else if (key == "summary_file") c.summary_file = resolve(val);
        else if (key == "moves_log") c.moves_log = resolve(val);
        else if (key == "moves_log_max_steps") c.moves_log_max_steps = one<long long>(key, val);
        else if (key == "trace_file") c.trace_file = resolve(val);
        else if (key == "trace_every") c.trace_every = one<long long>(key, val);
        else if (key == "pdb_file") c.pdb_file = resolve(val);
        else if (key == "pdb_every") c.pdb_every = one<long long>(key, val);
        else if (key == "pdb_include_host") c.pdb_include_host = one<int>(key, val) != 0;
        else if (key == "pdb_all_steps") c.pdb_all_steps = one<int>(key, val) != 0;
        else if (key == "grid_dx") c.grid_dx = resolve(val);
        else if (key == "grid_spacing") c.grid_spacing = one<double>(key, val);
        else if (key == "grid_species") c.grid_species = val;
        else if (key == "sacp_species") c.sacp_species = val;
        else if (key == "sacp_b_axis") {
            if (val == "ref") c.sacp_b_axis = BAxis::Ref;
            else if (val == "adams") c.sacp_b_axis = BAxis::Adams;
            else throw std::runtime_error("sacp_b_axis must be ref or adams: " + val);
        }
        else if (key == "sacp_b_start") c.sacp_b_start = one<double>(key, val);
        else if (key == "sacp_b_end") c.sacp_b_end = one<double>(key, val);
        else if (key == "sacp_b_step") c.sacp_b_step = one<double>(key, val);
        else if (key == "sacp_b_ladder") c.sacp_b_ladder = double_list(key, val);
        else if (key == "sacp_direction") {
            if (val == "down") c.sacp_direction = SacpDirection::Down;
            else if (val == "up") c.sacp_direction = SacpDirection::Up;
            else if (val == "both") c.sacp_direction = SacpDirection::Both;
            else throw std::runtime_error("sacp_direction must be down, up, or both: " + val);
        }
        else if (key == "sacp_replicates") c.sacp_replicates = one<int>(key, val);
        else if (key == "sacp_load_steps") c.sacp_load_steps = one<long long>(key, val);
        else if (key == "sacp_steps_per_window") c.sacp_steps_per_window = one<long long>(key, val);
        else if (key == "sacp_equil_per_window") c.sacp_equil_per_window = one<long long>(key, val);
        else if (key == "sacp_blocks") c.sacp_blocks = one<int>(key, val);
        else if (key == "windows_csv") c.windows_csv = resolve(val);
        else if (key == "rex_every") c.rex_every = one<long long>(key, val);
        else if (key == "titration_threads") c.titration_threads = one<int>(key, val);
        else if (key == "final_positions") {
            c.final_positions = resolve(val);
            legacy_sp.final_positions = c.final_positions;
        }
        else if (parse_species_key(key, val, legacy_sp, resolve)) {
            used_legacy_species = true;
        } else {
            throw std::runtime_error("unknown config key: " + key);
        }
    }

    if (c.species.empty()) {
        require(!legacy_sp.template_file.empty(), "config: template_file or [species ...] section is required");
        c.species.push_back(legacy_sp);
    } else {
        require(!used_legacy_species,
                "config: cannot mix top-level single-species keys (template_file/B/region/...) with [species ...] blocks");
    }

    require(have_box, "config: box is required");
    for (int a = 0; a < 3; ++a) require(c.box[a] > 0.0, "config: box dimensions must be > 0");
    require(c.temperature > 0.0, "config: temperature must be > 0");
    require(c.cutoff > 0.0, "config: cutoff must be > 0");
    require(have_alpha && c.alpha > 0.0, "config: alpha > 0 is required");
    require(c.order >= 3 && c.order <= kMaxOrder, "config: order must be in 3..8");
    for (int k : c.mesh) require(k >= c.order, "config: every mesh dimension must be >= order");
    require(c.v_ref > 0.0, "config: v_ref must be > 0");
    require(c.refresh_every >= 1, "config: refresh_every must be >= 1");
    require(c.pending_age_limit >= 0, "config: pending_age_limit must be >= 0");
    require(c.pending_capacity >= 128, "config: pending_capacity must be >= 128");
    require(c.patch_toeplitz_min_sites >= 1, "config: patch_toeplitz_min_sites must be >= 1");
    require(c.cavity_grid_spacing > 0.0, "config: cavity_grid_spacing must be > 0");
    require(c.cavity_core_radius >= 0.0, "config: cavity_core_radius must be >= 0");
    require(c.cavity_min_weight > 0.0 && c.cavity_min_weight <= 1.0,
            "config: cavity_min_weight must be in (0, 1]");
    require(c.titration_threads >= 0, "config: titration_threads must be >= 0");
    require(c.grid_spacing > 0.0, "config: grid_spacing must be > 0");
    require(c.sacp_replicates >= 1, "config: sacp_replicates must be >= 1");
    require(c.sacp_blocks >= 1, "config: sacp_blocks must be >= 1");

    double grand_weight = 0.0;
    for (size_t i = 0; i < c.species.size(); ++i) {
        auto& sp = c.species[i];
        require(!sp.template_file.empty(), "config: species " + sp.name + " requires template_file");
        require(sp.max_molecules >= 0, "config: max_molecules must be >= 0");
        double wsum = 0.0;
        for (double w : sp.move_weights) {
            require(w >= 0.0, "config: move_weights must be >= 0");
            wsum += w;
        }
        require((sp.move_weights[0] == 0.0) == (sp.move_weights[1] == 0.0),
                "config: species " + sp.name +
                    ": insertion and deletion move_weights must either both be > 0 (GCMC) or both be 0 (NVT)");
        grand_weight += wsum;
        if (c.recip_mode == RecipMode::Static)
            require(sp.region == RegionKind::Sphere, "config: recip_mode = static needs region = sphere");
    }
    require(grand_weight > 0.0, "config: total move weights across all species must be > 0");
    if (c.species.size() == 1 && !c.final_positions.empty() && c.species[0].final_positions.empty())
        c.species[0].final_positions = c.final_positions;

    return c;
}

}  // namespace dupme
