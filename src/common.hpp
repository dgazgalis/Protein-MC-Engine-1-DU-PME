// common.hpp: shared utilities (Vec3, physical constants, formatting, minimal JSON builder).
#pragma once

#include <array>
#include <cmath>
#include <cstdio>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace dupme {

constexpr double kCoulomb = 138.93545764438198;      // kJ mol^-1 nm e^-2 (OpenMM ONE_4PI_EPS0)
constexpr double kBoltzmann = 0.00831446261815324;   // kJ mol^-1 K^-1
constexpr double kPi = 3.14159265358979323846;
constexpr double kVRefStandard = 1.66053906660;      // nm^3 per molecule at 1 M standard state (CODATA 2018)
constexpr int kMaxOrder = 8;

struct Vec3 {
    double x = 0, y = 0, z = 0;
    double& operator[](int i) { return i == 0 ? x : (i == 1 ? y : z); }
    double operator[](int i) const { return i == 0 ? x : (i == 1 ? y : z); }
};

inline Vec3 operator+(Vec3 a, Vec3 b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
inline Vec3 operator-(Vec3 a, Vec3 b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
inline Vec3 operator*(double s, Vec3 a) { return {s * a.x, s * a.y, s * a.z}; }
inline double dot(Vec3 a, Vec3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline Vec3 cross(Vec3 a, Vec3 b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}

/// Format a double with 17 significant digits; non-finite values as "inf", "-inf", "nan".
inline std::string fmt17(double v) {
    if (std::isnan(v)) return "nan";
    if (std::isinf(v)) return v > 0 ? "inf" : "-inf";
    char buf[64];
    std::snprintf(buf, sizeof buf, "%.17g", v);
    return buf;
}

/// JSON-safe number (non-finite values become strings, which JSON can carry).
inline std::string jnum(double v) {
    if (!std::isfinite(v)) return "\"" + fmt17(v) + "\"";
    return fmt17(v);
}

/// Minimal ordered JSON object builder.
class Json {
public:
    Json& num(const std::string& k, double v) { return raw(k, jnum(v)); }
    Json& integer(const std::string& k, long long v) { return raw(k, std::to_string(v)); }
    Json& boolean(const std::string& k, bool v) { return raw(k, v ? "true" : "false"); }
    Json& str(const std::string& k, const std::string& v) { return raw(k, "\"" + escape(v) + "\""); }
    Json& obj(const std::string& k, const Json& j) { return raw(k, j.dump()); }
    Json& arr(const std::string& k, const std::vector<double>& v) {
        std::string s = "[";
        for (size_t i = 0; i < v.size(); ++i) s += (i ? ", " : "") + jnum(v[i]);
        return raw(k, s + "]");
    }
    Json& arr_int(const std::string& k, const std::vector<long long>& v) {
        std::string s = "[";
        for (size_t i = 0; i < v.size(); ++i) s += (i ? ", " : "") + std::to_string(v[i]);
        return raw(k, s + "]");
    }
    Json& arr(const std::string& k, const std::vector<Json>& v) {
        std::string s = "[";
        for (size_t i = 0; i < v.size(); ++i) s += (i ? ", " : "") + v[i].dump();
        return raw(k, s + "]");
    }
    Json& raw(const std::string& k, const std::string& v) {
        items_.emplace_back(k, v);
        return *this;
    }
    std::string dump(int indent = 0) const {
        std::string pad(indent + 1, ' '), s = "{";
        for (size_t i = 0; i < items_.size(); ++i) {
            s += (i ? ",\n" : "\n") + pad + "\"" + escape(items_[i].first) + "\": " + items_[i].second;
        }
        return s + (items_.empty() ? "}" : "\n" + std::string(indent, ' ') + "}");
    }

private:
    static std::string escape(const std::string& s) {
        std::string o;
        for (char c : s) {
            if (c == '"' || c == '\\') o += '\\';
            else if (c == '\n') { o += "\\n"; continue; }
            else if (c == '\r') { o += "\\r"; continue; }
            else if (c == '\t') { o += "\\t"; continue; }
            o += c;
        }
        return o;
    }
    std::vector<std::pair<std::string, std::string>> items_;
};

inline void require(bool ok, const std::string& what) {
    if (!ok) throw std::runtime_error(what);
}

}  // namespace dupme
