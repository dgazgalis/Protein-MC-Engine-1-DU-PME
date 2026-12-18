// pme.cpp: thread-safe PME mesh, ToeplitzSubBox (Claim A1), and PatchToeplitz (Claim A4).
#include "pme.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>

#include "pocketfft_hdronly.h"

namespace dupme {

void bspline_weights(double f, int order, double* w) {
    for (int i = 0; i < order; ++i) w[i] = 0.0;
    w[1] = f;
    w[0] = 1.0 - f;
    for (int k = 3; k <= order; ++k) {
        const double div = 1.0 / (k - 1);
        w[k - 1] = div * f * w[k - 2];
        for (int l = 1; l < k - 1; ++l)
            w[k - l - 1] = div * ((f + l) * w[k - l - 2] + (k - l - f) * w[k - l - 1]);
        w[0] = div * (1.0 - f) * w[0];
    }
}

std::vector<double> bspline_moduli(int points, int order) {
    double w[kMaxOrder];
    bspline_weights(0.0, order, w);
    std::vector<double> b(points), out(points);
    for (int j = 0; j < points; ++j) {
        double c = 0, s = 0;
        for (int k = 1; k <= order; ++k) {
            const double arg = 2.0 * kPi * j * k / points;
            c += w[k - 1] * std::cos(arg);
            s += w[k - 1] * std::sin(arg);
        }
        b[j] = c * c + s * s;
    }
    for (int i = 0; i < points; ++i)
        out[i] = b[i] < 1.0e-7 ? 0.5 * (b[(i - 1 + points) % points] + b[(i + 1) % points]) : b[i];
    return out;
}

int next_smooth_5(int n) {
    if (n <= 2) return 2;
    auto is_smooth = [](int v) {
        while (v % 2 == 0) v /= 2;
        while (v % 3 == 0) v /= 3;
        while (v % 5 == 0) v /= 5;
        return v == 1;
    };
    while (!is_smooth(n)) ++n;
    return n;
}

Mesh::Mesh(Vec3 box, std::array<int, 3> points, double alpha, int order)
    : box_(box), K_(points), alpha_(alpha), order_(order) {
    require(order >= 3 && order <= kMaxOrder, "B-spline order must be in 3..8");
    for (int k : K_) require(k >= order, "mesh dimension must be >= order");
    size_ = static_cast<size_t>(K_[0]) * K_[1] * K_[2];
    kzh_ = K_[2] / 2 + 1;
    half_size_ = static_cast<size_t>(K_[0]) * K_[1] * kzh_;
    const double volume = box_.x * box_.y * box_.z;

    std::vector<double> mod[3], m2[3];
    for (int a = 0; a < 3; ++a) {
        mod[a] = bspline_moduli(K_[a], order_);
        m2[a].resize(K_[a]);
        for (int i = 0; i < K_[a]; ++i) {
            const int m = i < (K_[a] + 1) / 2 ? i : i - K_[a];
            const double h = m / box_[a];
            m2[a][i] = h * h;
        }
    }
    influence_half_.resize(half_size_);
    for (int ix = 0; ix < K_[0]; ++ix)
        for (int iy = 0; iy < K_[1]; ++iy)
            for (int iz = 0; iz < kzh_; ++iz) {
                const double h2 = m2[0][ix] + m2[1][iy] + m2[2][iz];
                const double moduli = mod[0][ix] * mod[1][iy] * mod[2][iz];
                double v = kCoulomb * std::exp(-kPi * kPi * h2 / (alpha_ * alpha_)) / (kPi * volume * h2 * moduli);
                if (ix == 0 && iy == 0 && iz == 0) v = 0.0;
                influence_half_[(static_cast<size_t>(ix) * K_[1] + iy) * kzh_ + iz] = v;
            }
    std::vector<std::complex<double>> spec(half_size_);
    for (size_t i = 0; i < half_size_; ++i) spec[i] = influence_half_[i];
    kernel_.resize(size_);
    const pocketfft::shape_t shape{size_t(K_[0]), size_t(K_[1]), size_t(K_[2])};
    const pocketfft::stride_t sr{ptrdiff_t(sizeof(double)) * K_[1] * K_[2], ptrdiff_t(sizeof(double)) * K_[2],
                                 ptrdiff_t(sizeof(double))};
    const pocketfft::stride_t sc{ptrdiff_t(sizeof(std::complex<double>)) * K_[1] * kzh_,
                                 ptrdiff_t(sizeof(std::complex<double>)) * kzh_,
                                 ptrdiff_t(sizeof(std::complex<double>))};
    pocketfft::c2r(shape, sc, sr, {0, 1, 2}, false, spec.data(), kernel_.data(), 1.0);
}

Stencil Mesh::stencil(Vec3 x) const {
    Stencil s;
    for (int a = 0; a < 3; ++a) {
        double t = x[a] / box_[a];
        t = t - std::floor(t);
        const double u = t * K_[a];
        int base = static_cast<int>(u);
        const double frac = u - base;
        bspline_weights(frac, order_, s.w[a]);
        s.base[a] = base % K_[a];
    }
    return s;
}

void Mesh::deposit(const Stencil& s, double q, std::vector<double>& Q) const {
    const int p = order_;
    int ix[kMaxOrder], iy[kMaxOrder], iz[kMaxOrder];
    for (int i = 0; i < p; ++i) {
        ix[i] = (s.base[0] + i) % K_[0];
        iy[i] = (s.base[1] + i) % K_[1];
        iz[i] = (s.base[2] + i) % K_[2];
    }
    for (int i = 0; i < p; ++i) {
        const double wx = q * s.w[0][i];
        for (int j = 0; j < p; ++j) {
            const double wxy = wx * s.w[1][j];
            double* row = &Q[(static_cast<size_t>(ix[i]) * K_[1] + iy[j]) * K_[2]];
            for (int k = 0; k < p; ++k) row[iz[k]] += wxy * s.w[2][k];
        }
    }
}

std::vector<double> Mesh::spread(const std::vector<Vec3>& pos, const std::vector<double>& q) const {
    std::vector<double> Q(size_, 0.0);
    for (size_t i = 0; i < pos.size(); ++i)
        if (q[i] != 0.0) deposit(stencil(pos[i]), q[i], Q);
    return Q;
}

void Mesh::forward_into(const std::vector<double>& Q, std::vector<std::complex<double>>& spec_buf) const {
    spec_buf.resize(half_size_);
    const pocketfft::shape_t shape{size_t(K_[0]), size_t(K_[1]), size_t(K_[2])};
    const pocketfft::stride_t sr{ptrdiff_t(sizeof(double)) * K_[1] * K_[2], ptrdiff_t(sizeof(double)) * K_[2],
                                 ptrdiff_t(sizeof(double))};
    const pocketfft::stride_t sc{ptrdiff_t(sizeof(std::complex<double>)) * K_[1] * kzh_,
                                 ptrdiff_t(sizeof(std::complex<double>)) * kzh_,
                                 ptrdiff_t(sizeof(std::complex<double>))};
    pocketfft::r2c(shape, sr, sc, {0, 1, 2}, true, Q.data(), spec_buf.data(), 1.0);
}

double Mesh::spectral_sum_from(const std::vector<std::complex<double>>& spec_buf) const {
    const bool even = (K_[2] % 2) == 0;
    double total = 0;
    for (size_t row = 0; row < size_t(K_[0]) * K_[1]; ++row) {
        const std::complex<double>* f = &spec_buf[row * kzh_];
        const double* I = &influence_half_[row * kzh_];
        double s = 0;
        for (int iz = 0; iz < kzh_; ++iz) {
            const double weight = (iz == 0 || (even && iz == kzh_ - 1)) ? 1.0 : 2.0;
            s += weight * I[iz] * std::norm(f[iz]);
        }
        total += s;
    }
    return 0.5 * total;
}

double Mesh::energy(const std::vector<double>& Q, std::vector<std::complex<double>>& spec_buf) const {
    forward_into(Q, spec_buf);
    return spectral_sum_from(spec_buf);
}

double Mesh::energy(const std::vector<double>& Q) const {
    std::vector<std::complex<double>> spec_buf;
    return energy(Q, spec_buf);
}

void Mesh::potential(const std::vector<double>& Q, std::vector<double>& phi,
                     std::vector<std::complex<double>>& spec_buf) const {
    forward_into(Q, spec_buf);
    for (size_t i = 0; i < half_size_; ++i) spec_buf[i] *= influence_half_[i];
    phi.resize(size_);
    const pocketfft::shape_t shape{size_t(K_[0]), size_t(K_[1]), size_t(K_[2])};
    const pocketfft::stride_t sr{ptrdiff_t(sizeof(double)) * K_[1] * K_[2], ptrdiff_t(sizeof(double)) * K_[2],
                                 ptrdiff_t(sizeof(double))};
    const pocketfft::stride_t sc{ptrdiff_t(sizeof(std::complex<double>)) * K_[1] * kzh_,
                                 ptrdiff_t(sizeof(std::complex<double>)) * kzh_,
                                 ptrdiff_t(sizeof(std::complex<double>))};
    pocketfft::c2r(shape, sc, sr, {0, 1, 2}, false, spec_buf.data(), phi.data(), 1.0);
}

void Mesh::potential(const std::vector<double>& Q, std::vector<double>& phi) const {
    std::vector<std::complex<double>> spec_buf;
    potential(Q, phi, spec_buf);
}

namespace {

template <int P>
double charge_unit_t(const Stencil& s, const double* phi, const std::array<int, 3>& K) {
    size_t ix[P], iy[P];
    int iz[P];
    for (int i = 0; i < P; ++i) {
        ix[i] = static_cast<size_t>((s.base[0] + i) % K[0]) * K[1] * K[2];
        iy[i] = static_cast<size_t>((s.base[1] + i) % K[1]) * K[2];
        iz[i] = (s.base[2] + i) % K[2];
    }
    const bool contiguous = s.base[2] + P <= K[2];
    double total = 0;
    for (int i = 0; i < P; ++i) {
        double sx = 0;
        for (int j = 0; j < P; ++j) {
            const double* row = phi + ix[i] + iy[j];
            double sy = 0;
            if (contiguous) {
                const double* r = row + s.base[2];
                for (int k = 0; k < P; ++k) sy += s.w[2][k] * r[k];
            } else {
                for (int k = 0; k < P; ++k) sy += s.w[2][k] * row[iz[k]];
            }
            sx += s.w[1][j] * sy;
        }
        total += s.w[0][i] * sx;
    }
    return total;
}

template <int P>
double charge_unit_local_t(const Stencil& s, const double* phi, const std::array<int, 3>& K,
                           const std::array<int, 3>& L, const std::array<int, 3>& n0,
                           const std::array<bool, 3>& full) {
    int lb[3];
    for (int a = 0; a < 3; ++a) {
        if (full[a]) {
            lb[a] = s.base[a];
        } else {
            int d = s.base[a] - n0[a];
            if (d < 0) d += K[a];
            require(d >= 0 && d + P <= L[a], "ToeplitzSubBox::charge_unit: stencil outside active sub-box");
            lb[a] = d;
        }
    }
    size_t ix[P], iy[P];
    int iz[P];
    const size_t stride_x = static_cast<size_t>(L[1]) * L[2];
    const size_t stride_y = static_cast<size_t>(L[2]);
    if (full[0]) {
        for (int i = 0; i < P; ++i) ix[i] = static_cast<size_t>((lb[0] + i) % L[0]) * stride_x;
    } else {
        for (int i = 0; i < P; ++i) ix[i] = static_cast<size_t>(lb[0] + i) * stride_x;
    }
    if (full[1]) {
        for (int i = 0; i < P; ++i) iy[i] = static_cast<size_t>((lb[1] + i) % L[1]) * stride_y;
    } else {
        for (int i = 0; i < P; ++i) iy[i] = static_cast<size_t>(lb[1] + i) * stride_y;
    }
    const bool contiguous = (!full[2]) || (lb[2] + P <= L[2]);
    if (!contiguous) {
        for (int i = 0; i < P; ++i) iz[i] = (lb[2] + i) % L[2];
    }
    double total = 0;
    for (int i = 0; i < P; ++i) {
        double sx = 0;
        for (int j = 0; j < P; ++j) {
            const double* row = phi + ix[i] + iy[j];
            double sy = 0;
            if (contiguous) {
                const double* r = row + lb[2];
                for (int k = 0; k < P; ++k) sy += s.w[2][k] * r[k];
            } else {
                for (int k = 0; k < P; ++k) sy += s.w[2][k] * row[iz[k]];
            }
            sx += s.w[1][j] * sy;
        }
        total += s.w[0][i] * sx;
    }
    return total;
}

template <int P>
double pair_unit_t(const Stencil& a, const Stencil& b, const double* G, const std::array<int, 3>& K) {
    constexpr int L = 2 * P - 1;
    double C[3][L];
    size_t off[3][L];
    const size_t stride[3] = {size_t(K[1]) * K[2], size_t(K[2]), 1};
    int z0 = 0;
    for (int ax = 0; ax < 3; ++ax) {
        for (int d = 0; d < L; ++d) C[ax][d] = 0.0;
        for (int s = 0; s < P; ++s)
            for (int t = 0; t < P; ++t) C[ax][s - t + P - 1] += a.w[ax][s] * b.w[ax][t];
        int first = (a.base[ax] - b.base[ax] - (P - 1)) % K[ax];
        if (first < 0) first += K[ax];
        if (ax == 2) z0 = first;
        for (int d = 0; d < L; ++d) {
            int o = first + d;
            if (o >= K[ax]) o -= K[ax];
            off[ax][d] = static_cast<size_t>(o) * stride[ax];
        }
    }
    const bool contiguous = z0 + L <= K[2];
    double total = 0;
    for (int i = 0; i < L; ++i) {
        double sx = 0;
        for (int j = 0; j < L; ++j) {
            const double* row = G + off[0][i] + off[1][j];
            double sy = 0;
            if (contiguous) {
                const double* r = row + z0;
                for (int k = 0; k < L; ++k) sy += C[2][k] * r[k];
            } else {
                for (int k = 0; k < L; ++k) sy += C[2][k] * row[off[2][k]];
            }
            sx += C[1][j] * sy;
        }
        total += C[0][i] * sx;
    }
    return total;
}

/// Build the real half-spectrum of the even Toeplitz kernel G_sub on shape P, scaled by 1/(Px*Py*Pz).
double build_toeplitz_kernel_hat(const Mesh& mesh, const std::array<int, 3>& L, const std::array<int, 3>& P,
                                 const std::array<bool, 3>& full, std::vector<double>& G_hat) {
    const auto K = mesh.points();
    const auto& G_full = mesh.kernel();
    const size_t P_size = static_cast<size_t>(P[0]) * P[1] * P[2];
    const int pzh = P[2] / 2 + 1;
    const size_t half_size = static_cast<size_t>(P[0]) * P[1] * pzh;

    std::vector<int> map_g[3];
    for (int a = 0; a < 3; ++a) {
        map_g[a].assign(P[a], -1);
        for (int d = 0; d < P[a]; ++d) {
            if (full[a]) {
                map_g[a][d] = d;
            } else if (d < L[a]) {
                map_g[a][d] = d;
            } else if (d > P[a] - L[a]) {
                map_g[a][d] = K[a] + (d - P[a]);
            }
        }
    }

    std::vector<double> G_sub(P_size, 0.0);
    for (int dx = 0; dx < P[0]; ++dx) {
        const int gx = map_g[0][dx];
        if (gx < 0) continue;
        for (int dy = 0; dy < P[1]; ++dy) {
            const int gy = map_g[1][dy];
            if (gy < 0) continue;
            const double* src_row = &G_full[(static_cast<size_t>(gx) * K[1] + gy) * K[2]];
            double* dst_row = &G_sub[(static_cast<size_t>(dx) * P[1] + dy) * P[2]];
            for (int dz = 0; dz < P[2]; ++dz) {
                const int gz = map_g[2][dz];
                if (gz >= 0) dst_row[dz] = src_row[gz];
            }
        }
    }

    std::vector<std::complex<double>> spec(half_size);
    const pocketfft::shape_t shape{size_t(P[0]), size_t(P[1]), size_t(P[2])};
    const pocketfft::stride_t sr{ptrdiff_t(sizeof(double)) * P[1] * P[2], ptrdiff_t(sizeof(double)) * P[2],
                                 ptrdiff_t(sizeof(double))};
    const pocketfft::stride_t sc{ptrdiff_t(sizeof(std::complex<double>)) * P[1] * pzh,
                                 ptrdiff_t(sizeof(std::complex<double>)) * pzh,
                                 ptrdiff_t(sizeof(std::complex<double>))};
    const double invP = 1.0 / static_cast<double>(P_size);
    pocketfft::r2c(shape, sr, sc, {0, 1, 2}, true, G_sub.data(), spec.data(), invP);

    G_hat.resize(half_size);
    double max_imag = 0.0, max_real = 0.0;
    for (size_t i = 0; i < half_size; ++i) {
        G_hat[i] = spec[i].real();
        max_imag = std::max(max_imag, std::fabs(spec[i].imag()));
        max_real = std::max(max_real, std::fabs(spec[i].real()));
    }
    return max_real > 0.0 ? max_imag / max_real : max_imag;
}

void spread_into_patch(const std::vector<MeshCharge>& T, int order, const std::array<int, 3>& K,
                       const std::array<int, 3>& n0, const std::array<bool, 3>& full,
                       const std::array<int, 3>& P, std::vector<double>& buf) {
    const size_t P_size = static_cast<size_t>(P[0]) * P[1] * P[2];
    buf.assign(P_size, 0.0);
    int ix[kMaxOrder], iy[kMaxOrder], iz[kMaxOrder];
    for (const auto& c : T) {
        for (int a = 0; a < 3; ++a) {
            int* dst = (a == 0) ? ix : (a == 1 ? iy : iz);
            if (full[a]) {
                for (int i = 0; i < order; ++i) dst[i] = (c.s.base[a] + i) % K[a];
            } else {
                int lb = c.s.base[a] - n0[a];
                if (lb < 0) lb += K[a];
                for (int i = 0; i < order; ++i) dst[i] = lb + i;
            }
        }
        for (int i = 0; i < order; ++i) {
            const double wx = c.q * c.s.w[0][i];
            for (int j = 0; j < order; ++j) {
                const double wxy = wx * c.s.w[1][j];
                double* row = &buf[(static_cast<size_t>(ix[i]) * P[1] + iy[j]) * P[2]];
                for (int k = 0; k < order; ++k) row[iz[k]] += wxy * c.s.w[2][k];
            }
        }
    }
}

}  // namespace

double Mesh::charge_unit(const Stencil& s, const std::vector<double>& phi) const {
    switch (order_) {
        case 3: return charge_unit_t<3>(s, phi.data(), K_);
        case 4: return charge_unit_t<4>(s, phi.data(), K_);
        case 5: return charge_unit_t<5>(s, phi.data(), K_);
        case 6: return charge_unit_t<6>(s, phi.data(), K_);
        case 7: return charge_unit_t<7>(s, phi.data(), K_);
        default: return charge_unit_t<8>(s, phi.data(), K_);
    }
}

double Mesh::pair_unit(const Stencil& a, const Stencil& b) const {
    switch (order_) {
        case 3: return pair_unit_t<3>(a, b, kernel_.data(), K_);
        case 4: return pair_unit_t<4>(a, b, kernel_.data(), K_);
        case 5: return pair_unit_t<5>(a, b, kernel_.data(), K_);
        case 6: return pair_unit_t<6>(a, b, kernel_.data(), K_);
        case 7: return pair_unit_t<7>(a, b, kernel_.data(), K_);
        default: return pair_unit_t<8>(a, b, kernel_.data(), K_);
    }
}

double Mesh::pair_unit_direct(const Stencil& a, const Stencil& b) const {
    const int p = order_;
    double total = 0;
    for (int i = 0; i < p; ++i)
        for (int j = 0; j < p; ++j)
            for (int k = 0; k < p; ++k) {
                const double wa = a.w[0][i] * a.w[1][j] * a.w[2][k];
                const int na[3] = {a.base[0] + i, a.base[1] + j, a.base[2] + k};
                for (int l = 0; l < p; ++l)
                    for (int m = 0; m < p; ++m)
                        for (int n = 0; n < p; ++n) {
                            const int nb[3] = {b.base[0] + l, b.base[1] + m, b.base[2] + n};
                            int o[3];
                            for (int ax = 0; ax < 3; ++ax) o[ax] = ((na[ax] - nb[ax]) % K_[ax] + K_[ax]) % K_[ax];
                            total += wa * b.w[0][l] * b.w[1][m] * b.w[2][n] *
                                     kernel_[(static_cast<size_t>(o[0]) * K_[1] + o[1]) * K_[2] + o[2]];
                        }
            }
    return total;
}

// ------------------------------------------------------------------ ToeplitzSubBox
ToeplitzSubBox::ToeplitzSubBox(const Mesh& mesh, std::array<int, 3> L_req)
    : mesh_(mesh), K_(mesh.points()), order_(mesh.order()) {
    for (int a = 0; a < 3; ++a) {
        require(L_req[a] >= order_, "ToeplitzSubBox: L must be >= B-spline order");
        if (L_req[a] >= K_[a]) {
            full_axis_[a] = true;
            L_[a] = K_[a];
            P_[a] = K_[a];
        } else {
            const int pc = next_smooth_5(2 * L_req[a] - 1);
            if (pc >= K_[a]) {
                full_axis_[a] = true;
                L_[a] = K_[a];
                P_[a] = K_[a];
            } else {
                full_axis_[a] = false;
                L_[a] = L_req[a];
                P_[a] = pc;
            }
        }
    }
    L_size_ = static_cast<size_t>(L_[0]) * L_[1] * L_[2];
    P_size_ = static_cast<size_t>(P_[0]) * P_[1] * P_[2];
    pzh_ = P_[2] / 2 + 1;
    P_half_size_ = static_cast<size_t>(P_[0]) * P_[1] * pzh_;

    max_imag_res_ = build_toeplitz_kernel_hat(mesh_, L_, P_, full_axis_, G_sub_hat_);
    require(max_imag_res_ < 1e-10, "ToeplitzSubBox: non-symmetric Toeplitz kernel spectrum");

    phi_init_.assign(L_size_, 0.0);
    phi_active_.assign(L_size_, 0.0);
    dQ_active_.assign(L_size_, 0.0);
    pad_buf_.assign(P_size_, 0.0);
    spec_buf_.resize(P_half_size_);
}

void ToeplitzSubBox::bind_origin(std::array<int, 3> n0, const std::vector<double>& phi_full) {
    require(phi_full.size() == mesh_.size(), "ToeplitzSubBox::bind_origin: phi_full size mismatch");
    for (int a = 0; a < 3; ++a) {
        n0_[a] = full_axis_[a] ? 0 : (((n0[a] % K_[a]) + K_[a]) % K_[a]);
    }
    if (is_full_box()) {
        std::memcpy(phi_init_.data(), phi_full.data(), L_size_ * sizeof(double));
        std::memcpy(phi_active_.data(), phi_full.data(), L_size_ * sizeof(double));
    } else {
        for (int ix = 0; ix < L_[0]; ++ix) {
            const int gx = (n0_[0] + ix) % K_[0];
            for (int iy = 0; iy < L_[1]; ++iy) {
                const int gy = (n0_[1] + iy) % K_[1];
                const double* src_row = &phi_full[(static_cast<size_t>(gx) * K_[1] + gy) * K_[2]];
                double* dst_row = &phi_init_[(static_cast<size_t>(ix) * L_[1] + iy) * L_[2]];
                if (n0_[2] + L_[2] <= K_[2]) {
                    std::memcpy(dst_row, src_row + n0_[2], static_cast<size_t>(L_[2]) * sizeof(double));
                } else {
                    const int first = K_[2] - n0_[2];
                    std::memcpy(dst_row, src_row + n0_[2], static_cast<size_t>(first) * sizeof(double));
                    std::memcpy(dst_row + first, src_row, static_cast<size_t>(L_[2] - first) * sizeof(double));
                }
            }
        }
        std::memcpy(phi_active_.data(), phi_init_.data(), L_size_ * sizeof(double));
    }
    std::fill(dQ_active_.begin(), dQ_active_.end(), 0.0);
    dirty_ = false;
}

bool ToeplitzSubBox::contains(const Stencil& s) const {
    for (int a = 0; a < 3; ++a) {
        if (full_axis_[a]) continue;
        int lb = s.base[a] - n0_[a];
        if (lb < 0) lb += K_[a];
        if (lb < 0 || lb + order_ > L_[a]) return false;
    }
    return true;
}

void ToeplitzSubBox::deposit_local(const Stencil& s, double q) {
    const int p = order_;
    int ix[kMaxOrder], iy[kMaxOrder], iz[kMaxOrder];
    for (int a = 0; a < 3; ++a) {
        int* dst = (a == 0) ? ix : (a == 1 ? iy : iz);
        if (full_axis_[a]) {
            for (int i = 0; i < p; ++i) dst[i] = (s.base[a] + i) % L_[a];
        } else {
            int lb = s.base[a] - n0_[a];
            if (lb < 0) lb += K_[a];
            require(lb >= 0 && lb + p <= L_[a], "ToeplitzSubBox::deposit_local: stencil outside active sub-box");
            for (int i = 0; i < p; ++i) dst[i] = lb + i;
        }
    }
    for (int i = 0; i < p; ++i) {
        const double wx = q * s.w[0][i];
        for (int j = 0; j < p; ++j) {
            const double wxy = wx * s.w[1][j];
            double* row = &dQ_active_[(static_cast<size_t>(ix[i]) * L_[1] + iy[j]) * L_[2]];
            for (int k = 0; k < p; ++k) row[iz[k]] += wxy * s.w[2][k];
        }
    }
    dirty_ = true;
}

void ToeplitzSubBox::refresh() {
    if (!dirty_) return;
    const pocketfft::shape_t shape{size_t(P_[0]), size_t(P_[1]), size_t(P_[2])};
    const pocketfft::stride_t sr{ptrdiff_t(sizeof(double)) * P_[1] * P_[2], ptrdiff_t(sizeof(double)) * P_[2],
                                 ptrdiff_t(sizeof(double))};
    const pocketfft::stride_t sc{ptrdiff_t(sizeof(std::complex<double>)) * P_[1] * pzh_,
                                 ptrdiff_t(sizeof(std::complex<double>)) * pzh_,
                                 ptrdiff_t(sizeof(std::complex<double>))};

    if (is_full_box()) {
        pocketfft::r2c(shape, sr, sc, {0, 1, 2}, true, dQ_active_.data(), spec_buf_.data(), 1.0);
        for (size_t i = 0; i < P_half_size_; ++i) spec_buf_[i] *= G_sub_hat_[i];
        pocketfft::c2r(shape, sc, sr, {0, 1, 2}, false, spec_buf_.data(), pad_buf_.data(), 1.0);
        for (size_t i = 0; i < L_size_; ++i) phi_active_[i] = phi_init_[i] + pad_buf_[i];
    } else {
        std::fill(pad_buf_.begin(), pad_buf_.end(), 0.0);
        for (int ix = 0; ix < L_[0]; ++ix) {
            for (int iy = 0; iy < L_[1]; ++iy) {
                const double* src = &dQ_active_[(static_cast<size_t>(ix) * L_[1] + iy) * L_[2]];
                double* dst = &pad_buf_[(static_cast<size_t>(ix) * P_[1] + iy) * P_[2]];
                std::memcpy(dst, src, static_cast<size_t>(L_[2]) * sizeof(double));
            }
        }
        pocketfft::r2c(shape, sr, sc, {0, 1, 2}, true, pad_buf_.data(), spec_buf_.data(), 1.0);
        for (size_t i = 0; i < P_half_size_; ++i) spec_buf_[i] *= G_sub_hat_[i];
        pocketfft::c2r(shape, sc, sr, {0, 1, 2}, false, spec_buf_.data(), pad_buf_.data(), 1.0);
        for (int ix = 0; ix < L_[0]; ++ix) {
            for (int iy = 0; iy < L_[1]; ++iy) {
                const double* dphi = &pad_buf_[(static_cast<size_t>(ix) * P_[1] + iy) * P_[2]];
                const double* pinit = &phi_init_[(static_cast<size_t>(ix) * L_[1] + iy) * L_[2]];
                double* pact = &phi_active_[(static_cast<size_t>(ix) * L_[1] + iy) * L_[2]];
                for (int iz = 0; iz < L_[2]; ++iz) pact[iz] = pinit[iz] + dphi[iz];
            }
        }
    }
}

double ToeplitzSubBox::charge_unit(const Stencil& s) const {
    switch (order_) {
        case 3: return charge_unit_local_t<3>(s, phi_active_.data(), K_, L_, n0_, full_axis_);
        case 4: return charge_unit_local_t<4>(s, phi_active_.data(), K_, L_, n0_, full_axis_);
        case 5: return charge_unit_local_t<5>(s, phi_active_.data(), K_, L_, n0_, full_axis_);
        case 6: return charge_unit_local_t<6>(s, phi_active_.data(), K_, L_, n0_, full_axis_);
        case 7: return charge_unit_local_t<7>(s, phi_active_.data(), K_, L_, n0_, full_axis_);
        default: return charge_unit_local_t<8>(s, phi_active_.data(), K_, L_, n0_, full_axis_);
    }
}

void ToeplitzSubBox::flush_to_full(std::vector<double>& Q_full) {
    if (!dirty_) return;
    require(Q_full.size() == mesh_.size(), "ToeplitzSubBox::flush_to_full: Q_full size mismatch");
    if (is_full_box()) {
        for (size_t i = 0; i < L_size_; ++i) Q_full[i] += dQ_active_[i];
    } else {
        for (int ix = 0; ix < L_[0]; ++ix) {
            const int gx = (n0_[0] + ix) % K_[0];
            for (int iy = 0; iy < L_[1]; ++iy) {
                const int gy = (n0_[1] + iy) % K_[1];
                const double* src = &dQ_active_[(static_cast<size_t>(ix) * L_[1] + iy) * L_[2]];
                double* dst_row = &Q_full[(static_cast<size_t>(gx) * K_[1] + gy) * K_[2]];
                if (n0_[2] + L_[2] <= K_[2]) {
                    double* dst = dst_row + n0_[2];
                    for (int iz = 0; iz < L_[2]; ++iz) dst[iz] += src[iz];
                } else {
                    const int first = K_[2] - n0_[2];
                    for (int iz = 0; iz < first; ++iz) dst_row[n0_[2] + iz] += src[iz];
                    for (int iz = first; iz < L_[2]; ++iz) dst_row[iz - first] += src[iz];
                }
            }
        }
    }
    std::fill(dQ_active_.begin(), dQ_active_.end(), 0.0);
    dirty_ = false;
}

// ------------------------------------------------------------------ PatchToeplitz
PatchToeplitz::PatchToeplitz(const Mesh& mesh) : mesh_(mesh), K_(mesh.points()), order_(mesh.order()) {}

PatchToeplitz::BoxPatch PatchToeplitz::minimal_patch(const std::vector<MeshCharge>& T) const {
    BoxPatch bp;
    std::vector<int> bases;
    bases.reserve(T.size());
    for (int a = 0; a < 3; ++a) {
        bases.clear();
        for (const auto& c : T) bases.push_back(c.s.base[a]);
        std::sort(bases.begin(), bases.end());
        bases.erase(std::unique(bases.begin(), bases.end()), bases.end());
        if (bases.size() == 1) {
            bp.n0[a] = bases[0];
            bp.L[a] = std::min(K_[a], order_);
        } else {
            int max_gap = -1;
            size_t gap_idx = 0;
            for (size_t i = 0; i < bases.size(); ++i) {
                const int b0 = bases[i];
                const int b1 = bases[(i + 1) % bases.size()];
                const int gap = (i + 1 < bases.size()) ? (b1 - b0) : (b1 + K_[a] - b0);
                if (gap > max_gap) {
                    max_gap = gap;
                    gap_idx = i;
                }
            }
            const int start = bases[(gap_idx + 1) % bases.size()];
            const int end = bases[gap_idx];
            const int span_bases = ((end - start) % K_[a] + K_[a]) % K_[a];
            const int len = span_bases + order_;
            if (len >= K_[a]) {
                bp.n0[a] = 0;
                bp.L[a] = K_[a];
                bp.full[a] = true;
            } else {
                bp.n0[a] = start;
                bp.L[a] = len;
                bp.full[a] = false;
            }
        }
        if (bp.L[a] >= K_[a]) {
            bp.n0[a] = 0;
            bp.L[a] = K_[a];
            bp.full[a] = true;
        }
    }
    return bp;
}

const PatchToeplitz::OwnKernel& PatchToeplitz::get_own_kernel(const std::array<int, 3>& L,
                                                              const std::array<bool, 3>& full) {
    std::array<int, 3> key = L;
    std::array<int, 3> L_eff = L;
    std::array<int, 3> P;
    std::array<bool, 3> full_eff = full;
    for (int a = 0; a < 3; ++a) {
        if (full_eff[a] || L_eff[a] >= K_[a]) {
            full_eff[a] = true;
            L_eff[a] = K_[a];
            P[a] = K_[a];
        } else {
            const int pc = next_smooth_5(2 * L_eff[a] - 1);
            if (pc >= K_[a]) {
                full_eff[a] = true;
                L_eff[a] = K_[a];
                P[a] = K_[a];
            } else {
                P[a] = pc;
            }
        }
        key[a] = L_eff[a];
    }
    auto it = own_cache_.find(key);
    if (it != own_cache_.end()) return it->second;

    OwnKernel ok;
    ok.P = P;
    ok.full = full_eff;
    ok.pzh = P[2] / 2 + 1;
    ok.P_size = static_cast<size_t>(P[0]) * P[1] * P[2];
    ok.half_size = static_cast<size_t>(P[0]) * P[1] * ok.pzh;
    build_toeplitz_kernel_hat(mesh_, L_eff, P, full_eff, ok.G_hat);
    return own_cache_.emplace(key, std::move(ok)).first->second;
}

double PatchToeplitz::own_term(const std::vector<MeshCharge>& T) {
    if (T.empty()) return 0.0;
    const BoxPatch bp = minimal_patch(T);
    const OwnKernel& ok = get_own_kernel(bp.L, bp.full);
    std::array<int, 3> n0 = bp.n0;
    for (int a = 0; a < 3; ++a)
        if (ok.full[a]) n0[a] = 0;

    spread_into_patch(T, order_, K_, n0, ok.full, ok.P, buf_a_);
    spec_a_.resize(ok.half_size);

    const pocketfft::shape_t shape{size_t(ok.P[0]), size_t(ok.P[1]), size_t(ok.P[2])};
    const pocketfft::stride_t sr{ptrdiff_t(sizeof(double)) * ok.P[1] * ok.P[2], ptrdiff_t(sizeof(double)) * ok.P[2],
                                 ptrdiff_t(sizeof(double))};
    const pocketfft::stride_t sc{ptrdiff_t(sizeof(std::complex<double>)) * ok.P[1] * ok.pzh,
                                 ptrdiff_t(sizeof(std::complex<double>)) * ok.pzh,
                                 ptrdiff_t(sizeof(std::complex<double>))};
    pocketfft::r2c(shape, sr, sc, {0, 1, 2}, true, buf_a_.data(), spec_a_.data(), 1.0);

    const bool even = (ok.P[2] % 2) == 0;
    double total = 0.0;
    const size_t nrows = static_cast<size_t>(ok.P[0]) * ok.P[1];
    for (size_t row = 0; row < nrows; ++row) {
        const std::complex<double>* f = &spec_a_[row * ok.pzh];
        const double* g = &ok.G_hat[row * ok.pzh];
        double s = 0.0;
        for (int iz = 0; iz < ok.pzh; ++iz) {
            const double w = (iz == 0 || (even && iz == ok.pzh - 1)) ? 1.0 : 2.0;
            s += w * g[iz] * std::norm(f[iz]);
        }
        total += s;
    }
    return 0.5 * total;
}

double PatchToeplitz::cross_term(const std::vector<MeshCharge>& A, const std::vector<MeshCharge>& B) {
    if (A.empty() || B.empty()) return 0.0;
    const BoxPatch pa = minimal_patch(A);
    const BoxPatch pb = minimal_patch(B);

    std::array<int, 3> P, dn;
    std::array<bool, 3> full;
    std::array<int, 3> n0a = pa.n0, n0b = pb.n0;
    for (int a = 0; a < 3; ++a) {
        const int need = pa.L[a] + pb.L[a] - 1;
        const int pc = next_smooth_5(need);
        if (pa.full[a] || pb.full[a] || pc >= K_[a]) {
            full[a] = true;
            P[a] = K_[a];
            n0a[a] = 0;
            n0b[a] = 0;
            dn[a] = 0;
        } else {
            full[a] = false;
            P[a] = pc;
            dn[a] = ((n0a[a] - n0b[a]) % K_[a] + K_[a]) % K_[a];
        }
    }

    const size_t P_size = static_cast<size_t>(P[0]) * P[1] * P[2];
    const int pzh = P[2] / 2 + 1;
    const size_t half_size = static_cast<size_t>(P[0]) * P[1] * pzh;

    spread_into_patch(A, order_, K_, n0a, full, P, buf_a_);
    spread_into_patch(B, order_, K_, n0b, full, P, buf_b_);

    std::vector<int> map_g[3];
    for (int a = 0; a < 3; ++a) {
        map_g[a].assign(P[a], -1);
        for (int d = 0; d < P[a]; ++d) {
            if (full[a]) {
                map_g[a][d] = d;
            } else if (d < pa.L[a]) {
                map_g[a][d] = (dn[a] + d) % K_[a];
            } else if (d > P[a] - pb.L[a]) {
                const int s = d - P[a];
                map_g[a][d] = ((dn[a] + s) % K_[a] + K_[a]) % K_[a];
            }
        }
    }

    const auto& G_full = mesh_.kernel();
    buf_g_.assign(P_size, 0.0);
    for (int dx = 0; dx < P[0]; ++dx) {
        const int gx = map_g[0][dx];
        if (gx < 0) continue;
        for (int dy = 0; dy < P[1]; ++dy) {
            const int gy = map_g[1][dy];
            if (gy < 0) continue;
            const double* src_row = &G_full[(static_cast<size_t>(gx) * K_[1] + gy) * K_[2]];
            double* dst_row = &buf_g_[(static_cast<size_t>(dx) * P[1] + dy) * P[2]];
            for (int dz = 0; dz < P[2]; ++dz) {
                const int gz = map_g[2][dz];
                if (gz >= 0) dst_row[dz] = src_row[gz];
            }
        }
    }

    spec_a_.resize(half_size);
    spec_b_.resize(half_size);
    spec_g_.resize(half_size);
    const pocketfft::shape_t shape{size_t(P[0]), size_t(P[1]), size_t(P[2])};
    const pocketfft::stride_t sr{ptrdiff_t(sizeof(double)) * P[1] * P[2], ptrdiff_t(sizeof(double)) * P[2],
                                 ptrdiff_t(sizeof(double))};
    const pocketfft::stride_t sc{ptrdiff_t(sizeof(std::complex<double>)) * P[1] * pzh,
                                 ptrdiff_t(sizeof(std::complex<double>)) * pzh,
                                 ptrdiff_t(sizeof(std::complex<double>))};
    const double invP = 1.0 / static_cast<double>(P_size);
    pocketfft::r2c(shape, sr, sc, {0, 1, 2}, true, buf_a_.data(), spec_a_.data(), 1.0);
    pocketfft::r2c(shape, sr, sc, {0, 1, 2}, true, buf_b_.data(), spec_b_.data(), 1.0);
    pocketfft::r2c(shape, sr, sc, {0, 1, 2}, true, buf_g_.data(), spec_g_.data(), invP);

    const bool even = (P[2] % 2) == 0;
    double total = 0.0;
    const size_t nrows = static_cast<size_t>(P[0]) * P[1];
    for (size_t row = 0; row < nrows; ++row) {
        const std::complex<double>* fa = &spec_a_[row * pzh];
        const std::complex<double>* fb = &spec_b_[row * pzh];
        const std::complex<double>* fg = &spec_g_[row * pzh];
        double s = 0.0;
        for (int iz = 0; iz < pzh; ++iz) {
            const double w = (iz == 0 || (even && iz == pzh - 1)) ? 1.0 : 2.0;
            const std::complex<double> prod = fg[iz] * fb[iz] * std::conj(fa[iz]);
            s += w * prod.real();
        }
        total += s;
    }
    return total;
}

double PatchToeplitz::cross_term_auto(const std::vector<MeshCharge>& A, const std::vector<MeshCharge>& B) {
    if (A.empty() || B.empty()) return 0.0;
    const size_t n_pairs = A.size() * B.size();
    const int L = 2 * order_ - 1;
    const double pair_work = static_cast<double>(n_pairs) * static_cast<double>(L * L * L);
    if (n_pairs >= 256) {
        const BoxPatch pa = minimal_patch(A);
        const BoxPatch pb = minimal_patch(B);
        size_t P_size = 1;
        for (int a = 0; a < 3; ++a) {
            const int pc = next_smooth_5(pa.L[a] + pb.L[a] - 1);
            const int p = (pa.full[a] || pb.full[a] || pc >= K_[a]) ? K_[a] : pc;
            P_size *= static_cast<size_t>(p);
        }
        // 3 r2c FFTs + kernel gather vs direct pair_unit loop: FFT wins decisively when pair_work >> P_size * log2(P_size)
        const double fft_work = 12.0 * static_cast<double>(P_size) * std::log2(std::max<double>(8.0, static_cast<double>(P_size)));
        if (fft_work < pair_work) return cross_term(A, B);
    }
    double held = 0.0;
    for (const auto& c : A) {
        double h = 0.0;
        for (const auto& p : B) h += p.q * mesh_.pair_unit(c.s, p.s);
        held += c.q * h;
    }
    return held;
}

}  // namespace dupme
