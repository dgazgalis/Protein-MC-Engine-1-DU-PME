// pme.cpp: thread-safe smooth PME mesh (OpenMM SPME conventions) for TE1 DU-PME.
#include "pme.hpp"

#include <cmath>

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

}  // namespace dupme
