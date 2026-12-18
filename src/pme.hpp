// pme.hpp: thread-safe smooth PME (OpenMM conventions) for TE1 DU-PME.
#pragma once

#include <array>
#include <complex>
#include <vector>

#include "common.hpp"

namespace dupme {

void bspline_weights(double fraction, int order, double* w);
std::vector<double> bspline_moduli(int points, int order);

struct Stencil {
    int base[3];
    double w[3][kMaxOrder];
};

struct MeshCharge {
    Stencil s;
    double q;
};

/// Immutable, thread-safe SPME mesh metadata (influence function + real-space Green's kernel).
/// Can be safely shared across concurrent B-REX titration replica threads via shared_ptr<const Mesh>.
class Mesh {
public:
    Mesh(Vec3 box, std::array<int, 3> points, double alpha, int order);

    int order() const { return order_; }
    const std::array<int, 3>& points() const { return K_; }
    size_t size() const { return size_; }
    size_t half_size() const { return half_size_; }
    Vec3 box() const { return box_; }
    double alpha() const { return alpha_; }
    const std::vector<double>& kernel() const { return kernel_; }

    Stencil stencil(Vec3 x) const;
    void deposit(const Stencil& s, double q, std::vector<double>& Q) const;
    std::vector<double> spread(const std::vector<Vec3>& pos, const std::vector<double>& q) const;

    double energy(const std::vector<double>& Q) const;
    double energy(const std::vector<double>& Q, std::vector<std::complex<double>>& spec_buf) const;
    void potential(const std::vector<double>& Q, std::vector<double>& phi) const;
    void potential(const std::vector<double>& Q, std::vector<double>& phi,
                   std::vector<std::complex<double>>& spec_buf) const;

    double charge_unit(const Stencil& s, const std::vector<double>& phi) const;
    double pair_unit(const Stencil& a, const Stencil& b) const;
    double pair_unit_direct(const Stencil& a, const Stencil& b) const;

private:
    void forward_into(const std::vector<double>& Q, std::vector<std::complex<double>>& spec_buf) const;
    double spectral_sum_from(const std::vector<std::complex<double>>& spec_buf) const;

    Vec3 box_;
    std::array<int, 3> K_;
    double alpha_;
    int order_;
    size_t size_, half_size_;
    int kzh_;
    std::vector<double> influence_half_;
    std::vector<double> kernel_;
};

}  // namespace dupme
