// pme.hpp: thread-safe smooth PME (OpenMM conventions), Exact Zero-Padded Toeplitz Sub-Box
// Restriction (TE2 Claim A1), and Molecule-Scale Patch-Toeplitz Contractions (TE2 Claim A4).
#pragma once

#include <array>
#include <complex>
#include <map>
#include <vector>

#include "common.hpp"

namespace dupme {

void bspline_weights(double fraction, int order, double* w);
std::vector<double> bspline_moduli(int points, int order);

/// Smallest 5-smooth integer (factors in {2, 3, 5}) >= n (and >= 2).
int next_smooth_5(int n);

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

/// Exact (2L)^3 Zero-Padded Toeplitz FFT Restriction of the full periodic K^3 SPME Green's function.
/// Computes phi_active = phi_init|_Omega + G_sub *_P dQ_active to machine precision (~1e-14),
/// preserving all infinite periodic images of the full K^3 SPME lattice with O(P^3 log P) refresh cost.
class ToeplitzSubBox {
public:
    ToeplitzSubBox(const Mesh& mesh, std::array<int, 3> L_req);

    const std::array<int, 3>& L() const { return L_; }
    const std::array<int, 3>& P() const { return P_; }
    const std::array<int, 3>& n0() const { return n0_; }
    const std::array<bool, 3>& full_axis() const { return full_axis_; }
    bool is_reduced() const { return P_size_ < mesh_.size(); }
    bool is_full_box() const { return full_axis_[0] && full_axis_[1] && full_axis_[2]; }
    double max_kernel_imag_residual() const { return max_imag_res_; }

    /// Bind this sub-box to full-mesh origin n0 and snapshot phi_init from phi_full.
    void bind_origin(std::array<int, 3> n0, const std::vector<double>& phi_full);

    /// True if all order^3 nodes of stencil s lie inside [n0, n0 + L) mod K.
    bool contains(const Stencil& s) const;

    /// Deposit a charge stencil into dQ_active (bounds-checked against [0, L)).
    void deposit_local(const Stencil& s, double q);

    /// Exact sub-box refresh: phi_active = phi_init + (G_sub *_P dQ_active)|_Omega (zero secular drift).
    void refresh();

    /// Interpolate W . phi_active directly on the compact L^3 sub-grid.
    double charge_unit(const Stencil& s) const;

    /// Flush accumulated dQ_active into the full K^3 charge grid Q_full and zero dQ_active.
    void flush_to_full(std::vector<double>& Q_full);

    const std::vector<double>& phi_active() const { return phi_active_; }
    const std::vector<double>& dQ_active() const { return dQ_active_; }
    bool dirty() const { return dirty_; }

private:
    const Mesh& mesh_;
    std::array<int, 3> K_;
    std::array<int, 3> L_;
    std::array<int, 3> P_;
    std::array<int, 3> n0_{0, 0, 0};
    std::array<bool, 3> full_axis_{false, false, false};
    int order_;
    size_t L_size_ = 0, P_size_ = 0, P_half_size_ = 0;
    int pzh_ = 0;
    double max_imag_res_ = 0.0;
    bool dirty_ = false;

    std::vector<double> G_sub_hat_;   // purely real half-spectrum of even Toeplitz kernel, scaled by 1/|P|
    std::vector<double> phi_init_;    // frozen initial potential slice on L^3 (for zero-drift refresh)
    std::vector<double> phi_active_;  // live potential slice on L^3
    std::vector<double> dQ_active_;   // accumulated delta charge on L^3
    std::vector<double> pad_buf_;     // scratch P^3 real buffer for r2c/c2r
    std::vector<std::complex<double>> spec_buf_;  // scratch P_half complex buffer
};

/// Molecule-scale (2 L_mol)^3 Patch-Toeplitz exact contractions.
/// Replaces O(m^2 (2p-1)^3) charge-pair contractions with ONE cached-kernel r2c FFT + Parseval sum
/// for own_term (1/2 dQ . G . dQ) and shifted padded FFT for large cross_term (dQ_A . G . dQ_B).
class PatchToeplitz {
public:
    explicit PatchToeplitz(const Mesh& mesh);

    /// Exact 1/2 dQ_T . G . dQ_T via one zero-padded r2c FFT + cached real Toeplitz spectrum + Parseval sum.
    double own_term(const std::vector<MeshCharge>& T);

    /// Exact dQ_A . G . dQ_B via shifted minimal-patch zero-padded FFT + Parseval inner product.
    double cross_term(const std::vector<MeshCharge>& A, const std::vector<MeshCharge>& B);

    /// Exact dQ_A . G . dQ_B, automatically choosing Patch-Toeplitz FFT vs pairwise pair_unit by cost model.
    double cross_term_auto(const std::vector<MeshCharge>& A, const std::vector<MeshCharge>& B);

    size_t cached_shapes() const { return own_cache_.size(); }

private:
    struct BoxPatch {
        std::array<int, 3> n0{0, 0, 0};
        std::array<int, 3> L{0, 0, 0};
        std::array<bool, 3> full{false, false, false};
    };

    struct OwnKernel {
        std::array<int, 3> P{0, 0, 0};
        std::array<bool, 3> full{false, false, false};
        int pzh = 0;
        size_t P_size = 0, half_size = 0;
        std::vector<double> G_hat;
    };

    BoxPatch minimal_patch(const std::vector<MeshCharge>& T) const;
    const OwnKernel& get_own_kernel(const std::array<int, 3>& L, const std::array<bool, 3>& full);

    const Mesh& mesh_;
    std::array<int, 3> K_;
    int order_;
    std::map<std::array<int, 3>, OwnKernel> own_cache_;
    std::vector<double> buf_a_, buf_b_, buf_g_;
    std::vector<std::complex<double>> spec_a_, spec_b_, spec_g_;
};

}  // namespace dupme
