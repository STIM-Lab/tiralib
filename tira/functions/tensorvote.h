#pragma once

#include <tira/cuda/callable.h>

#ifdef __CUDACC__
    #include <tira/cuda/error.h>
#endif

#include "tensor.h"
#include <cmath>
#include <vector>
#include <boost/math/special_functions/beta.hpp>

#define TV_PI 3.14159265358979323846
#define TV_EPSILON 1e-12
#ifndef TV3_MAX_CONST_NB
#define TV3_MAX_CONST_NB 1536
#endif
#define TV3_SAMPLES_AUTO (~0u)      // 3D plate vote: use power + 2 samples (exact for whole-number powers)

namespace tira {

    // -------------------- Analytical Tensor Voting (ATV) - 2D --------------------

    /**
     * Calculate the distance attentuation for the tensor vote, which is just a Gaussian
     * function based on the distance between the voter and receiver.
     *
     * @tparam Type data type for the calculation
     * @param dist distance between the voter and receiver
     * @param sigma standard deviation for the decay
     * @return the magnitude of the decay function
     */
    template <typename Type>
    CUDA_CALLABLE static Type atv_attenuation(Type dist, Type sigma) {
        if (sigma == Type(0)) {
            return (dist > Type(TV_EPSILON)) ? Type(0) : Type(1);
        }
        return exp(-(dist * dist) / (sigma * sigma));
    }

    /**
     * Calculate the rotation matrix R for analytical tensor voting in 2D. The rotation matrix
     * is returned as a diagonal matrix in column-major format:
     * [ a  b ]
     * [ b  c ]
     *
     * @tparam Type data type for the calculation
     * @param dx is the x direction from the voter to the receiver
     * @param dy is the y direction from the voter to the receiver
     * @param out_a is the upper-left component of the rotation matrix
     * @param out_b is the upper-right component of the rotation matrix
     * @param out_c is the lower-right component of the rotation matrix
     */
    template <typename Type>
    CUDA_CALLABLE static void atv_rotation(Type dx, Type dy, Type& out_a, Type& out_b, Type& out_c) {
        out_a = 1 - 2 * dx * dx;
        out_b = -2 * dx * dy;
        out_c = 1 - 2 * dy * dy;
    }

    /**
     * Calculate the tensor produced by a normalized 2D eigenvector. This is the outer product
     * of the vector with itself. The matrix is returned as a diagonal matrix in
     * column-major format:
     * [ a  b ]
     * [ b  c ]
     *
     * @tparam Type data type for the calculation
     * @param evec_x x direction of the eigenvector
     * @param evec_y y direction of the eigenvector
     * @param out_a
     * @param out_b
     * @param out_c
     */
    template <typename Type>
    CUDA_CALLABLE static void atv_normalized_T(Type evec_x, Type evec_y,
        Type& out_a, Type& out_b, Type& out_c) {
        out_a = evec_x * evec_x;
        out_b = evec_x * evec_y;
        out_c = evec_y * evec_y;
    }

    /**
     * Calculates the v^T * T_d * v * T_d term of the 2D H matrix given the direction
     * vector v and the normalized matrix T_d.
     * The result is a 2x2 diagonal matrix in column-major form:
     * [ a  b ]
     * [ b  c ]
     *
     * @tparam Type data type used in the calculation
     * @param dx is the x direction from voter to receiver
     * @param dy is the y direction from voter to receiver
     * @param T_a is the upper-left component of T_d
     * @param T_b is the upper-right component of T_d
     * @param T_c is the lower-right component of T_d
     * @param out_a is the upper-left component of the output matrix
     * @param out_b is the upper-right component of the output matrix
     * @param out_c is the lower-right component of the output matrix
     */
    template <typename Type>
    CUDA_CALLABLE void atv_vTvT(Type dx, Type dy, Type T_a, Type T_b, Type T_c,
        Type& out_a, Type& out_b, Type& out_c) {

        Type vTv = dx * (dx * T_a + dy * T_b) + dy * (dx * T_b + dy * T_c);
        out_a = T_a * vTv;
        out_b = T_b * vTv;
        out_c = T_c * vTv;
    }

    /**
     * Calculates the T_d * v * v^T * T_d term of the 2D H matrix given the direction
     * vector v and the normalized matrix T_d.
     * The result is a 2x2 diagonal matrix in column-major form:
     * [ a  b ]
     * [ b  c ]
     * @tparam Type data type used in the calculation
     * @param dx is the x direction from voter to receiver
     * @param dy is the y direction from voter to receiver
     * @param T_a is the upper-left component of T_d
     * @param T_b is the upper-right component of T_d
     * @param T_c is the lower-right component of T_d
     * @param out_a is the upper-left component of the output matrix
     * @param out_b is the upper-right component of the output matrix
     * @param out_c is the lower-right component of the output matrix
     */
    template <typename Type>
    CUDA_CALLABLE void atv_TvvT(Type dx, Type dy, Type T_a, Type T_b, Type T_c,
        Type& out_a, Type& out_b, Type& out_c) {
        // v = [dx, dy]^T
        // Tv = T * v
        const Type tvx = T_a * dx + T_b * dy;
        const Type tvy = T_b * dx + T_c * dy;

        // T v v^T T = (T v) (T v)^T
        out_a = tvx * tvx;
        out_b = tvx * tvy;
        out_c = tvy * tvy;
    }

    /**
     * Calculates the 2D H matrix for analytical tensor voting.
     * The result is a 2x2 diagonal matrix in column-major form:
     * [ a  b ]
     * [ b  c ]
     *
     * @tparam Type  data type used in the calculation
     * @param lambda0 smallest eigenvalue of the input tensor
     * @param lambda1 largest eigenvalue of the input tensor
     * @param ev0x x direction of the smallest eigenvector
     * @param ev0y y direction of the smallest eigenvector
     * @param ev1x x direction of the largest eigenvector
     * @param ev1y y direction of the largest eigenvector
     * @param dx is the x direction from voter to receiver
     * @param dy is the y direction from voter to receiver
     * @param H_a upper-left component of H
     * @param H_b upper-right component of H
     * @param H_c lower-right component of H
     */
    template <typename Type>
    CUDA_CALLABLE static void atv_H(Type lambda0, Type lambda1,
        Type ev0x, Type ev0y, Type ev1x, Type ev1y, Type dx, Type dy,
        Type& H_a, Type& H_b, Type& H_c) {

        // Calculate the normalized tensors T0 and T1
        Type T1_a, T1_b, T1_c;
        atv_normalized_T(ev1x, ev1y, T1_a, T1_b, T1_c);

        Type T0_a, T0_b, T0_c;
        atv_normalized_T(ev0x, ev0y, T0_a, T0_b, T0_c);
        T0_a += T1_a;
        T0_b += T1_b;
        T0_c += T1_c;

        // calculate the internal terms vTvT for each matrix
        Type vT0vT0_a, vT0vT0_b, vT0vT0_c;
        atv_vTvT(dx, dy, T0_a, T0_b, T0_c, vT0vT0_a, vT0vT0_b, vT0vT0_c);
        Type vT1vT1_a, vT1vT1_b, vT1vT1_c;
        atv_vTvT(dx, dy, T1_a, T1_b, T1_c, vT1vT1_a, vT1vT1_b, vT1vT1_c);

        // calculate the internal terms TvvT for each matrix
        Type T0vvT0_a, T0vvT0_b, T0vvT0_c;
        atv_TvvT(dx, dy, T0_a, T0_b, T0_c, T0vvT0_a, T0vvT0_b, T0vvT0_c);
        Type T1vvT1_a, T1vvT1_b, T1vvT1_c;
        atv_TvvT(dx, dy, T1_a, T1_b, T1_c, T1vvT1_a, T1vvT1_b, T1vvT1_c);

        Type s1 = lambda1 - lambda0;
        const Type inv3 = Type(1.0) / Type(3.0);        // K = 1
        H_a = s1 * (T1_a - inv3 * (vT1vT1_a + 2 * T1vvT1_a));
        H_b = s1 * (T1_b - inv3 * (vT1vT1_b + 2 * T1vvT1_b));
        H_c = s1 * (T1_c - inv3 * (vT1vT1_c + 2 * T1vvT1_c));

        Type s0 = lambda0;
        const Type inv4 = Type(1.0) / Type(4.0);        // K = 2
        H_a += s0 * (T0_a - inv4 * (vT0vT0_a + 2 * T0vvT0_a));
        H_b += s0 * (T0_b - inv4 * (vT0vT0_b + 2 * T0vvT0_b));
        H_c += s0 * (T0_c - inv4 * (vT0vT0_c + 2 * T0vvT0_c));
    }

    /**
     * Implements analytical tensor voting in 2D given:
     *      1) a pair of eigenvalues such that l0 <= l1
     *      2) a pair of eigenvectors associated with these eigenvalues
     *      3) the position of the receiver relative to the voter (where the voter is at the origin)
     *      4) a sigma value specifying the distance attenuation of the vote
     * This function calculates the resulting vote at the receiver location as a
     * 2x2 diagonal matrix in column-major form:
     * [ a  b ]
     * [ b  c ]
     * @tparam Type data type used in the calculation
     * @param lambda0 smallest eigenvalue
     * @param lambda1 largest eigenvalue
     * @param ev0x x coordinate of the smallest eigenvector
     * @param ev0y y coordinate of the smallest eigenvector
     * @param ev1x x coordinate of the largest eigenvector
     * @param ev1y y coordinate of the largest eigenvector
     * @param rx x coordinate of the receiver relative to the voter location
     * @param ry y coordinate of the receiver relative to the voter location
     * @param sigma distance attenuation parameter (standard deviation of a Gaussian)
     * @param V_a upper-left component of the resulting vote matrix
     * @param V_b upper-right component of the resulting vote matrix
     * @param V_c lower-right component of the resulting vote matrix
     */
    template <typename Type>
    CUDA_CALLABLE static void atv(Type lambda0, Type lambda1,
        Type ev0x, Type ev0y, Type ev1x, Type ev1y, Type rx, Type ry, Type sigma,
        Type& V_a, Type& V_b, Type& V_c) {

        // calculate the distance attenuation function
        Type dist = std::sqrt(rx * rx + ry * ry);
        Type c = atv_attenuation(dist, sigma);

        // calculate the normalized direction vector from voter to receiver
        Type dx, dy;
        if (dist == 0) {
            dx = 0;
            dy = 0;
        }
        else {
            dx = rx / dist;
            dy = ry / dist;
        }


        // calculate the rotation matrix
        Type R_a, R_b, R_c;
        atv_rotation(dx, dy, R_a, R_b, R_c);

        // calculate the H matrix
        Type H_a, H_b, H_c;
        atv_H(lambda0, lambda1, ev0x, ev0y, ev1x, ev1y, dx, dy, H_a, H_b, H_c);

        // calculate the final tensor vote
        Type Ra2 = R_a * R_a;
        Type Rb2 = R_b * R_b;
        Type Rc2 = R_c * R_c;
        Type Rab = R_a * R_b;
        Type Rbc = R_b * R_c;
        Type Rac = R_a * R_c;
        V_a = c * (Ra2 * H_a    + 2 * Rab * H_b     + Rb2 * H_c);
        V_b = c * (Rb2 * H_b    + Rab * H_a         + Rac * H_b     + Rbc * H_c);
        V_c = c * (Rb2 * H_a    + 2 * Rbc * H_b     + Rc2 * H_c);
    }

    /**
     * Calculate the result of analytical tensor voting across a window of voters, where
     * the receiver is at the center. This function sums the contributions of all votes
     * within the window and returns the final vote result at the receiver. The receiver
     * is a 2x2 diagonal matrix in column-major form:
     * [ a  b ]
     * [ b  c ]
     *
     * @tparam Type is the data type for the calculation
     * @param lambdas a pointer to an array of eigenvalues for each sample point in an image
     * @param thetas a pointer to an array of theta values expressing the corresponding
     * eigenvector directions in polar coordinates
     * @param sigma is the decay term describing the fall-off of the vote contribution with distance
     * @param w is the size of the window (usually some factor of sigma)
     * @param s0 image size along the fast axis (usually x)
     * @param s1 image size along the slow axis (usually y)
     * @param x0 first coordinate for the receiver position (center of the window)
     * @param x1 second coordinate for the receiver position (center of the window)
     * @param out_a upper-left component of the summed receiver vote
     * @param out_b upper-right component of the summed receiver vote
     * @param out_c lower-right component of the summed receiver vote
     */
    template <typename Type>
    CUDA_CALLABLE static void atv_window(const Type* lambdas, const Type* thetas, const Type sigma,
        const int w, const int s0, const int s1, const int x0, const int x1,
        Type& out_a, Type& out_b, Type& out_c) {

        // Indices for the symmetric tensor:
        // | a  b |
        // | b  c |
        out_a = out_b = out_c = 0;                           // initialize the receiver value to zero

        const int hw = w / 2;                                // calculate the half window size
        for (int v = -hw; v <= hw; v++) {                    // for each pixel in the window
            const int r0 = static_cast<int>(x0) + v;         // calculate the position relative to the voter
            if (r0 >= 0 && r0 < s0) {
                for (int u = -hw; u <= hw; u++) {

                    const int r1 = static_cast<int>(x1) + u;
                    if (r1 >= 0 && r1 < s1) {
                        const int idx = r0 * s1 * 2 + r1 * 2;
                        const Type theta0 = thetas[idx + 0];               // retrieve the smallest eigenvector
                        const Type evx0 = std::cos(theta0);
                        const Type evy0 = std::sin(theta0);
                        const Type theta1 = thetas[idx + 1];
                        const Type evx1 = std::cos(theta1);
                        const Type evy1 = std::sin(theta1);

                        Type Va, Vb, Vc;

                        const Type l0 = lambdas[idx + 0];                 // load both eigenvalues associated with the voter
                        const Type l1 = lambdas[idx + 1];
                        tira::atv<Type>(l0, l1, evx0, evy0, evx1, evy1, u, v, sigma, Va, Vb, Vc);

                        out_a += Va;
                        out_b += Vb;
                        out_c += Vc;
                    }
                }
            }
        }
    }

    // -------------------- Analytical Tensor Voting (ATV) - 3D --------------------

    /**
     * @brief Construct a full orthonormal eigenframe (e0,e1,e2) from the smallest and
     * largest eigenvectors in 3D.
     *
     * ATV in 3D needs all three eigenvectors. We only store the smallest (e0) and largest (e2) eigenvectors.
     * The middle eigenvector is then recovered as an orthogonal direction.
     *
     * This routine:
     *  1) normalizes e2,
     *  2) orthogonalizes/normalizes e0 against e2 (Gram-Schmidt),
     *  3) sets e1 = normalize(cross(e2, e0)),
     *  4) recomputes e0 = cross(e1, e2) for a consistent orthonormal basis.
     *
     * Note: eigenvector signs are irrelevant for ATV (only outer products are used).
     */
    template <typename Type>
    CUDA_CALLABLE static void atv_eigenframe_3d(const Type ev0x, const Type ev0y, const Type ev0z,
        const Type ev2x, const Type ev2y, const Type ev2z,
        Type& e0x, Type& e0y, Type& e0z, Type& e1x, Type& e1y, Type& e1z, Type& e2x, Type& e2y, Type& e2z) {

        // Normalize e2 (largest)
        Type n2 = sqrt(ev2x * ev2x + ev2y * ev2y + ev2z * ev2z);
        if (n2 <= Type(TV_EPSILON)) {
            e2x = Type(1); e2y = Type(0); e2z = Type(0);
        } else {
            const Type inv = Type(1) / n2;
            e2x = ev2x * inv; e2y = ev2y * inv; e2z = ev2z * inv;
        }
        // Start from provided e0 (smallest)
        e0x = ev0x; e0y = ev0y; e0z = ev0z;
        Type n0 = sqrt(e0x * e0x + e0y * e0y + e0z * e0z);
        if (n0 <= Type(TV_EPSILON)) {
            // Fallback: pick a vector not parallel to e2
            Type ax = Type(0), ay = Type(0), az = Type(0);
            const Type ax_abs = fabs(e2x), ay_abs = fabs(e2y), az_abs = fabs(e2z);
            if (ax_abs <= ay_abs && ax_abs <= az_abs) { ax = Type(1); }
            else if (ay_abs <= az_abs) { ay = Type(1); }
            else { az = Type(1); }
            // e0 = normalize(cross(axis, e2))
            e0x = ay * e2z - az * e2y;
            e0y = az * e2x - ax * e2z;
            e0z = ax * e2y - ay * e2x;
        } else {
            // Normalize
            const Type inv0 = Type(1) / n0;
            e0x *= inv0; e0y *= inv0; e0z *= inv0;
        }
        // Gram-Schmidt: remove component along e2
        const Type dot02 = e0x * e2x + e0y * e2y + e0z * e2z;
        e0x -= dot02 * e2x;
        e0y -= dot02 * e2y;
        e0z -= dot02 * e2z;
        // Normalize e0 again (fallback if degenerate)
        n0 = sqrt(e0x * e0x + e0y * e0y + e0z * e0z);
        if (n0 <= Type(TV_EPSILON)) {
            // Choose another axis and rebuild e0
            Type ax = Type(0), ay = Type(0), az = Type(0);
            const Type ax_abs = fabs(e2x), ay_abs = fabs(e2y), az_abs = fabs(e2z);
            if (ax_abs <= ay_abs && ax_abs <= az_abs) { ax = Type(1); }
            else if (ay_abs <= az_abs) { ay = Type(1); }
            else { az = Type(1); }
            e0x = ay * e2z - az * e2y;
            e0y = az * e2x - ax * e2z;
            e0z = ax * e2y - ay * e2x;
            n0 = sqrt(e0x * e0x + e0y * e0y + e0z * e0z);
            if (n0 <= Type(TV_EPSILON)) {
                // Ultimate fallback: fixed frame
                e0x = Type(0); e0y = Type(1); e0z = Type(0);
                n0 = Type(1);
            }
        }
        {
            const Type inv0 = Type(1) / n0;
            e0x *= inv0; e0y *= inv0; e0z *= inv0;
        }
        // e1 = normalize(cross(e2, e0))
        e1x = e2y * e0z - e2z * e0y;
        e1y = e2z * e0x - e2x * e0z;
        e1z = e2x * e0y - e2y * e0x;
        Type n1 = sqrt(e1x * e1x + e1y * e1y + e1z * e1z);
        if (n1 <= Type(TV_EPSILON)) {
            // If e2 and e0 accidentally align, pick any perpendicular e1
            Type ax = Type(0), ay = Type(0), az = Type(0);
            const Type ax_abs = fabs(e2x), ay_abs = fabs(e2y), az_abs = fabs(e2z);
            if (ax_abs <= ay_abs && ax_abs <= az_abs) { ax = Type(1); }
            else if (ay_abs <= az_abs) { ay = Type(1); }
            else { az = Type(1); }
            e1x = e2y * az - e2z * ay;
            e1y = e2z * ax - e2x * az;
            e1z = e2x * ay - e2y * ax;
            n1 = sqrt(e1x * e1x + e1y * e1y + e1z * e1z);
            if (n1 <= Type(TV_EPSILON)) {
                e1x = Type(0); e1y = Type(0); e1z = Type(1);
                n1 = Type(1);
            }
        }
        {
            const Type inv1 = Type(1) / n1;
            e1x *= inv1; e1y *= inv1; e1z *= inv1;
        }
        // Recompute e0 = cross(e1, e2) for a clean orthonormal frame
        e0x = e1y * e2z - e1z * e2y;
        e0y = e1z * e2x - e1x * e2z;
        e0z = e1x * e2y - e1y * e2x;
    }

    /**
     * Calculate the rotation matrix R for analytical tensor voting in 3D. The rotation matrix
     * is returned as symmetric 3x3 upper triangle in column-major format:
     * [ a  b  d ]
     * [ b  c  e ]
     * [ d  e  f ]
     * 
     * @tparam Type data type for the calculation
     * @param dx is the x direction from the voter to the receiver
     * @param dy is the y direction from the voter to the receiver
     * @param dz is the z direction from the voter to the receiver
     * @param out_a is the (0,0) component of the rotation matrix
     * @param out_b is the (0,1) component of the rotation matrix
     * @param out_c is the (1,1) component of the rotation matrix
     * @param out_d is the (0,2) component of the rotation matrix
     * @param out_e is the (1,2) component of the rotation matrix
     * @param out_f is the (2,2) component of the rotation matrix
     */
    template <typename Type>
    CUDA_CALLABLE static void atv_rotation(Type dx, Type dy, Type dz, Type& out_a, Type& out_b, Type& out_c,
        Type& out_d, Type& out_e, Type& out_f) {
        const Type two = Type(2);
        out_a = Type(1) - two * dx * dx;
        out_b = Type(0) - two * dx * dy;
        out_c = Type(1) - two * dy * dy;
        out_d = Type(0) - two * dx * dz;
        out_e = Type(0) - two * dy * dz;
        out_f = Type(1) - two * dz * dz;
    }

    /**
     * @brief Calculate the tensor produced by a normalized 3D eigenvector. This is the outer product
     * of the vector with itself. The matrix is returned as a symmetric 3x3 upper triangle in column-major format:
     * [ a  b  d ]
     * [ b  c  e ]
     * [ d  e  f ]
     * 
     * @tparam Type data type for the calculation
     * @param evec_x x direction of the eigenvector
     * @param evec_y y direction of the eigenvector
     * @param evec_z z direction of the eigenvector
     * @param out_a is the (0,0) component of the output matrix
     * @param out_b is the (0,1) component of the output matrix
     * @param out_c is the (1,1) component of the output matrix
     * @param out_d is the (0,2) component of the output matrix
     * @param out_e is the (1,2) component of the output matrix
     * @param out_f is the (2,2) component of the output matrix
     */
    template <typename Type>
    CUDA_CALLABLE static void atv_normalized_T(Type evec_x, Type evec_y, Type evec_z,
        Type& out_a, Type& out_b, Type& out_c, Type& out_d, Type& out_e, Type& out_f) {
        out_a = evec_x * evec_x;
        out_b = evec_x * evec_y;
        out_c = evec_y * evec_y;
        out_d = evec_x * evec_z;
        out_e = evec_y * evec_z;
        out_f = evec_z * evec_z;
    }

    /**
     * @brief Calculates the v^T * T_d * v * T_d term of the 3D H matrix given the direction
     * vector v and the normalized matrix T_d. The result is a symmetric 3x3 upper triangle in column-major format:
     * [ a  b  d ]
     * [ b  c  e ]
     * [ d  e  f ]
     * 
     * @tparam Type data type for the calculation
     * @param dx is the x direction from voter to receiver
     * @param dy is the y direction from voter to receiver
     * @param dz is the z direction from voter to receiver
     * @param T_a is the (0,0) component of T_d
     * @param T_b is the (0,1) component of T_d
     * @param T_c is the (1,1) component of T_d
     * @param T_d is the (0,2) component of T_d
     * @param T_e is the (1,2) component of T_d
     * @param T_f is the (2,2) component of T_d
     * @param out_a is the (0,0) component of the output matrix
     * @param out_b is the (0,1) component of the output matrix
     * @param out_c is the (1,1) component of the output matrix
     * @param out_d is the (0,2) component of the output matrix
     * @param out_e is the (1,2) component of the output matrix
     * @param out_f is the (2,2) component of the output matrix
     */
    template <typename Type>
    CUDA_CALLABLE void atv_vTvT( Type dx, Type dy, Type dz,
        Type T_a, Type T_b, Type T_c, Type T_d, Type T_e, Type T_f,
        Type& out_a, Type& out_b, Type& out_c, Type& out_d, Type& out_e, Type& out_f) {
        // Tv
        const Type tvx = T_a * dx + T_b * dy + T_d * dz;
        const Type tvy = T_b * dx + T_c * dy + T_e * dz;
        const Type tvz = T_d * dx + T_e * dy + T_f * dz;
            
        // v^T T v
        const Type vTv = dx * tvx + dy * tvy + dz * tvz;

        // (v^T T v) * T
        out_a = T_a * vTv;
        out_b = T_b * vTv;
        out_c = T_c * vTv;
        out_d = T_d * vTv;
        out_e = T_e * vTv;
        out_f = T_f * vTv;
    }

    /**
     * @brief Calculates the T_d * v * v^T * T_d term of the 3D H matrix given the direction
     * vector v and the normalized matrix T_d. The result is a symmetric 3x3 upper triangle in column-major format:
     * [ a  b  d ]
     * [ b  c  e ]
     * [ d  e  f ]
     * 
     * @tparam Type data type for the calculation
     * @param dx is the x direction from voter to receiver
     * @param dy is the y direction from voter to receiver
     * @param dz is the z direction from voter to receiver
     * @param T_a is the (0,0) component of T_d
     * @param T_b is the (0,1) component of T_d
     * @param T_c is the (1,1) component of T_d
     * @param T_d is the (0,2) component of T_d
     * @param T_e is the (1,2) component of T_d
     * @param T_f is the (2,2) component of T_d
     * @param out_a is the (0,0) component of the output matrix
     * @param out_b is the (0,1) component of the output matrix
     * @param out_c is the (1,1) component of the output matrix
     * @param out_d is the (0,2) component of the output matrix
     * @param out_e is the (1,2) component of the output matrix
     * @param out_f is the (2,2) component of the output matrix 
     */
    template <typename Type>
    CUDA_CALLABLE void atv_TvvT(Type dx, Type dy, Type dz,
        Type T_a, Type T_b, Type T_c, Type T_d, Type T_e, Type T_f,
        Type& out_a, Type& out_b, Type& out_c, Type& out_d, Type& out_e, Type& out_f) {
        // Tv
        const Type tvx = T_a * dx + T_b * dy + T_d * dz;
        const Type tvy = T_b * dx + T_c * dy + T_e * dz;
        const Type tvz = T_d * dx + T_e * dy + T_f * dz;

        // (Tv)(Tv)^T
        out_a = tvx * tvx;
        out_b = tvx * tvy;
        out_c = tvy * tvy;
        out_d = tvx * tvz;
        out_e = tvy * tvz;
        out_f = tvz * tvz;
    }

    /**
     * @brief Calculates the H matrix for analytical tensor voting in 3D.
     * The result is a symmetric 3x3 upper triangle in column-major format:
     * [ a  b  d ]
     * [ b  c  e ]
     * [ d  e  f ] 
     * 
     * @tparam Type data type used in the calculation
     * @param lambda0 smallest eigenvalue of the input tensor
     * @param lambda1 middle eigenvalue of the input tensor
     * @param lambda2 largest eigenvalue of the input tensor
     * @param e0 the smallest eigenvector
     * @param e1 the middle eigenvector
     * @param e2 the largest eigenvector
     * @param dx  x component of the vector from voter to receiver
     * @param dy y component of the vector from voter to receiver
     * @param dz z component of the vector from voter to receiver
     * @param H_a the (0,0) component of the output H matrix
     * @param H_b the (1,0) component of the output H matrix
     * @param H_c the (1,1) component of the output H matrix
     * @param H_d the (2,0) component of the output H matrix
     * @param H_e the (2,1) component of the output H matrix
     * @param H_f the (2,2) component of the output H matrix
     */
    template <typename Type>
    CUDA_CALLABLE static void atv_H(Type lambda0, Type lambda1, Type lambda2, glm::vec3 e1, glm::vec3 e2,
        Type dx, Type dy, Type dz, Type& H_a, Type& H_b, Type& H_c, Type& H_d, Type& H_e, Type& H_f) {

        // T1 from largest eigenvector e2
        Type T1_a, T1_b, T1_c, T1_d, T1_e, T1_f;
        atv_normalized_T(e2.x, e2.y, e2.z, T1_a, T1_b, T1_c, T1_d, T1_e, T1_f);

        // T2 from e2 and e1 (plate subspace)
        Type T2_a, T2_b, T2_c, T2_d, T2_e, T2_f;
        atv_normalized_T(e1.x, e1.y, e1.z, T2_a, T2_b, T2_c, T2_d, T2_e, T2_f);
        T2_a += T1_a; T2_b += T1_b; T2_c += T1_c; T2_d += T1_d; T2_e += T1_e; T2_f += T1_f;

        // T3 = Identity (ball subspace)
        const Type T3_a = Type(1), T3_b = Type(0), T3_c = Type(1);
        const Type T3_d = Type(0), T3_e = Type(0), T3_f = Type(1);

        // Internal terms for each Tk
        Type vT1vT1_a, vT1vT1_b, vT1vT1_c, vT1vT1_d, vT1vT1_e, vT1vT1_f;
        atv_vTvT(dx, dy, dz, T1_a, T1_b, T1_c, T1_d, T1_e, T1_f,
            vT1vT1_a, vT1vT1_b, vT1vT1_c, vT1vT1_d, vT1vT1_e, vT1vT1_f);
        Type vT2vT2_a, vT2vT2_b, vT2vT2_c, vT2vT2_d, vT2vT2_e, vT2vT2_f;
        atv_vTvT(dx, dy, dz, T2_a, T2_b, T2_c, T2_d, T2_e, T2_f,
            vT2vT2_a, vT2vT2_b, vT2vT2_c, vT2vT2_d, vT2vT2_e, vT2vT2_f);
        Type vT3vT3_a, vT3vT3_b, vT3vT3_c, vT3vT3_d, vT3vT3_e, vT3vT3_f;
        atv_vTvT(dx, dy, dz, T3_a, T3_b, T3_c, T3_d, T3_e, T3_f,
            vT3vT3_a, vT3vT3_b, vT3vT3_c, vT3vT3_d, vT3vT3_e, vT3vT3_f);
        Type T1vvT1_a, T1vvT1_b, T1vvT1_c, T1vvT1_d, T1vvT1_e, T1vvT1_f;
        atv_TvvT(dx, dy, dz, T1_a, T1_b, T1_c, T1_d, T1_e, T1_f,
            T1vvT1_a, T1vvT1_b, T1vvT1_c, T1vvT1_d, T1vvT1_e, T1vvT1_f);
        Type T2vvT2_a, T2vvT2_b, T2vvT2_c, T2vvT2_d, T2vvT2_e, T2vvT2_f;
        atv_TvvT(dx, dy, dz, T2_a, T2_b, T2_c, T2_d, T2_e, T2_f,
            T2vvT2_a, T2vvT2_b, T2vvT2_c, T2vvT2_d, T2vvT2_e, T2vvT2_f);
        Type T3vvT3_a, T3vvT3_b, T3vvT3_c, T3vvT3_d, T3vvT3_e, T3vvT3_f;
        atv_TvvT(dx, dy, dz, T3_a, T3_b, T3_c, T3_d, T3_e, T3_f,
            T3vvT3_a, T3vvT3_b, T3vvT3_c, T3vvT3_d, T3vvT3_e, T3vvT3_f);

        // Compose H
        H_a = H_b = H_c = H_d = H_e = H_f = Type(0);

        const Type s1 = lambda2 - lambda1;
        const Type s2 = lambda1 - lambda0;
        const Type s3 = lambda0;

        const Type inv3 = Type(1) / Type(3);          // 1/(K+2), K=1
        const Type inv4 = Type(1) / Type(4);          // K=2
        const Type inv5 = Type(1) / Type(5);          // K=3

        H_a = s1 * (T1_a - inv3 * (vT1vT1_a + Type(2) * T1vvT1_a))
            + s2 * (T2_a - inv4 * (vT2vT2_a + Type(2) * T2vvT2_a))
            + s3 * (T3_a - inv5 * (vT3vT3_a + Type(2) * T3vvT3_a));
        H_b = s1 * (T1_b - inv3 * (vT1vT1_b + Type(2) * T1vvT1_b))
            + s2 * (T2_b - inv4 * (vT2vT2_b + Type(2) * T2vvT2_b))
            + s3 * (T3_b - inv5 * (vT3vT3_b + Type(2) * T3vvT3_b));
        H_c = s1 * (T1_c - inv3 * (vT1vT1_c + Type(2) * T1vvT1_c))
            + s2 * (T2_c - inv4 * (vT2vT2_c + Type(2) * T2vvT2_c))
            + s3 * (T3_c - inv5 * (vT3vT3_c + Type(2) * T3vvT3_c));
        H_d = s1 * (T1_d - inv3 * (vT1vT1_d + Type(2) * T1vvT1_d))
            + s2 * (T2_d - inv4 * (vT2vT2_d + Type(2) * T2vvT2_d))
            + s3 * (T3_d - inv5 * (vT3vT3_d + Type(2) * T3vvT3_d));
        H_e = s1 * (T1_e - inv3 * (vT1vT1_e + Type(2) * T1vvT1_e))
            + s2 * (T2_e - inv4 * (vT2vT2_e + Type(2) * T2vvT2_e))
            + s3 * (T3_e - inv5 * (vT3vT3_e + Type(2) * T3vvT3_e));
        H_f = s1 * (T1_f - inv3 * (vT1vT1_f + Type(2) * T1vvT1_f))
            + s2 * (T2_f - inv4 * (vT2vT2_f + Type(2) * T2vvT2_f))
            + s3 * (T3_f - inv5 * (vT3vT3_f + Type(2) * T3vvT3_f));
    }

    /**
     * @brief Implements analytical tensor voting in 3D given:
     *      1) a triple of eigenvalues such that l0 <= l1 <= l2
     *      2) a triple of eigenvectors associated with these eigenvalues
     *      3) the position of the receiver relative to the voter (where the voter is at the origin)
     *      4) a sigma value specifying the distance attenuation of the vote
     * This function calculates the resulting vote at the receiver location as a symmetric 3x3 upper triangle in column-major format:
     * [ a  b  d ]
     * [ b  c  e ]
     * [ d  e  f ]
     * 
     * @tparam Type data type used in the calculation
     * @param lambda0 smallest eigenvalue
     * @param lambda1 middle eigenvalue
     * @param lambda2 largest eigenvalue
     * @param ev0x x coordinate of the smallest eigenvector
     * @param ev0y y coordinate of the smallest eigenvector
     * @param ev0z z coordinate of the smallest eigenvector
     * @param ev1x x coordinate of the middle eigenvector
     * @param ev1y y coordinate of the middle eigenvector
     * @param ev1z z coordinate of the middle eigenvector
     * @param ev2x x coordinate of the largest eigenvector
     * @param ev2y y coordinate of the largest eigenvector
     * @param ev2z z coordinate of the largest eigenvector
     * @param rx x coordinate of receiver relative to voter location
     * @param ry y coordinate of receiver relative to voter location
     * @param rz z coordinate of receiver relative to voter location
     * @param sigma distance attenuation parameter (standard deviation of a Gaussian)
     * @param V_a (0,0) component of the resulting vote matrix
     * @param V_b (0,1) component of the resulting vote matrix
     * @param V_c (1,1) component of the resulting vote matrix
     * @param V_d (0,2) component of the resulting vote matrix
     * @param V_e (1,2) component of the resulting vote matrix
     * @param V_f (2,2) component of the resulting vote matrix
     */
    template <typename Type>
    CUDA_CALLABLE static void atv(Type lambda0, Type lambda1, Type lambda2, glm::vec3 e1, glm::vec3 e2,
        Type rx, Type ry, Type rz, Type sigma,
        Type& V_a, Type& V_b, Type& V_c, Type& V_d, Type& V_e, Type& V_f) {
        
        // Distance attenuation
        const Type dist = std::sqrt(rx * rx + ry * ry + rz * rz);
        const Type c = atv_attenuation(dist, sigma);

        // Unit direction v from voter->receiver; handle degenerate case (dist==0) so vote reduces to identity rotation.
        Type dx, dy, dz;
        if (dist == Type(0)) { dx = dy = dz = Type(0); }
        else { dx = rx / dist; dy = ry / dist; dz = rz / dist; }

        // Rotation R = I - 2 v v^T
        Type R_a, R_b, R_c, R_d, R_e, R_f;
        atv_rotation(dx, dy, dz, R_a, R_b, R_c, R_d, R_e, R_f);

        // H matrix (closed-form)
        Type H_a, H_b, H_c, H_d, H_e, H_f;
        atv_H(lambda0, lambda1, lambda2, e1, e2,
              dx, dy, dz, H_a, H_b, H_c, H_d, H_e, H_f);

        // Full 3x3 similarity transform: V = c * (R * H * R)
        const Type R00 = R_a, R01 = R_b, R02 = R_d;
        const Type R10 = R_b, R11 = R_c, R12 = R_e;
        const Type R20 = R_d, R21 = R_e, R22 = R_f;
        const Type H00 = H_a, H01 = H_b, H02 = H_d;
        const Type H10 = H_b, H11 = H_c, H12 = H_e;
        const Type H20 = H_d, H21 = H_e, H22 = H_f;

        // M = R * H
        const Type m00 = R00 * H00 + R01 * H10 + R02 * H20;
        const Type m01 = R00 * H01 + R01 * H11 + R02 * H21;
        const Type m02 = R00 * H02 + R01 * H12 + R02 * H22;
        const Type m10 = R10 * H00 + R11 * H10 + R12 * H20;
        const Type m11 = R10 * H01 + R11 * H11 + R12 * H21;
        const Type m12 = R10 * H02 + R11 * H12 + R12 * H22;
        const Type m20 = R20 * H00 + R21 * H10 + R22 * H20;
        const Type m21 = R20 * H01 + R21 * H11 + R22 * H21;
        const Type m22 = R20 * H02 + R21 * H12 + R22 * H22;

        // V = M * R
        const Type v00 = m00 * R00 + m01 * R10 + m02 * R20;
        const Type v01 = m00 * R01 + m01 * R11 + m02 * R21;
        const Type v02 = m00 * R02 + m01 * R12 + m02 * R22;
        const Type v11 = m10 * R01 + m11 * R11 + m12 * R21;
        const Type v12 = m10 * R02 + m11 * R12 + m12 * R22;
        const Type v22 = m20 * R02 + m21 * R12 + m22 * R22;

        V_a = c * v00;
        V_b = c * v01;
        V_c = c * v11;
        V_d = c * v02;
        V_e = c * v12;
        V_f = c * v22;
    }

    // -------------------- Tensor Kernels (TK) - 2D --------------------

    /**
     * @brief Precomputed 2D neighbor offset and wieghts (for TK voting)
     * 
     * Stores:
     * - Stick precompute: normalized direction d, gaussian weights c1/c2, reflection matrix R
     * - Plate precompute: integrated plate tensor (Va,Vb,Vc) for that offset
     */
    struct Neighbor2D {
        int du, dv;                     // index offsets along x1 (u) and x0 (v)

        // variables for stick voting
        float dx, dy;                   // normalized direction from voter to receiver
        float c1, c2;                   // exp(-l2 / sigma1^2), exp(-l2 / sigma2^2)
        float Ra, Rb, Rc;               // precomputed rotation matrix components (R=I-2dd^T)

        // variables for plate voting
        float Va, Vb, Vc;               // plate kernel tensor for this offset: numerical integration
    };
    
    /**
     * Compute the angular-and-distance modulation (eta) for our stick vote kernel.
     *
     * Kernel:
     *  eta = c1 * (t1^power) + c2 * (t2^power)
     *  where c1 = exp(-dist2 / sigma1^2), c2 = exp(-dist2 / sigma2^2)
     *
     * @tparam Type data type
     * @param dist2 squared distance between voter and receiver
     * @param qTd   dot product between stick direction and voter-to-receiver direction
     * @param sigma1 primary sigma
     * @param sigma2 secondary sigma
     * @param power refinement exponent (use >= 1; if 0, treated as 1)
     * @return eta
     */
    template <typename Type>
    CUDA_CALLABLE static Type tk_stick_eta_2d(Type dist, Type qTd, Type sigma1, Type sigma2, unsigned power) {

        if (power < 1) power = 1;

        const Type c1 = atv_attenuation(dist, sigma1);
        const Type c2 = atv_attenuation(dist, sigma2);

        const Type qTd2 = qTd * qTd;
        const Type t1 = Type(1) - qTd2;
        const Type t2 = qTd2;

        if (power == 1) {
            return c1 * t1 + c2 * t2;
        }

        // Integer-power evaluation (avoids std::pow and matches the style used in your 3D code)
        Type e1 = t1;
        Type e2 = t2;
        for (unsigned i = 1; i < power; ++i) {
            e1 *= t1;
            e2 *= t2;
        }
        return c1 * e1 + c2 * e2;
    }

    /**
     * Global normalization eta_s for the 2D stick vote.
     *
     *   eta_s = (2^(2p) * (p!)^2) / (pi * (2p)! * (sigma1^2 + sigma2^2))
     *
     * Matches the Python tk_vote2 convention (see python/tensors.py) and the
     * derivation in docs/VotingMath2.ipynb. Applied to stick contributions and
     * to the plate numerical integral (which is built from stick samples).
     *
     * Computed via the overflow-free identity
     *   (2^(2p) (p!)^2) / (2p)! = prod_{k=1..p} (2k / (2k-1))
     * since the direct factorial form overflows float32 at p >= 17.
     */
    template <typename Type>
    CUDA_CALLABLE static Type tk_stick_norm_2d(Type sigma1, Type sigma2, unsigned power) {
        if (power < 1) power = 1;
        Type ratio = Type(1);
        for (unsigned k = 1; k <= power; ++k) {
            ratio *= Type(2 * k) / Type(2 * k - 1);
        }
        return ratio / (Type(TV_PI) * (sigma1 * sigma1 + sigma2 * sigma2));
    }
    
    /**
     * Compute the 2D stick vote tensor contribution at a receiver position relative
     * to the voter, using our tensor-kernel (tk_) stick formulation.
     *
     * Output is a 2x2 symmetric tensor in column-major form:
     * [ Va  Vb ]
     * [ Vb  Vc ]
     *
     * @tparam Type data type used in the calculation
     * @param rx     receiver x relative to voter
     * @param ry     receiver y relative to voter
     * @param sigma1 primary sigma (orthogonal channel)
     * @param sigma2 secondary sigma (colinear channel)
     * @param power  refinement exponent
     * @param theta  stick direction angle (largest eigenvector) in polar coordinates
     * @param Va     upper-left output component
     * @param Vb     upper-right output component
     * @param Vc     lower-right output component
     */
    template <typename Type>
    CUDA_CALLABLE static void tk_stickvote_2d(const Type rx, const Type ry,
        const Type sigma1, const Type sigma2, const unsigned power,
        const Type theta, Type& Va, Type& Vb, Type& Vc)
    {
        // Stick direction q from theta
        const Type qx = cos(theta);
        const Type qy = sin(theta);

        // Distance and normalized direction d from voter to receiver
        const Type dist = std::sqrt(rx * rx + ry * ry);

        Type dx, dy;
        if (dist == Type(0)) {
            dx = Type(0);
            dy = Type(0);
        } else {
            dx = rx / dist;
            dy = ry / dist;
        }

        // Dot product q · d
        const Type qTd = qx * dx + qy * dy;

        // Decay / refinement term D(qTd, l, sigma, p) (variable name "eta" is legacy)
        const Type D_val = tk_stick_eta_2d(dist, qTd, sigma1, sigma2, power);

        // Global stick normalization eta_s — matches Python tk_vote2 convention
        const Type eta_s = tk_stick_norm_2d<Type>(sigma1, sigma2, power);
        const Type factor = D_val * eta_s;

        // Reflection/rotation matrix R = I - 2 d d^T
        Type R_a, R_b, R_c;
        atv_rotation(dx, dy, R_a, R_b, R_c);

        // Rotate/reflect the stick direction to get the vote orientation
        const Type Rq_x = R_a * qx + R_b * qy;
        const Type Rq_y = R_b * qx + R_c * qy;

        // Output vote tensor: eta_s * D * (Rq)(Rq)^T
        Va = Rq_x * Rq_x * factor;
        Vb = Rq_x * Rq_y * factor;
        Vc = Rq_y * Rq_y * factor;
    }

    /**
     * Calculate the accumulated value of a tensor voting receiver by integrating votes across a window surrounding
     * the receiver position
     *
     * * The receiver vote is returned as a 2x2 symmetric tensor in column-major form:
     * [ out_a  out_b ]
     * [ out_b  out_c ]
     *
     * @tparam Type data type used for the calculation
     * @param lambdas array of eigenvalues (2 per pixel) corresponding to tensors in the image
     * @param thetas array of eigenvectors in polar coordinates (2 per pixel) corresponding to tensors in the image
     * @param sigma1 primary sigma (orthogonal channel)
     * @param sigma2 secondary sigma (colinear channel)
     * @param w window size used for summing (normally about 6x sigma)
     * @param s0 size of the tensor field along the first (slow) dimension
     * @param s1 size of the tensor field along the second (fast) dimension
     * @param x0 position of the receiver
     * @param x1 position of the receiver
     * @param out_a upper-left  output component
     * @param out_b upper-right output component
     * @param out_c lower-right output component
     */
    template <typename Type>
    CUDA_CALLABLE static void tk_stick_window(const Type* lambdas, const Type* thetas, const Neighbor2D* NB, const Type sigma1, const Type sigma2,
        const unsigned power, const int w, const int s0, const int s1, const int x0, const int x1,
        Type& out_a, Type& out_b, Type& out_c, const int nb_count = 0) {

        out_a = out_b = out_c = Type(0);                                    // initialize the receiver value to zero
        
        // ---- Fast path: precomputed neighbors ----
        if (NB && nb_count > 0) {
            unsigned p = power;
            if (p < 1) p = 1;

            // Global stick normalization eta_s — applied to every stick vote
            const Type eta_s = tk_stick_norm_2d<Type>(sigma1, sigma2, p);

            for (int k = 0; k < nb_count; ++k) {
                const int r0 = x0 + NB[k].dv;
                if ((unsigned)r0 >= (unsigned)s0) continue;

                const int r1 = x1 + NB[k].du;
                if ((unsigned)r1 >= (unsigned)s1) continue;

                const int idx = r0 * s1 * 2 + r1 * 2;

                // largest eigenvector direction
                const Type theta = thetas[idx + 1];
                const Type qx = cos(theta);
                const Type qy = sin(theta);

                // q · d using precomputed (dx,dy)
                const Type qTd = qx * (Type)NB[k].dx + qy * (Type)NB[k].dy;

                // Decay D = c1*(1-qTd^2)^p + c2*(qTd^2)^p using precomputed c1,c2
                const Type qTd2 = qTd * qTd;
                const Type t1 = Type(1) - qTd2;
                const Type t2 = qTd2;

                Type D_val;
                if (p == 1) {
                    D_val = (Type)NB[k].c1 * t1 + (Type)NB[k].c2 * t2;
                } else {
                    Type e1 = t1;
                    Type e2 = t2;
                    for (unsigned i = 1; i < p; ++i) { e1 *= t1; e2 *= t2; }
                    D_val = (Type)NB[k].c1 * e1 + (Type)NB[k].c2 * e2;
                }

                // Rq using precomputed R
                const Type Rq_x = (Type)NB[k].Ra * qx + (Type)NB[k].Rb * qy;
                const Type Rq_y = (Type)NB[k].Rb * qx + (Type)NB[k].Rc * qy;

                const Type factor = D_val * eta_s;
                const Type Va = Rq_x * Rq_x * factor;
                const Type Vb = Rq_x * Rq_y * factor;
                const Type Vc = Rq_y * Rq_y * factor;

                const Type l0 = lambdas[idx + 0];
                const Type l1 = lambdas[idx + 1];

                Type scale = fabs(l1) - fabs(l0);
                if (l1 < Type(0)) scale = scale * Type(-1);

                out_a += scale * Va;
                out_b += scale * Vb;
                out_c += scale * Vc;
            }
            return;
        }

        // Original (slow) path (no precomputed neighbors)
        const int hw = w / 2;                                               // calculate the half window size
        for (int v = -hw; v <= hw; v++) {                                   // for each pixel in the window
            const int r0 = x0 + v;                                          // calculate the position relative to the voter
            if (r0 >= 0 && r0 < s0) {
                for (int u = -hw; u <= hw; u++) {
                    const int r1 = x1 + u;
                    if (r1 >= 0 && r1 < s1) {
                        const int idx = r0 * s1 * 2 + r1 * 2;
                        const Type theta = thetas[idx + 1];               // retrieve the largest eigenvector

                        Type Va, Vb, Vc;
                        tk_stickvote_2d<Type>((Type)u, (Type)v, sigma1, sigma2, power, theta, Va, Vb, Vc); // calculate the stick vote contribution

                        const Type l0 = lambdas[idx + 0];                 // load both eigenvalues associated with the voter
                        const Type l1 = lambdas[idx + 1];

                        Type scale = fabs(l1) - fabs(l0);                              // calculate the vote scale based on the difference between eigenvalues
                        if (l1 < Type(0)) scale = scale * (-1);                        // TODO: Probably don't need this test since l1 should be larger than l0
                        out_a += scale * Va;                                           // accumulate the receiver vote
                        out_b += scale * Vb;
                        out_c += scale * Vc;
                    }
                }
            }
        }
    }

    /**
     * Calculate the 2D plate tensor contribution using numerical integration.
     *
     * @tparam Type data type used for the calculation
     * @param u is the position of the reciever relative to the tensor casting the vote (voter)
     * @param v is the position of the reciever relative to the tensor casting the vote (voter)
     * @param sigma is the attenuation of the tensor vote field
     * @param out_a upper left value in the symmetric 2x2 output matrix
     * @param out_b upper right value in the symmetric 2x2 output matrix
     * @param out_c lower right value in the symmetric 2x2 output matrix
     * @param n number of samples to use for numerical integration
     */
    template <typename Type>
    CUDA_CALLABLE  static void tk_plate_numerical(const Type rx, const Type ry, const Type sigma1, const Type sigma2, const unsigned power,
        Type& out_a, Type& out_b, Type& out_c, const unsigned int n = 10) {

        out_a = out_b = out_c = 0;
        if (n == 0) return;

        const Type dtheta = TV_PI / static_cast<Type>(n);

        for (unsigned int i = 0; i < n; i++) {
            const Type theta = dtheta * static_cast<Type>(i);

            Type a, b, c;
            tk_stickvote_2d<Type>(rx, ry, sigma1, sigma2, power, theta, a, b, c);

            out_a += a;
            out_b += b;
            out_c += c;
        }
        // Riemann weight dβ = π/n for integral of stick S(β) over β ∈ [0, π]
        const Type w_beta = Type(TV_PI) / static_cast<Type>(n);
        out_a *= w_beta;
        out_b *= w_beta;
        out_c *= w_beta;
    }

    /**
     * Accumulate the 2D plate vote tensor kernels at a receiver by integrating TK plate votes over a local window.
     * The contribution from each voter is scaled by lambda0, the smallest eigenvalue of the tensor at that location.
     *
     * @tparam Type data type used for the calculation
     * @param lambdas array of eigenvalues (2 per pixel) corresponding to tensors in the image
     * @param sigma attenuation value for the voting field
     * @param w window size used for summing (normally about 6x sigma)
     * @param s0 size of the tensor field along the first (slow) dimension
     * @param s1 size of the tensor field along the second (fast) dimension
     * @param x0 position of the receiver
     * @param x1 position of the receiver
     * @param out_a upper left value of the 2x2 symmetric tensor vote
     * @param out_b upper right value of the 2x2 symmetric tensor vote
     * @param out_c lower right value of the 2x2 symmetric tensor vote
     * @param samples number of stick tensor samples used for numerical integration
     */
    template <typename Type>
    CUDA_CALLABLE static void tk_plate_window(const Type* lambdas, const Neighbor2D* NB, const Type sigma1, const Type sigma2, const unsigned power,
        const int w, const int s0, const int s1, const int x0, const int x1,
        Type& out_a, Type& out_b, Type& out_c, const int nb_count = 0, const unsigned samples = 10) {

        out_a = out_b = out_c = Type(0);
        if (samples == 0) return;
        
        // If precomputed neighbors available, use the fast path with precomputed neighbors
        if (NB && nb_count > 0) {
            for (int k = 0; k < nb_count; k++) {            
                const int r0 = x0 + NB[k].dv;
                if ((unsigned)r0 >= (unsigned)s0) continue;
                const int r1 = x1 + NB[k].du;
                if ((unsigned)r1 >= (unsigned)s1) continue;

                const int idx = r0 * s1 * 2 + r1 * 2;
                const Type l0 = lambdas[idx + 0];

                if (l0 == Type(0)) continue;

                out_a += l0 * NB[k].Va;
                out_b += l0 * NB[k].Vb;
                out_c += l0 * NB[k].Vc;
            }
            return;
        }

        // Original path (no neighbor table)
        const int hw = w / 2;
        for (int v = -hw; v <= hw; v++) {
            const int r0 = x0 + v;
            if (r0 >= 0 && r0 < s0) {
                for (int u = -hw; u <= hw; u++) {
                    int r1 = x1 + u;
                    if (r1 >= 0 && r1 < s1) {
                        const int idx = r0 * s1 * 2 + r1 * 2;
                        const Type l0 = lambdas[idx + 0];

                        if (l0 != Type(0)) {
                            Type Va, Vb, Vc;
                            tk_plate_numerical<Type>(u, v, sigma1, sigma2, power, Va, Vb, Vc, samples);

                            const Type scale = fabs(l0);
                            out_a += scale * Va;
                            out_b += scale * Vb;
                            out_c += scale * Vc;
                        }
                    }
                }
            }
        }
    }

    /**
    * @brief Precomputed 3D neighbor offset and weights for voting.
    */
    struct Neighbor3D {
            int du, dv, dw;                 // index offsets along x2 (u), x1 (v), and x0 (w)
            glm::vec3 d;                    // normalized direction from sender to receiver (du, dv, dw)
            float c1, c2;                   // exp(-l2 / sigma1^2), exp(-l2 / sigma2^2)
        };
    
    /**
    * @brief Integral of (1 - t^2)^p for t in [-1, 1], used by the 3D stick norm and the ball vote.
    *
    * Equals 2^(2p+1) (p!)^2 / (2p+1)!, as a product because the factorials overflow float at p >= 17
    */
    template <typename Type>
    CUDA_CALLABLE static Type sphere_integral3(const unsigned p) {
        Type ratio = Type(2);
        for (unsigned k = 1; k <= p; ++k)
            ratio *= Type(2 * k) / Type(2 * k + 1);
        return ratio;
    }

    /**
    * @brief Normalization constant for 3D stick voting
    *
    * @tparam T        Floating point type
    * @param sigma1    Stick-vote sigma along first axis.
    * @param sigma2    Stick-vote sigma along second axis.
    * @param p         Stick-vote power (refinement exponent).
    * @return          Normalization factor for 3D stick votes.
    */
    template <typename Type>
    CUDA_CALLABLE static Type sticknorm3(const Type sigma1, const Type sigma2, const unsigned p) {
        Type pi_term = TV_PI * sqrt(TV_PI) / 2.0;
        Type sig1_3 = sigma1 * sigma1 * sigma1;
        Type sig2_3 = sigma2 * sigma2 * sigma2;
        Type ratio = sphere_integral3<Type>(p);
        Type num2 = 2.0;
        Type den2 = 2 * p + 1;
        return pi_term * ((sig1_3 * ratio) + (sig2_3 * num2 / den2));
    }

    /**
    * @brief Accumulate one 3D stick vote contribution into a tensor.
    *
    * @param M      3x3 tensor accumulator (modified in place).
    * @param n      Precomputed neighbor direction and decay factors.
    * @param q      Local stick direction (largest eigenvector).
    * @param power  Stick-vote power (refinement exponent).
    * @param scale  Scale from eigenvalues at the voter.
    */
    template<typename Dir, typename Vec>
    CUDA_CALLABLE void stickvote3_accumulate_kernel(float& m00, float& m01, float& m02, float& m11, float& m12, float& m22,
        const Dir& d, const float c1, const float c2, const Vec& q, const unsigned power, const float scale)
    {
        const float qTd = q.x * d.x + q.y * d.y + q.z * d.z;
        const float qTd2 = qTd * qTd;

        float eta;
        if (power == 1)
            eta = c1 * (1.0f - qTd2) + c2 * qTd2;
        else {
            const float t1 = 1.0f - qTd2;
            const float t2 = qTd2;
            float e1 = t1;
            float e2 = t2;
            for (unsigned i = 1; i < power; ++i) {
                e1 *= t1;
                e2 *= t2;
            }
			eta = c1 * e1 + c2 * e2;
        }

        // Reflected direction
        const float rx = q.x - 2.0f * qTd * d.x;
        const float ry = q.y - 2.0f * qTd * d.y;
        const float rz = q.z - 2.0f * qTd * d.z;
        const float term = scale * eta;

        m00 += term * rx * rx; m01 += term * rx * ry; m02 += term * rx * rz;
        m11 += term * ry * ry; m12 += term * ry * rz; m22 += term * rz * rz;
    }

    /**
    * @brief Gauss hypergeometric function 2F1(-p, b; c; z) for whole-number p.
    *
    * Valid for c > b and 0 <= z <= 1. Every term of the sum is then positive, so no digits are
    * lost to cancellation at large p (the usual alternating series fails above p = 40).
    */
    CUDA_CALLABLE static double hyp2f1_neg_p(const unsigned p, const double b, const double c, const double z) {
        const double w = 1.0 - z;
        double sum = 1.0;
        double term = 1.0;

        for (unsigned k = 0; k < p; ++k) {
            const double k_d = static_cast<double>(k);
            term *= z * static_cast<double>(p - k) * (c - b + k_d) / ((k_d + 1.0) * (c + k_d));
            sum = sum * w + term;
        }
        return sum;
    }

    /**
    * @brief Accumulate one closed-form 3D plate vote contribution into a tensor.
    *
    * This is the stick vote integrated over all stick directions perpendicular to the plate normal.
    *
    * @param m00..m22  Upper triangle of the 3x3 tensor accumulator (modified in place).
    * @param d         Normalized direction between voter and receiver (zero at the voter's own voxel).
    * @param c1        Gaussian weight for sigma1.
    * @param c2        Gaussian weight for sigma2.
    * @param n         Plate normal (smallest eigenvector), unit length. A zero vector casts no vote.
    * @param power     Plate-vote power (refinement exponent).
    * @param scale     Scale from eigenvalues at the voter.
    * @param K0        Precomputed beta(1/2, power + 3/2).
    * @param K1        Precomputed beta(1/2, power + 1/2).
    */
    template<typename Dir, typename Vec>
    CUDA_CALLABLE void platevote3_accumulate_kernel(float& m00, float& m01, float& m02, float& m11, float& m12, float& m22,
        const Dir& d, const float c1, const float c2, const Vec& n, const unsigned power, const float scale,
        const double K0, const double K1)
    {
        // A zero-vector has no orientation and cannot vote
        if (!(n.x * n.x + n.y * n.y + n.z * n.z > TV_EPSILON)) return;

        // Part of d inside the plate plane. Its length a is not taken from sqrt(1 - h*h), which would be 1 for d = 0
        const float h = n.x * d.x + n.y * d.y + n.z * d.z;
        float xx = d.x - h * n.x;
        float xy = d.y - h * n.y;
        float xz = d.z - h * n.z;
        float a = sqrtf(xx * xx + xy * xy + xz * xz);

        // Unit vector x along that part, or any unit vector perpendicular to n when it vanishes
        float len = a;
        if (a < 3e-4f) {
            a = 0.0f;
            if (fabsf(n.z) < 0.9f) { xx = -n.y; xy = n.x;  xz = 0.0f; }     // z cross n
            else                   { xx = 0.0f; xy = -n.z; xz = n.y;  }     // x cross n
            len = sqrtf(xx * xx + xy * xy + xz * xz);
        }
        xx /= len; xy /= len; xz /= len;

        // y = n cross x completes the basis of the plate plane
        const float yx = n.y * xz - n.z * xy;
        const float yy = n.z * xx - n.x * xz;
        const float yz = n.x * xy - n.y * xx;

        // Reflected x
        const float rx = xx - 2.0f * a * d.x;
        const float ry = xy - 2.0f * a * d.y;
        const float rz = xz - 2.0f * a * d.z;

        // Integrals over the stick directions
        double a2 = double(a) * double(a);
        if (a2 > 1.0) a2 = 1.0;
        double a2p = 1.0;
        for (unsigned i = 0; i < power; ++i) a2p *= a2;
        const double J0 = 0.5 * TV_PI * hyp2f1_neg_p(power, 1.5, 2.0, a2);
        const double J1 = TV_PI * hyp2f1_neg_p(power, 0.5, 1.0, a2);
        const double X = c1 * J0 + c2 * a2p * K0;
        const double Y = c1 * J1 + c2 * a2p * K1;

        const float tr = scale * float(X);
        const float ty = scale * float(Y - X);
        m00 += tr * rx * rx + ty * yx * yx; m01 += tr * rx * ry + ty * yx * yy; m02 += tr * rx * rz + ty * yx * yz;
        m11 += tr * ry * ry + ty * yy * yy; m12 += tr * ry * rz + ty * yy * yz; m22 += tr * rz * rz + ty * yz * yz;
    }

    /**
    * @brief Accumulate one closed-form 3D ball vote contribution into a tensor.
    *
    * This is 3 times the average stick vote over all stick directions on the sphere:
    * B = b_perp * I + (b_par - b_perp) * d d^T
    *
    * @param m00..m22  Upper triangle of the 3x3 tensor accumulator (modified in place).
    * @param d         Normalized direction between voter and receiver (zero at the voter's own voxel).
    * @param c1        Gaussian weight for sigma1.
    * @param c2        Gaussian weight for sigma2.
    * @param power     Ball-vote power (refinement exponent).
    * @param scale     Scale from eigenvalues at the voter.
    * @param b1        Precomputed 3 W / (2 (2 power + 3)), with W = sphere_integral3(power).
    * @param b2        Precomputed 3 / ((2 power + 1) (2 power + 3)).
    */
    template<typename Dir>
    CUDA_CALLABLE void ballvote3_accumulate_kernel(float& m00, float& m01, float& m02, float& m11, float& m12, float& m22,
        const Dir& d, const float c1, const float c2, const unsigned power, const float scale,
        const float b1, const float b2)
    {
        // The voter's own voxel has no direction, and its vote is the identity
        if (d.x == 0.0f && d.y == 0.0f && d.z == 0.0f) {
            m00 += scale; m11 += scale; m22 += scale;
            return;
        }

        // Vote perpendicular to d and along d
        const float b_perp = c1 * float(power + 1) * b1 + c2 * b2;
        const float b_par  = c1 * b1 + c2 * float(2 * power + 1) * b2;

        const float ti = scale * b_perp;
        const float td = scale * (b_par - b_perp);
        m00 += ti + td * d.x * d.x; m01 += td * d.x * d.y; m02 += td * d.x * d.z;
        m11 += ti + td * d.y * d.y; m12 += td * d.y * d.z; m22 += ti + td * d.z * d.z;
    }

    /**
     * CPU namespace contains functions that are run completely on the host. All input and output pointers
     * are allocated on the host.
     */
    namespace cpu {

        // --------------- 2D Tensor Voting Functions ---------------

        inline std::vector<Neighbor2D> build_neighbors2d(const int w, const float sigma1, const float sigma2, 
            const unsigned power, const unsigned samples, const bool stick, const bool plate) {

            std::vector<Neighbor2D> NB;
            if (w <= 0) return NB;

            NB.reserve((size_t)w * (size_t)w);
            const int hw = w / 2;

            const float invsig1 = (sigma1 > 0.0f) ? 1.0f / (sigma1 * sigma1) : 0.0f;
            const float invsig2 = (sigma2 > 0.0f) ? 1.0f / (sigma2 * sigma2) : 0.0f;

            for (int dv = -hw; dv <= hw; dv++) {
                for (int du = -hw; du <= hw; du++) {
                    Neighbor2D n{};
                    n.du = du;
                    n.dv = dv;

                    const float l2 = float(du * du + dv * dv);

                    // --- stick ---
                    if (stick) {
                        if (l2 == 0.0f) {
                            n.dx = 0.0f; n.dy = 0.0f;
                        } 
                        else {
                            const float invlen = 1.0f / sqrtf(l2);
                            n.dx = float(du) * invlen;
                            n.dy = float(dv) * invlen;
                        }

                        // zero sigma degeneracy
                        n.c1 = (sigma1 == 0.0f) ? (l2 > TV_EPSILON ? 0.0f : 1.0f) : expf(-l2 * invsig1);
                        n.c2 = (sigma2 == 0.0f) ? (l2 > TV_EPSILON ? 0.0f : 1.0f) : expf(-l2 * invsig2);

                        // R = I - 2 dd^T
                        n.Ra = 1.0f - 2.0f * n.dx * n.dx;
                        n.Rb = 0.0f - 2.0f * n.dx * n.dy;
                        n.Rc = 1.0f - 2.0f * n.dy * n.dy;
                    } 
                    else {
                        n.dx = n.dy = 0.0f;
                        n.c1 = n.c2 = 0.0f;
                        n.Ra = n.Rb = n.Rc = 0.0f;
                    }

                    // --- plate ---
                    if (plate && samples > 0) {
                        float Va, Vb, Vc;
                        tira::tk_plate_numerical<float>((float)du, (float)dv, sigma1, sigma2, power, Va, Vb, Vc, samples);
                        n.Va = Va; n.Vb = Vb; n.Vc = Vc;
                    } else
                        n.Va = n.Vb = n.Vc = 0.0f;
                    NB.push_back(n);
                }
            }
            return NB;
        }

        /**
        * @brief Performs analytical tensor voting on a 2D image using eigenvalues and eigenvectors.
        * 
        * @tparam Type data type used for the calculation
        * @param t_out is a pointer to the array to be filled with the tensor voting result
        * @param lambdas array of eigenvalues (2 per pixel) corresponding to tensors in the image
        * @param evecs is an array of eigenvectors (2 per pixel) in polar coordinates
        * @param sigma attenuation value for the voting field
        * @param w window size used for summing (normally about 6x sigma)
        * @param shape0 size of the tensor field along the first (slow) dimension
        * @param shape1 size of the tensor field along the second (fast) dimension
        * @param stick is a boolean flag specifying calculation of the stick tensor vote
        * @param plate is a boolean flag specifying calculation of the plate tensor vote
        * @param samples number of stick tensor samples used for numerical integration
        */
        template <typename Type>
        static void tensorvote_atv(Type* t_out, const Type* lambdas, const Type* evecs, Type sigma, const unsigned w,
            const unsigned shape0, const unsigned shape1,
            const bool stick = true, const bool plate = true, const unsigned samples = 10) {

            Type out_a, out_b, out_c;

            for (int x0 = 0; x0 < shape0; x0++) {
                for (int x1 = 0; x1 < shape1; x1++) {
                    out_a = out_b = out_c = 0;
                    atv_window(lambdas, evecs, sigma, w, shape0, shape1, x0, x1, out_a, out_b, out_c);
                    const unsigned idx = x0 * shape1 * 4 + x1 * 4;

                    t_out[idx + 0] = out_a;
                    t_out[idx + 1] = out_b;
                    t_out[idx + 2] = out_b;
                    t_out[idx + 3] = out_c;
                }
            }
        }

        /**
        * Tensor-kernel tensor voting on 2D images using eigenvalues and eigenvectors.
        * 
        * @tparam Type data type used for the calculation
        * @param t_out is a pointer to the array to be filled with the tensor voting result
        * @param lambdas array of eigenvalues (2 per pixel) corresponding to tensors in the image
        * @param evecs is an array of eigenvectors (2 per pixel) in polar coordinates
        * @param sigma1 primary sigma (orthogonal channel)
        * @param sigma2 secondary sigma (colinear channel)
        * @param power the refinement term
        * @param w window size used for summing (normally about 6x sigma)
        * @param shape0 size of the tensor field along the first (slow) dimension
        * @param shape1 size of the tensor field along the second (fast) dimension
        * @param stick is a boolean flag specifying calculation of the stick tensor vote
        * @param plate is a boolean flag specifying calculation of the plate tensor vote
        * @param samples number of stick tensor samples used for numerical integration
        */
        template <typename Type>
        static void tensorvote_tk(Type* t_out, const Type* lambdas, const Type* evecs, Type sigma1, Type sigma2, unsigned power,
        const unsigned w, const unsigned shape0, const unsigned shape1,
        const bool stick = true, const bool plate = true, const unsigned samples = 10) {

            Type out_a, out_b, out_c;
            
            std::vector<Neighbor2D> NB;
            int nb_count = 0;

            const bool use_plate = plate && samples > 0;
            if (stick || use_plate) {
                NB = build_neighbors2d((int)w, (float)sigma1, (float)sigma2, power, samples, stick, use_plate);
                nb_count = (int)NB.size();
            }
            const Neighbor2D* nb_ptr = (nb_count > 0) ? NB.data() : nullptr;

            for (int x0 = 0; x0 < shape0; x0++) {
                for (int x1 = 0; x1 < shape1; x1++) {
                    out_a = out_b = out_c = Type(0);

                    Type a, b, c;
                    if (stick) {
                        tk_stick_window(lambdas, evecs, nb_ptr, sigma1, sigma2, power, w, shape0, shape1, x0, x1, a, b, c, nb_count);
                        out_a += a;
                        out_b += b;
                        out_c += c;
                    }

                    if (plate) {
                        tk_plate_window(lambdas, nb_ptr, sigma1, sigma2, power, w, shape0, shape1, x0, x1, a, b, c, nb_count, samples);
                        out_a += a;
                        out_b += b;
                        out_c += c;
                    }

                    const unsigned idx = x0 * shape1 * 4 + x1 * 4;
                    t_out[idx + 0] = out_a;
                    t_out[idx + 1] = out_b;
                    t_out[idx + 2] = out_b;
                    t_out[idx + 3] = out_c;
                }
            }
        }

        template <typename Type>
        static void tensorvote(Type* t_out, const Type* t_in, const Type sigma1, const Type sigma2, const int power, const unsigned w,
        const unsigned shape0, const unsigned shape1, 
        const bool stick = true, const bool plate = true, const unsigned samples = 10, const bool is_atv = false) {

            // Calculate the eigenvalues for each tensor in the field
            float* lambdas = evals2_symmetric(t_in, shape0 * shape1);

            // Calculate the eigenvectors for each tensor in the field
            float* evecs = evecs2polar_symmetric(t_in, lambdas, shape0 * shape1);

            // Perform tensor voting
            if (is_atv)
                tensorvote_atv(t_out, lambdas, evecs, sigma1, w, shape0, shape1, stick, plate, samples);
            else
                tensorvote_tk(t_out, lambdas, evecs, sigma1, sigma2, power, w, shape0, shape1, stick, plate, samples);

            delete[] lambdas;
            delete[] evecs;
        }


        // --------------- 3D Tensor Voting Functions ---------------

        /**
         * @brief Build all 3D neighbor offsets and Gaussian weights for a window.
         *
         * @param w         Side length of cubic voting window.
         * @param sigma     (sigma1, sigma2) for orthogonal and lateral decay.
         * @return          Vector of precomputed 3D neighbors.
         */
        inline std::vector<Neighbor3D> build_neighbors3d(int w, glm::vec2 sigma) {
            std::vector<Neighbor3D> neighbors;
            neighbors.reserve(static_cast<size_t>(w) * w * w);

            const int hw = w / 2;
            const float invsig1 = (sigma.x > 0) ? 1.0f / (sigma.x * sigma.x) : 0.0f;
            const float invsig2 = (sigma.y > 0) ? 1.0f / (sigma.y * sigma.y) : 0.0f;

            for (int dw = -hw; dw <= hw; dw++) {                         // For each pixel in the window
                for (int dv = -hw; dv <= hw; dv++) {
                    for (int du = -hw; du <= hw; du++) {
                        Neighbor3D n;
                        n.du = du; n.dv = dv; n.dw = dw;
                        const float l2 = float(du*du + dv*dv + dw*dw);
                        if (l2 == 0.0f) n.d = glm::vec3(0.0f, 0.0f, 0.0f);
                        else n.d = glm::vec3(float(du), float(dv), float(dw)) / sqrtf(l2);

						// Degenerate cases - contribution at voter position when sigma is zero
                        n.c1 = sigma.x == 0.0f ? (l2 > TV_EPSILON ? 0.0f : 1.0f) : expf(-l2 * invsig1);
                        n.c2 = sigma.y == 0.0f ? (l2 > TV_EPSILON ? 0.0f : 1.0f) : expf(-l2 * invsig2);
                        neighbors.push_back(n);
                    }
                }
            }
            return neighbors;
        }
        
        /**
         * @brief 3D ATV windowed accumulation (Analytical Tensor Voting).
         *
         * This uses the 3D ATV closed-form vote (RHR).
         */
        inline glm::mat3 atv_window3(const float* L, const glm::vec3* V1, const glm::vec3* V2, const float sigma, const unsigned w, 
        const unsigned s0, const unsigned s1, const unsigned s2, const glm::ivec3 x) {
            
            glm::mat3 Receiver(0.0f);
            const int hw = int(w) / 2;

            for (int dz = -hw; dz <= hw; ++dz) {
                const int r0 = x.x + dz;
                if (r0 < 0 || r0 >= int(s0)) continue;
                for (int dy = -hw; dy <= hw; ++dy) {
                    const int r1 = x.y + dy;
                    if (r1 < 0 || r1 >= int(s1)) continue;
                    for (int dx = -hw; dx <= hw; ++dx) {

                        const int r2 = x.z + dx;
                        if (r2 < 0 || r2 >= int(s2)) continue;

                        const unsigned idx = unsigned((r0 * int(s1) + r1) * int(s2) + r2);
                        const float l0 = L[idx * 3 + 0];
                        const float l1 = L[idx * 3 + 1];
                        const float l2 = L[idx * 3 + 2];

                        const glm::vec3 e1 = V1[idx];
                        const glm::vec3 e2 = V2[idx];

                        float Va, Vb, Vc, Vd, Ve, Vf;
                        tira::atv<float>(l0, l1, l2, e1, e2,
                            float(dx), float(dy), float(dz), sigma, Va, Vb, Vc, Vd, Ve, Vf);

                        // Upper triangle: |Va Vb Vd; Vb Vc Ve; Vd Ve Vf|
                        Receiver[0][0] += Va; Receiver[0][1] += Vb; Receiver[0][2] += Vd;
                        Receiver[1][0] += Vb; Receiver[1][1] += Vc; Receiver[1][2] += Ve;
                        Receiver[2][0] += Vd; Receiver[2][1] += Ve; Receiver[2][2] += Vf;
                    }
                }
            }
            return Receiver;
        }

        /**
         * @brief 3D Analytical Tensor Voting (ATV) on a volume.
         */
        inline void tensorvote3_atv(glm::mat3* VT, const float* L, const glm::vec3* V1, const glm::vec3* V2,
        const float sigma, const unsigned w, const unsigned s0, const unsigned s1, const unsigned s2) {
            for (unsigned x0 = 0; x0 < s0; ++x0) {
                for (unsigned x1 = 0; x1 < s1; ++x1) {
                    for (unsigned x2 = 0; x2 < s2; ++x2) {
                        const unsigned idx = (x0 * s1 + x1) * s2 + x2;
                        VT[idx] = atv_window3(L, V1, V2, sigma, w, s0, s1, s2, glm::ivec3(int(x0), int(x1), int(x2)));
                    }
                }
            }
        }

        /**
         * @brief Compute 3D stick vote tensor at a receiver voxel.
         *
         * Uses precomputed 3D neighbors and largest eigenvectors to accumulate
         * stick votes around a receiver location.
         *
         * @param L      Volume of eigenvalues (L0, L1, L2) per voxel.
         * @param Q      Volume of largest eigenvectors (stick direction) per voxel.
         * @param NB     Precomputed neighbor offsets and decay factors.
         * @param power  Stick-vote power (refinement exponent).
         * @param s0     Volume size along first dimension.
         * @param s1     Volume size along second dimension.
         * @param s2     Volume size along third dimension.
         * @param x      Receiver voxel location index (x0, x1, x2).
         * @return       3x3 stick vote tensor at the receiver.
         */
        inline glm::mat3 tk_stickvote(const float* L, const glm::vec3* Q, const std::vector<Neighbor3D>& NB,
        const unsigned power, const unsigned s0, const unsigned s1, const unsigned s2, const glm::ivec3 x) {

            const int x0 = x[0], x1 = x[1], x2 = x[2];

            // Accumulate in symmetric 6-value form
			float m00 = 0.0f, m01 = 0.0f, m02 = 0.0f;
			float m11 = 0.0f, m12 = 0.0f, m22 = 0.0f;

            for (const auto& n : NB) {                         // For each pixel in the window
                const int r0 = x0 + n.dw; if ((unsigned)r0 >= s0) continue;
                const int r1 = x1 + n.dv; if ((unsigned)r1 >= s1) continue;
                const int r2 = x2 + n.du; if ((unsigned)r2 >= s2) continue;

                // Flat index of the voter
                const unsigned base = (unsigned)r0 * s1 * s2 + (unsigned)r1 * s2 + (unsigned)r2;
                const unsigned base3 = 3u * base;
                // Stick tensor direction (largest eigenvector)
                const glm::vec3 q = Q[base];
                // Eigenvalues (L0 <= L1 <= L2) - L0 not used for stick votes
                const float l1 = L[base3 + 1];
                const float l2 = L[base3 + 2];

                // Calculate the contribution scale factor
                const float scale = std::copysignf(fabsf(l2) - fabsf(l1), l2);

                // Calculate the accumulated contribution of (du,dv,dw) to (x,y,z)
                stickvote3_accumulate_kernel(m00, m01, m02, m11, m12, m22, n.d, n.c1, n.c2, q, power, scale);
            }

			glm::mat3 Votee(glm::vec3(m00, m01, m02),
                            glm::vec3(m01, m11, m12),
                            glm::vec3(m02, m12, m22));
            return Votee;
        }

        /**
         * @brief Numerical 3D plate vote via sampled stick integration.
         *
         * Sums stick votes at evenly spaced directions around the plate normal.
         * power + 2 samples are exact (up to rounding) for whole-number powers.
         *
         * @param dn       Direction from voter to receiver.
         * @param c1       Gaussian weight for sigma1 (exponential term).
         * @param c2       Gaussian weight for sigma2 (exponential term).
         * @param power    Plate-vote power (refinement exponent).
         * @param evec0    Plate normal (smallest eigenvector).
         * @param samples  Number of angular samples (power + 2 is exact, more is not needed).
         * @return         3x3 plate vote tensor.
         */
        inline glm::mat3 tk_plate_numerical(const glm::vec3& dn, const float c1, const float c2, unsigned power,
        const glm::vec3& evec0, const unsigned samples) {

            // A zero-vector has no orientation and cannot vote
            const float evec_n2 = evec0.x * evec0.x + evec0.y * evec0.y + evec0.z * evec0.z;
            glm::mat3 V(0.0f);
            if (samples == 0 || !(evec_n2 > TV_EPSILON)) return V;

            // Build an orthonomal basis (u,v) spanning the plane perpendicular to d
            glm::vec3 u, v;
            if (std::fabs(evec0.z) < 0.999f) {
                u = glm::normalize(glm::cross(glm::vec3(0.0f, 0.0f, 1.0f), evec0));     // any vector not colinear to d
            }
            else {
                u = glm::normalize(glm::cross(glm::vec3(1.0f, 0.0f, 0.0f), evec0));
            }
            v = glm::cross(evec0, u);

            const float dbeta = float(TV_PI) / float(samples);
			float m00 = 0.0f, m01 = 0.0f, m02 = 0.0f;
			float m11 = 0.0f, m12 = 0.0f, m22 = 0.0f;

            for (unsigned i = 0; i < samples; ++i) {
                const float beta = dbeta * float(i);
				const float cb = std::cos(beta);
				const float sb = std::sin(beta);
                const glm::vec3 q = cb * u + sb * v;
				stickvote3_accumulate_kernel(m00, m01, m02, m11, m12, m22, dn, c1, c2, q, power, 1.0f);
            }

            // Integral = sum / samples
			// const float inv = 1.0f / static_cast<float>(samples);
			// m00 *= inv; m01 *= inv; m02 *= inv;
			// m11 *= inv; m12 *= inv; m22 *= inv;
            
            // Riemann integral over beta in [0, pi]: sum * dβ,  dβ = pi / samples
            const float w = dbeta;   // = TV_PI / samples
            m00 *= w; m01 *= w; m02 *= w;
            m11 *= w; m12 *= w; m22 *= w;
            V = glm::mat3(glm::vec3(m00, m01, m02),
                          glm::vec3(m01, m11, m12),
                          glm::vec3(m02, m12, m22));
            
            return V;
        }

        /**
         * @brief 3D plate vote tensor at a receiver voxel.
         *
         * Combines either analytical or numerical plate votes from all
         * neighbors, scaled by (L1 - L0) at each voter.
         *
         * @param L        Volume of eigenvalues (L0, L1, L2) per voxel.
         * @param Q_small  Volume of smallest eigenvectors (plate normals) per voxel.
         * @param NB       Precomputed neighbor offsets and decay factors.
         * @param power    Plate-vote power (refinement exponent).
         * @param s0       Volume size along first dimension.
         * @param s1       Volume size along second dimension.
         * @param s2       Volume size along third dimension.
         * @param x        Receiver voxel index (x0, x1, x2).
         * @param samples  0 for the closed form, >0 for that many samples (power + 2 is exact).
         * @return         3x3 plate vote tensor at the receiver.
         */
        inline glm::mat3 tk_platevote(const float* L, const glm::vec3* Q_small, const std::vector<Neighbor3D>& NB, const unsigned power,
        const unsigned s0, const unsigned s1, const unsigned s2, const glm::ivec3 x, const unsigned samples = 0) {

            const int x0 = x[0], x1 = x[1], x2 = x[2];
            glm::mat3 Receiver(0.0f);

            double K0 = 0.0, K1 = 0.0;
            if (samples == 0) {
                K0 = boost::math::beta(0.5, double(power) + 1.5);
                K1 = boost::math::beta(0.5, double(power) + 0.5);
            }

            for (const auto& n : NB) {                         // For each pixel in the window
                const int r0 = x0 + n.dw; if ((unsigned)r0 >= s0) continue;
                const int r1 = x1 + n.dv; if ((unsigned)r1 >= s1) continue;
                const int r2 = x2 + n.du; if ((unsigned)r2 >= s2) continue;

                const unsigned base = (unsigned)r0 * s1 * s2 + (unsigned)r1 * s2 + (unsigned)r2;
                const unsigned base3 = 3u * base;

                const glm::vec3 evec0 = Q_small[base];
                const float l0 = L[base3 + 0];
                const float l1 = L[base3 + 1];
                float scale = std::copysign(std::abs(l1) - std::abs(l0), l1);

                // Closed form, added straight to the upper triangle
                if (samples == 0) {
                    platevote3_accumulate_kernel(Receiver[0][0], Receiver[0][1], Receiver[0][2],
                        Receiver[1][1], Receiver[1][2], Receiver[2][2], n.d, n.c1, n.c2, evec0, power, scale, K0, K1);
                    continue;
                }

                // Numerical integration of stick votes to form a plate vote
                const glm::mat3 V = tk_plate_numerical(n.d, n.c1, n.c2, power, evec0, samples);

                // Accumulate only upper triangle to enforce symmetry
                Receiver[0][0] += scale * V[0][0]; Receiver[0][1] += scale * V[0][1];
                Receiver[0][2] += scale * V[0][2];
                Receiver[1][1] += scale * V[1][1]; Receiver[1][2] += scale * V[1][2];
                Receiver[2][2] += scale * V[2][2];
            }
            // Mirror the upper triangle into the lower triangle
            Receiver[1][0] = Receiver[0][1];
            Receiver[2][0] = Receiver[0][2];
            Receiver[2][1] = Receiver[1][2];
            return Receiver;
        }

        /**
         * @brief 3D ball vote tensor at a receiver voxel.
         *
         * Accumulates closed-form ball votes from all neighbors, scaled by L0 at each voter.
         * No eigenvectors are needed.
         *
         * @param L      Volume of eigenvalues (L0, L1, L2) per voxel.
         * @param NB     Precomputed neighbor offsets and decay factors.
         * @param power  Ball-vote power (refinement exponent).
         * @param b1     Precomputed ball constant for sigma1 (see ballvote3_accumulate_kernel).
         * @param b2     Precomputed ball constant for sigma2.
         * @param s0     Volume size along first dimension.
         * @param s1     Volume size along second dimension.
         * @param s2     Volume size along third dimension.
         * @param x      Receiver voxel index (x0, x1, x2).
         * @return       3x3 ball vote tensor at the receiver.
         */
        inline glm::mat3 tk_ballvote(const float* L, const std::vector<Neighbor3D>& NB, const unsigned power,
        const float b1, const float b2, const unsigned s0, const unsigned s1, const unsigned s2, const glm::ivec3 x) {

            const int x0 = x[0], x1 = x[1], x2 = x[2];

            // Accumulate in symmetric 6-value form
            float m00 = 0.0f, m01 = 0.0f, m02 = 0.0f;
            float m11 = 0.0f, m12 = 0.0f, m22 = 0.0f;

            for (const auto& n : NB) {                         // For each pixel in the window
                const int r0 = x0 + n.dw; if ((unsigned)r0 >= s0) continue;
                const int r1 = x1 + n.dv; if ((unsigned)r1 >= s1) continue;
                const int r2 = x2 + n.du; if ((unsigned)r2 >= s2) continue;

                // Smallest eigenvalue at the voter, with its sign
                const unsigned base = (unsigned)r0 * s1 * s2 + (unsigned)r1 * s2 + (unsigned)r2;
                const float l0 = L[3u * base];

                ballvote3_accumulate_kernel(m00, m01, m02, m11, m12, m22, n.d, n.c1, n.c2, power, l0, b1, b2);
            }

            return glm::mat3(glm::vec3(m00, m01, m02),
                             glm::vec3(m01, m11, m12),
                             glm::vec3(m02, m12, m22));
        }

        /**
         * @brief Calculates a full 3D tensor voting kernel (TK) on CPU.
         *
         * For each voxel, accumulates stick, plate and/or ball votes from a cubic
         * neighborhood using precomputed neighbors and eigen-frames.
         *
         * @param VT        Output volume of 3x3 vote tensors.
         * @param L         Volume of eigenvalues (L0, L1, L2) per voxel.
         * @param Q_large   Volume of largest eigenvectors (stick directions).
         * @param Q_small   Volume of smallest eigenvectors (plate normals).
         * @param sigma     (sigma1, sigma2) for stick/plate/ball decay.
         * @param power     Voting power (refinement exponent).
         * @param w         Side length of cubic voting window.
         * @param s0        Volume size along first dimension.
         * @param s1        Volume size along second dimension.
         * @param s2        Volume size along third dimension.
         * @param STICK     If true, include stick votes.
         * @param PLATE     If true, include plate votes.
         * @param samples   Plate samples: 0 = closed form, TV3_SAMPLES_AUTO = power + 2.
         *                  power + 2 samples are exact for whole-number powers.
         * @param BALL      If true, include ball votes.
         */
        inline void tensorvote_tk(glm::mat3* VT, const float* L, const glm::vec3* Q_large, const glm::vec3* Q_small,
        glm::vec2 sigma, unsigned int power, const unsigned w, const unsigned s0, const unsigned s1, const unsigned s2,
        const bool STICK = true, const bool PLATE = true, unsigned samples = TV3_SAMPLES_AUTO,
        const bool BALL = true) {

            if (samples == TV3_SAMPLES_AUTO) samples = power + 2;       // exact for whole-number powers

            // Pre-compute the neighbor offsets and Gaussian factors once for (w, sigmas)
            const auto NB = build_neighbors3d((int)w, sigma);

            const float sticknorm = 1.0f / sticknorm3(sigma.x, sigma.y, power);
            const float platenorm = (2.0f / float(TV_PI)) * sticknorm;

            // Ball constants
            const float b1 = 3.0f * sphere_integral3<float>(power) / float(2 * (2 * power + 3));
            const float b2 = 3.0f / (float(2 * power + 1) * float(2 * power + 3));
            
            // O(N * w^3) complexity
            for (unsigned int x0 = 0; x0 < s0; x0++) {
                for (unsigned int x1 = 0; x1 < s1; x1++) {
                    for (unsigned int x2 = 0; x2 < s2; x2++) {
                        glm::mat3 Vote(0.0f);
                        if (STICK)
                            Vote += sticknorm * tk_stickvote(L, Q_large, NB, power, s0, s1, s2, glm::ivec3(x0, x1, x2));
                        if (PLATE)
                            Vote += platenorm * tk_platevote(L, Q_small, NB, power, s0, s1, s2, glm::ivec3(x0, x1, x2), samples);
                        if (BALL)
                            Vote += sticknorm * tk_ballvote(L, NB, power, b1, b2, s0, s1, s2, glm::ivec3(x0, x1, x2));
                        VT[x0 * s1 * s2 + x1 * s2 + x2] = Vote;
                    }
                }
            }
        }
        
        /**
         * @brief Tensor Voting on a 3D field.
         * 
         * @param VT        Output volume of 3x3 vote tensors.
         * @param L         Volume of eigenvalues (L0, L1, L2) per voxel.
         * @param Q_large   Volume of largest eigenvectors (stick directions).
         * @param Q_small   Volume of smallest eigenvectors (plate normals).
         * @param sigma     (sigma1, sigma2) for stick/plate/ball decay.
         * @param power     refinement term.
         * @param w         Side length of cubic voting window.
         * @param s0        Volume size along first dimension.
         * @param s1        Volume size along second dimension.
         * @param s2        Volume size along third dimension.
         * @param STICK     If true, include stick votes.
         * @param PLATE     If true, include plate votes.
         * @param samples   Plate samples: 0 = closed form, TV3_SAMPLES_AUTO = power + 2.
         *                  power + 2 samples are exact for whole-number powers.
         * @param is_atv    If true, use analytical tensor voting instead of TK.
         * @param ball      If true, include ball votes. No effect when is_atv is true.
         */
        inline void tensorvote3(glm::mat3* VT, const glm::mat3* Vin,
        glm::vec2 sigma, unsigned int power, const unsigned w, const unsigned s0, const unsigned s1, const unsigned s2,
        const bool stick = true, const bool plate = true, const unsigned samples = TV3_SAMPLES_AUTO, const bool is_atv = false,
        const bool ball = true) {
            const size_t n_voxels = size_t(s0 * s1 * s2);

            float* lambdas = tira::cpu::evals3_symmetric<float>(reinterpret_cast<const float*>(Vin), n_voxels);
            float* thetas = tira::cpu::evecs3spherical_symmetric<float>(reinterpret_cast<const float*>(Vin), lambdas, n_voxels);
            
            std::vector<glm::vec3> largest_v((stick || is_atv) ? n_voxels : 0.0f);           // largest eigenvector  (stick dir)
            std::vector<glm::vec3> middle_v(is_atv ? n_voxels : 0.0f);
            std::vector<glm::vec3> smallest_v(plate ? n_voxels : 0.0f);                    // smallest eigenvector (plate normal)

            for (size_t i = 0; i < n_voxels; ++i) {
                if (stick || is_atv) {
                    // Largest eigenvector is required for both ATV and TK stick voting
                    const float theta_large = thetas[i * 6 + 4];
                    const float phi_large   = thetas[i * 6 + 5];
                    largest_v[i] = tira::spherical_to_cartesian(theta_large, phi_large);
                }
                if (is_atv) {
                    // Middle eigenvector is required only for ATV
                    const float theta_mid   = thetas[i * 6 + 2];
                    const float phi_mid     = thetas[i * 6 + 3];
                    middle_v[i] = tira::spherical_to_cartesian(theta_mid, phi_mid);
                }
                if (plate) {
                    const float theta_small = thetas[i * 6 + 0];
                    const float phi_small   = thetas[i * 6 + 1];
                    smallest_v[i] = tira::spherical_to_cartesian(theta_small, phi_small);
                }
            }
            if (is_atv) {
                tensorvote3_atv(VT, lambdas, middle_v.data(), largest_v.data(), sigma.x, w, s0, s1, s2);
            }
            else {
                tensorvote_tk(VT, lambdas, stick ? largest_v.data() : nullptr, 
                            plate ? smallest_v.data() : nullptr,  sigma, power, w, s0, s1, s2, stick, plate, samples, ball);
            }
            delete[] lambdas;
            delete[] thetas;
        }
    }


    /**
     * The CUDA namespace runs everything on the GPU. Input and output pointers can be on either the host or device.
     * If pointers are located on the host, the data will be copied to the currently active CUDA device.
     * This region is only compiled when it's passed to nvcc.
     */
#ifdef __CUDACC__
    namespace cuda {
        
        /**
         * @brief Check if a pointer is located on the CUDA device. If out_attr is provided, fills it with the pointer attributes.
         * Treat unknown/unregistered as host.
         * 
         * @param ptr Pointer to check
         * @param out_attr Optional pointer that will be filled with the attributes of the pointer (if it's a CUDA pointer)
         * @return true if ptr is on device, false otherwise

         */
        inline bool _is_device(const void* ptr, cudaPointerAttributes* out_attr = nullptr) {
            if (!ptr) {
                if (out_attr) *out_attr = cudaPointerAttributes{};
                return false;
            }
            cudaPointerAttributes attr{};
            HANDLE_ERROR(cudaPointerGetAttributes(&attr, ptr));

            if (out_attr) *out_attr = attr;
            return attr.type == cudaMemoryTypeDevice;
        }

        /**
         * @brief Copy data between host and device. If dest is on device, copies from src to dest on the device. If on host, copies from src on device to dest on host.
         * 
         * @tparam Type data type used for the calculation
         * @param dest destination pointer (can be on host or device)
         * @param src source pointer (can be on host or device)
         * @param bytes number of bytes to copy
         */
        template <typename Type>
        inline void _copy_from_device(Type* dest, const Type* src, size_t bytes) {
            if (!dest || !src || bytes == 0) return;

            if (_is_device(dest)) {
                // dest is on device, src can be on host or device
                HANDLE_ERROR(cudaMemcpy(dest, src, bytes, cudaMemcpyDeviceToDevice));
            }
            else {
                // dest is on host, src must be on device
                HANDLE_ERROR(cudaMemcpy(dest, src, bytes, cudaMemcpyDeviceToHost));
            }
        }

        /**
         * @brief Ensure a device pointer for writing tensor vote results. If the input pointer is on the host, allocates a device buffer and sets dest_is_dev to false.
         *  If the input pointer is already on the device, returns it directly and sets dest_is_dev to true. Caller is responsible for copying data back to host if needed
         *  and freeing any allocated device memory.
         * 
         * @tparam Type data type used for the calculation
         * @param dest pointer to the output buffer, can be on host or device
         * @param bytes number of bytes needed for the output buffer
         * @param dev_out reference to a pointer that will be set to the allocated device buffer if dest is on host, or to dest if dest is already on device
         * @param dest_is_dev reference to a boolean that will be set to true if dest is on device, false if dest is on host
         * @return Type* pointer to the device buffer to be used for writing results, either the same as dest if it's already on device, or a newly allocated buffer if dest is on host
         */
        template <typename Type>
        inline Type* _dev_writeable(Type* dest, size_t bytes, Type*& dev_out, bool& dest_is_dev) {
            dev_out = nullptr;
            dest_is_dev = false;
            if (!dest || bytes == 0) return dest;

            dest_is_dev = _is_device(dest);
            if (dest_is_dev) return dest;

            Type* d = nullptr;
            HANDLE_ERROR(cudaMalloc(&d, bytes));
            dev_out = d;
            return d;
        }

        /**
         * @brief Ensure a device pointer for reading input data. If the input pointer is on the host, allocates a device buffer, copies the data to the device.
         * Sets dev_out to the device pointer.
         * Note: caller is responsible for freeing any allocated device memory in dev_out if src is on host.
         * 
         * @tparam Type data type used for the calculation
         * @param src pointer to the input buffer, can be on host or device
         * @param bytes number of bytes in the input buffer
         * @param dev_out reference to a pointer that will be set to the allocated device buffer if src is on host, or to src if src is already on device
         * @return const Type* pointer to the device buffer to be used for reading input data
         */
        template <typename Type>
        inline const Type* _dev_readonly(const Type* src, size_t bytes, Type*& dev_out) {
            dev_out = nullptr;
            if (!src || bytes == 0) return src;

            if (_is_device(src)) return src;

            Type* d = nullptr;
            HANDLE_ERROR(cudaMalloc(&d, bytes));
            HANDLE_ERROR(cudaMemcpy(d, src, bytes, cudaMemcpyHostToDevice));
            dev_out = d;
            return d;
        }


        // ------------- 2D Tensor Voting -------------

        struct DeviceNeighbors2D {
            Neighbor2D* d_ptr = nullptr;
            int count = 0;
        };

        static DeviceNeighbors2D _upload_neighbors2d(const std::vector<Neighbor2D>& NB) {
            DeviceNeighbors2D dn;
            dn.count = (int)NB.size();
            if (dn.count <= 0) return dn;

            const size_t bytes = (size_t)dn.count * sizeof(Neighbor2D);
            HANDLE_ERROR(cudaMalloc((void**)&dn.d_ptr, bytes));
            HANDLE_ERROR(cudaMemcpy(dn.d_ptr, NB.data(), bytes, cudaMemcpyHostToDevice));
            return dn;
        }

        static void _free_neighbors2d(DeviceNeighbors2D& dn) {
            if (dn.d_ptr) {
                HANDLE_ERROR(cudaFree(dn.d_ptr));
                dn.d_ptr = nullptr;
            }
            dn.count = 0;
        }

        /**
         * @brief Analytical Tensor Voting (ATV) CUDA kernel for 2D tensor voting.
         * Writes a symmetric 2x2 tensor to t_out as 4 floats per pixel.
         */
        template <typename Type>
        __global__ static void global_tensorvote_atv(Type* t_out, const Type* lambdas, const Type* thetas, Type sigma, int w,
            int s0, int s1) {

            const int x0 = (int)(blockDim.x * blockIdx.x + threadIdx.x);
            const int x1 = (int)(blockDim.y * blockIdx.y + threadIdx.y);
            if (x0 >= s0 || x1 >= s1) return;

            const unsigned idx = (unsigned)x0 * (unsigned)s1 * 4u + (unsigned)x1 * 4u;

            Type a, b, c;
            tira::atv_window<Type>(lambdas, thetas, sigma, w, s0, s1, x0, x1, a, b, c);

            t_out[idx + 0] = a;
            t_out[idx + 1] = b;
            t_out[idx + 2] = b;
            t_out[idx + 3] = c;
        }

        /**
         * @brief Launch the CUDA Analytical Tensor Voting (ATV) process using precomputed eigenpars.
         * 
         * @tparam Type data type used for the calculation
         * @param t_out pointer to the output array to be filled with the tensor voting result
         * @param lambdas pointer to the precomputed eigenvalues array
         * @param thetas pointer to the precomputed eigenangles array
         * @param sigma1 primary sigma to control the decay
         * @param w window size used for summing
         * @param shape0 size of the tensor field along the first (slow) dimension
         * @param shape1 size of the tensor field along the second (fast) dimension
         */
        template <typename Type>
        static void tensorvote_atv(Type* t_out, const Type* lambdas, const Type* thetas, Type sigma, const unsigned w,
            const unsigned s0, const unsigned s1) {

            const size_t n_pix = (size_t)s0 * (size_t)s1;
            const size_t out_bytes = sizeof(Type) * n_pix * 4u;
            const size_t eig_bytes = sizeof(Type) * n_pix * 2u;

            // Ensure device buffers
            Type* dev_out = nullptr;
            bool out_is_dev = false;
            Type* gpuOut = _dev_writeable<Type>(t_out, out_bytes, dev_out, out_is_dev);

            Type* dev_L = nullptr;
            Type* dev_T = nullptr;
            const Type* gpuLambdas = _dev_readonly<Type>(lambdas, eig_bytes, dev_L);
            const Type* gpuThetas = _dev_readonly<Type>(thetas, eig_bytes, dev_T);

            // Launch kernel
            dim3 threads(16, 16);
            dim3 blocks((unsigned)((s0 + threads.x - 1) / threads.x), (unsigned)((s1 + threads.y - 1) / threads.y));

            global_tensorvote_atv<Type><<<blocks, threads>>>(gpuOut, gpuLambdas, gpuThetas, sigma, (int)w, (int)s0, (int)s1);
            HANDLE_ERROR(cudaDeviceSynchronize());

            // Copy back to host if needed
            if (!out_is_dev) {
                _copy_from_device<Type>(t_out, gpuOut, out_bytes);
                HANDLE_ERROR(cudaDeviceSynchronize());
            }

            // NOTE: Some variables are not freed (gpuOut, gpuLambdas, gpuThetas) because they're not always owned. 
            // They get freed later in the outer tensorvote().

            // Free temporaries
            if (dev_out) { HANDLE_ERROR(cudaFree(dev_out)); dev_out = nullptr;  }
            if (dev_L)   { HANDLE_ERROR(cudaFree(dev_L));   dev_L = nullptr;    }
            if (dev_T)   { HANDLE_ERROR(cudaFree(dev_T));   dev_T = nullptr;    }
        }
        
        /**
         * @brief Tensor Kernel (TK) voting CUDA kernel.
         */
        template <typename Type>
        __global__ static void global_tensorvote_tk(Type* t_out, const Type* lambdas, const Type* thetas, const Neighbor2D* nb, Type sigma1, Type sigma2, unsigned power,
            int w, int s0, int s1, bool stick, bool plate, unsigned samples, int nb_count) {

            const int x0 = (int)(blockDim.x * blockIdx.x + threadIdx.x);
            const int x1 = (int)(blockDim.y * blockIdx.y + threadIdx.y);
            if (x0 >= s0 || x1 >= s1) return;

            const unsigned idx = (unsigned)x0 * (unsigned)s1 * 4u + (unsigned)x1 * 4u;

            if (!stick && !plate) {
                t_out[idx + 0] = Type(0);
                t_out[idx + 1] = Type(0);
                t_out[idx + 2] = Type(0);
                t_out[idx + 3] = Type(0);
                return;
            }

            Type out_a = Type(0), out_b = Type(0), out_c = Type(0);
            Type a, b, c;
            
            if (stick) {
                tira::tk_stick_window<Type>(lambdas, thetas, nb, sigma1, sigma2, power, w, s0, s1, x0, x1, a, b, c, nb_count);
                out_a += a; out_b += b; out_c += c;
            }

            if (plate && samples > 0) {
                tira::tk_plate_window<Type>(lambdas, nb, sigma1, sigma2, power, w, s0, s1, x0, x1, a, b, c, nb_count, samples);
                out_a += a; out_b += b; out_c += c;
            }

            t_out[idx + 0] = out_a;
            t_out[idx + 1] = out_b;
            t_out[idx + 2] = out_b;
            t_out[idx + 3] = out_c;
        }
        
        /**
         * @brief Launch the CUDA Tensor Kernel (TK) voting process using precomputed eigenpars.
         * 
         * @tparam Type data type used for the calculation
         * @param t_out pointer to the output array to be filled with the tensor voting result
         * @param lambdas pointer to the precomputed eigenvalues array
         * @param thetas pointer to the precomputed eigenangles array
         * @param sigma1 primary sigma (orthogonal channel)
         * @param sigma2 secondary sigma (parallel channel)
         * @param power refinement term exponent
         * @param w window size used for summing
         * @param shape0 size of the tensor field along the first (slow) dimension
         * @param shape1 size of the tensor field along the second (fast) dimension
         * @param stick boolean flag specifying calculation of the stick tensor vote
         * @param plate boolean flag specifying calculation of the plate tensor vote
         * @param samples number of stick tensor samples used for numerical integration of plate votes (only used if plate is true)
         */
        template <typename Type>
        static void tensorvote_tk(Type* t_out, const Type* lambdas, const Type* thetas, Type sigma1, Type sigma2, unsigned power, const unsigned w, 
            const unsigned shape0, const unsigned shape1, const bool stick = true, const bool plate = true, const unsigned samples = 10) {

            const size_t n_pix = (size_t)shape0 * (size_t)shape1;
            const size_t out_bytes = sizeof(Type) * n_pix * 4u;
            const size_t eig_bytes = sizeof(Type) * n_pix * 2u;

            // Ensure device buffers
            Type* dev_out = nullptr;
            bool out_is_dev = false;
            Type* gpuOut = _dev_writeable<Type>(t_out, out_bytes, dev_out, out_is_dev);

            Type* dev_L = nullptr;
            Type* dev_T = nullptr;
            const Type* gpuLambdas = _dev_readonly<Type>(lambdas, eig_bytes, dev_L);
            const Type* gpuThetas = _dev_readonly<Type>(thetas, eig_bytes, dev_T);
            
            // Build and upload neighbor list for TK voting
            DeviceNeighbors2D dn;
            const Neighbor2D* d_nb = nullptr;
            int nb_count = 0;

            const bool use_plate = plate && (samples > 0);
            if (stick || use_plate) {
                std::vector<Neighbor2D> hostNB = cpu::build_neighbors2d((int)w, (float)sigma1, (float)sigma2, power, samples, stick, use_plate);
                dn = _upload_neighbors2d(hostNB);
                d_nb = dn.d_ptr;
                nb_count = dn.count;
            }

            // Launch kernels
            dim3 threads(16, 16);
            dim3 blocks((unsigned)((shape0 + threads.x - 1) / threads.x), (unsigned)((shape1 + threads.y - 1) / threads.y));

            global_tensorvote_tk<Type><<<blocks, threads>>>(gpuOut, gpuLambdas, gpuThetas, d_nb, sigma1, sigma2, power, 
                (int)w, (int)shape0, (int)shape1, stick, plate, samples, nb_count);
            HANDLE_ERROR(cudaDeviceSynchronize());

            // Copy back to host if needed
            if (!out_is_dev) {
                _copy_from_device<Type>(t_out, gpuOut, out_bytes);
                HANDLE_ERROR(cudaDeviceSynchronize());
            }

            // NOTE: Some variables are not freed (gpuOut, gpuLambdas, gpuThetas) because they're not always owned. 
            // They get freed later in the outer tensorvote().


            // Free temporaries
            if (dev_out) { HANDLE_ERROR(cudaFree(dev_out)); dev_out = nullptr; }
            if (dev_L) { HANDLE_ERROR(cudaFree(dev_L)); dev_L = nullptr; }
            if (dev_T) { HANDLE_ERROR(cudaFree(dev_T)); dev_T = nullptr; }
            _free_neighbors2d(dn);
        }

        /**
         * @brief 2D tensor voting entry point for CUDA. 
         * Computes eigenpars then dispatches to TK or ATV voting kernels. Input and output can be on host or device.
         * 
         * @tparam Type data type used for the calculation
         * @param t_out is a pointer to the array to be filled with the tensor voting result
         * @param t_in  is a pointer to the input array of 2D tensors, stored in row-major order as (a,b,c) for each tensor [[a, b], [b, c]]
         * @param sigma1 primary sigma (orthogonal channel)
         * @param sigma2 secondary sigma (lateral channel), only used for TK voting
         * @param power refinement term exponent, only used for TK voting
         * @param w window size used for summing (normally about 6x sigma)
         * @param shape0 size of the tensor field along the first (slow) dimension
         * @param shape1 size of the tensor field along the second (fast) dimension
         * @param stick is a boolean flag specifying calculation of the stick tensor vote
         * @param plate is a boolean flag specifying calculation of the plate tensor vote
         * @param samples number of stick tensor samples used for numerical integration 
         * @param is_atv a boolean flag specifying whether to use the ATV or TK voting method
         * @param debug a boolean flag to print debug information about the voting process
         */
        template <typename Type>
        static void tensorvote(Type* t_out, const Type* t_in, const Type sigma1, const Type sigma2, const int power, const unsigned w,
            const unsigned shape0, const unsigned shape1,
            const bool stick = true, const bool plate = true, const unsigned samples = 10, const bool is_atv = false, const bool debug = false) {

            int device = 0;
            HANDLE_ERROR(cudaGetDevice(&device));

            Type* lambdas = tira::cuda::evals2_symmetric(t_in, shape0 * shape1, device);
            Type* thetas = tira::cuda::evecs2polar_symmetric(t_in, lambdas, shape0 * shape1, device);

            if (is_atv)
                tensorvote_atv<Type>(t_out, lambdas, thetas, sigma1, w, shape0, shape1);
            else {
                tensorvote_tk<Type>(t_out, lambdas, thetas, sigma1, sigma2, power, w, shape0, shape1, stick, plate, samples);
            }

            // Free eigenpair buffers
            const bool L_is_dev = _is_device(lambdas);
            const bool T_is_dev = _is_device(thetas);

            if (L_is_dev) HANDLE_ERROR(cudaFree(lambdas));
            else delete[] lambdas;

            if (T_is_dev) HANDLE_ERROR(cudaFree(thetas));
            else delete[] thetas;
        }


        /**
         * @brief TK voting with a pre-built host neighbor table (skips cpu::build_neighbors2d).
         *
         * Uploads host_nb directly to device without rebuilding the table from sigma/power.
         * Use this when the neighbor table has been constructed externally (e.g. via numpy)
         * to avoid the O(w^2 * N) scalar C++ build loop on the host.
         */
        template <typename Type>
        static void tensorvote_prebuilt(
            Type* t_out, const Type* t_in,
            const Neighbor2D* host_nb, int nb_count,
            const Type sigma1, const Type sigma2, const int power, const unsigned w,
            const unsigned shape0, const unsigned shape1,
            const bool stick = true, const bool plate = true, const unsigned samples = 10)
        {
            const size_t n_pix     = (size_t)shape0 * (size_t)shape1;
            const size_t out_bytes = sizeof(Type) * n_pix * 4u;
            const size_t eig_bytes = sizeof(Type) * n_pix * 2u;

            int device = 0;
            HANDLE_ERROR(cudaGetDevice(&device));

            // Eigendecomposition on GPU
            Type* lambdas = tira::cuda::evals2_symmetric(t_in, n_pix, device);
            Type* thetas  = tira::cuda::evecs2polar_symmetric(t_in, lambdas, n_pix, device);

            // Output buffer
            Type* dev_out = nullptr;
            bool  out_is_dev = false;
            Type* gpuOut = _dev_writeable<Type>(t_out, out_bytes, dev_out, out_is_dev);

            // Eigenpair buffers (already on device from evals2/evecs2)
            Type* dev_L = nullptr;
            Type* dev_T = nullptr;
            const Type* gpuLambdas = _dev_readonly<Type>(lambdas, eig_bytes, dev_L);
            const Type* gpuThetas  = _dev_readonly<Type>(thetas,  eig_bytes, dev_T);

            // Upload pre-built neighbor table
            DeviceNeighbors2D dn;
            dn.count = 0;
            dn.d_ptr = nullptr;
            const Neighbor2D* d_nb = nullptr;
            if (nb_count > 0 && host_nb) {
                const size_t nb_bytes_sz = (size_t)nb_count * sizeof(Neighbor2D);
                HANDLE_ERROR(cudaMalloc((void**)&dn.d_ptr, nb_bytes_sz));
                HANDLE_ERROR(cudaMemcpy(dn.d_ptr, host_nb, nb_bytes_sz, cudaMemcpyHostToDevice));
                dn.count = nb_count;
                d_nb     = dn.d_ptr;
            }

            dim3 threads(16, 16);
            dim3 blocks((unsigned)((shape0 + threads.x - 1) / threads.x),
                        (unsigned)((shape1 + threads.y - 1) / threads.y));

            global_tensorvote_tk<Type><<<blocks, threads>>>(
                gpuOut, gpuLambdas, gpuThetas, d_nb,
                sigma1, sigma2, (unsigned)power,
                (int)w, (int)shape0, (int)shape1,
                stick, plate, samples, nb_count);
            HANDLE_ERROR(cudaDeviceSynchronize());

            if (!out_is_dev) {
                _copy_from_device<Type>(t_out, gpuOut, out_bytes);
                HANDLE_ERROR(cudaDeviceSynchronize());
            }

            // Free temporaries
            if (dev_out) { HANDLE_ERROR(cudaFree(dev_out)); dev_out = nullptr; }
            if (dev_L)   { HANDLE_ERROR(cudaFree(dev_L));   dev_L   = nullptr; }
            if (dev_T)   { HANDLE_ERROR(cudaFree(dev_T));   dev_T   = nullptr; }
            _free_neighbors2d(dn);

            const bool L_is_dev = _is_device(lambdas);
            const bool T_is_dev = _is_device(thetas);
            if (L_is_dev) HANDLE_ERROR(cudaFree(lambdas)); else delete[] lambdas;
            if (T_is_dev) HANDLE_ERROR(cudaFree(thetas));  else delete[] thetas;
        }


		// ------------- 3D Tensor Voting -------------

        struct DeviceNeighbor3D {
            int du, dv, dw;      // x2 (u), x1 (v), x0 (w) offsets
            float3 d;            // normalized direction
            float c1, c2;        // exp(-l2/s1^2), exp(-l2/s2^2)
        };

        __constant__ DeviceNeighbor3D d_neighbors_const[TV3_MAX_CONST_NB];

        // Convert Neighbor3D to DeviceNeighbor3D
        static inline DeviceNeighbor3D convertNeighbor3D(const Neighbor3D& n) {
            DeviceNeighbor3D nc;
            nc.du = n.du;   nc.dv = n.dv;   nc.dw = n.dw;
            nc.d = make_float3(n.d.x, n.d.y, n.d.z);
            nc.c1 = n.c1;   nc.c2 = n.c2;
            return nc;
        }

        struct DeviceNeighbors {
            DeviceNeighbor3D* d_ptr = nullptr;           // null -> use constant memory
            int count = 0;
            bool used_const = false;
        };

        // Host helper: upload neighbor table to constant or global memory
        static DeviceNeighbors upload_neighbors(const std::vector<Neighbor3D>& NB) {
            DeviceNeighbors dn;
            dn.count = (int)NB.size();

            std::vector<DeviceNeighbor3D> host(NB.size());
            for (size_t i = 0; i < NB.size(); ++i) host[i] = convertNeighbor3D(NB[i]);
            const size_t host_bytes = host.size() * sizeof(DeviceNeighbor3D);
            // Upload to constant memory if it fits, otherwise to global memory
            if (host_bytes <= sizeof(d_neighbors_const)) {
                HANDLE_ERROR(cudaMemcpyToSymbol(d_neighbors_const, host.data(), host_bytes, 0, cudaMemcpyHostToDevice));
                dn.used_const = true;
                dn.d_ptr = nullptr;
            }
            else {
                HANDLE_ERROR(cudaMalloc(&dn.d_ptr, host_bytes));
                HANDLE_ERROR(cudaMemcpy(dn.d_ptr, host.data(), host_bytes, cudaMemcpyHostToDevice));
                dn.used_const = false;
            }
            return dn;
        }

        static void free_neighbors(DeviceNeighbors& dn) {
            if (!dn.used_const && dn.d_ptr) {
                HANDLE_ERROR(cudaFree(dn.d_ptr));
                dn.d_ptr = nullptr;
            }
            dn.count = 0;
            dn.used_const = false;
        }

        __device__ __forceinline__ float3 cross3(const float3 a, const float3 b) {
            return make_float3(a.y*b.z - a.z*b.y, a.z*b.x - a.x*b.z, a.x*b.y - a.y*b.x);
        }

        __device__ __forceinline__ float3 normalize3(const float3 a) {
            const float len2 = a.x*a.x + a.y*a.y + a.z*a.z;
            if (len2 <= 0.0f) return make_float3(0.0f, 0.0f, 0.0f);
            const float inv = rsqrtf(len2);
            return make_float3(a.x * inv, a.y * inv, a.z * inv);
        }

        __global__ static void spherical_to_cart3_kernel(float* Qout, const float* V6, bool evec_largest, size_t N) {
            size_t i = blockIdx.x * blockDim.x + threadIdx.x;
            if (i >= N) return;

            float theta, phi;
            // Stick vote uses the largest eigenvector (evec2)
            if (evec_largest) {
                theta = V6[i * 6 + 4];
                phi   = V6[i * 6 + 5];
            }
            // Plate vote uses the smallest eigenvector (evec0)
            else {
                theta = V6[i * 6 + 0];
                phi   = V6[i * 6 + 1];
            }

			glm::vec3 q = spherical_to_cartesian(theta, phi);

            Qout[i * 3 + 0] = q.x;
            Qout[i * 3 + 1] = q.y;
            Qout[i * 3 + 2] = q.z;
        }

        __global__ static void global_stickvote3(glm::mat3* VT, const float* L, const float* V2, const DeviceNeighbor3D* d_neighbors_glob,
            int nb_count, int usedConst, unsigned int power, float norm, int s0, int s1, int s2) {

            const int x2 = blockDim.x * blockIdx.x + threadIdx.x;
            const int x1 = blockDim.y * blockIdx.y + threadIdx.y;
            const int x0 = blockDim.z * blockIdx.z + threadIdx.z;
            if (x0 >= s0 || x1 >= s1 || x2 >= s2)
                return;
            const unsigned base_r = (unsigned)x0 * (unsigned)s1 * (unsigned)s2 + (unsigned)x1 * (unsigned)s2 + (unsigned)x2;

            // Accumulator for the receiver voxel (symmetric 3x3 matrix)
            float m00 = 0.0f, m01 = 0.0f, m02 = 0.0f;
            float m11 = 0.0f, m12 = 0.0f, m22 = 0.0f;

            // Loop over neighbors
            for (int k = 0; k < nb_count; ++k) {
                const DeviceNeighbor3D& nb = (usedConst ? d_neighbors_const[k] : d_neighbors_glob[k]);

                const int r0 = x0 + nb.dw;
                const int r1 = x1 + nb.dv;
                const int r2 = x2 + nb.du;
                if ((unsigned)r0 >= (unsigned)s0 || (unsigned)r1 >= (unsigned)s1 || (unsigned)r2 >= (unsigned)s2)
                    continue;   // out of bounds

                const unsigned base_voter = (unsigned)r0 * (unsigned)s1 * (unsigned)s2 + (unsigned)r1 * (unsigned)s2 + (unsigned)r2;
                const unsigned b3 = base_voter * 3u;

                // Read eigenvalues at vote (only l1 and l2)
                const float l1 = L[b3 + 1u];
                const float l2 = L[b3 + 2u];
                const float scale = copysignf(fabsf(l2) - fabsf(l1), l2);
                
                // Eigenvector at voter in spherical angles
                const glm::vec3 q(V2[b3 + 0u], V2[b3 + 1u], V2[b3 + 2u]);
                
                stickvote3_accumulate_kernel(m00, m01, m02, m11, m12, m22,
					nb.d, nb.c1, nb.c2, q, power, scale);
            }

            // Write back to VT
            VT[base_r][0][0] += norm * m00; VT[base_r][0][1] += norm * m01; VT[base_r][0][2] += norm * m02;
            VT[base_r][1][0] += norm * m01; VT[base_r][1][1] += norm * m11; VT[base_r][1][2] += norm * m12;
            VT[base_r][2][0] += norm * m02; VT[base_r][2][1] += norm * m12; VT[base_r][2][2] += norm * m22;
        }

        __device__ static inline void plate3_numerical_device(float& m00, float& m01, float& m02, float& m11, float& m12, float& m22,
            const float3 dn, const float c1, const float c2, unsigned power, const float3 evec0, float scale, const unsigned samples) {
            // A zero-vector has no orientation and cannot vote
            const float evec_len2 = evec0.x * evec0.x + evec0.y * evec0.y + evec0.z * evec0.z;
            if (samples == 0u || !(evec_len2 > TV_EPSILON)) return;

            const float invnorm = rsqrtf(evec_len2);
            const float3 n = make_float3(evec0.x * invnorm, evec0.y * invnorm, evec0.z * invnorm);

            const float3 a = (fabsf(n.z) < 0.999f) ? make_float3(0.0f,0.0f,1.0f) : make_float3(1.0f,0.0f,0.0f);
            const float3 u = normalize3(cross3(a, n));
            const float3 v = cross3(n, u);

            const float dbeta = float(TV_PI) / float(samples);
            float v00 = 0.0f, v01 = 0.0f, v02 = 0.0f;
            float v11 = 0.0f, v12 = 0.0f, v22 = 0.0f;

            for (unsigned i = 0; i < samples; ++i) {
                const float beta = dbeta * float(i);
                float sb, cb;
                sincosf(beta, &sb, &cb);

                const float3 q = make_float3(cb*u.x + sb*v.x, cb*u.y + sb*v.y, cb*u.z + sb*v.z);
                stickvote3_accumulate_kernel(v00, v01, v02, v11, v12, v22, dn, c1, c2, q, power, 1.0f);
            }
            const float scale_w = scale * dbeta;   // dbeta = TV_PI / samples
            m00 += scale_w * v00; m01 += scale_w * v01; m02 += scale_w * v02;
            m11 += scale_w * v11; m12 += scale_w * v12; m22 += scale_w * v22;
        }

        __global__ static void global_platevote3(glm::mat3* VT, const float* L, const float* Q_small, const DeviceNeighbor3D* d_neigbors_glob,
            int nb_count, int usedConst, unsigned int power, float norm, int s0, int s1, int s2, unsigned samples, double K0_d, double K1_d) {
            int x2 = blockDim.x * blockIdx.x + threadIdx.x;
            int x1 = blockDim.y * blockIdx.y + threadIdx.y;
            int x0 = blockDim.z * blockIdx.z + threadIdx.z;
            if (x0 >= s0 || x1 >= s1 || x2 >= s2)
                return;

            const unsigned base_r = (unsigned)x0 * (unsigned)s1 * (unsigned)s2 + (unsigned)x1 * (unsigned)s2 + (unsigned)x2;

            // Accumulator for the receiver voxel (symmetric 3x3 matrix)
            float m00 = 0.0f, m01 = 0.0f, m02 = 0.0f;
            float m11 = 0.0f, m12 = 0.0f, m22 = 0.0f;

            // Loop over neighbors
            for (int k = 0; k < nb_count; ++k) {
                const DeviceNeighbor3D& nb = (usedConst ? d_neighbors_const[k] : d_neigbors_glob[k]);
                const int r0 = x0 + nb.dw;
                const int r1 = x1 + nb.dv;
                const int r2 = x2 + nb.du;
                if ((unsigned)r0 >= (unsigned)s0 || (unsigned)r1 >= (unsigned)s1 || (unsigned)r2 >= (unsigned)s2) continue;   // out of bounds
                const unsigned base_voter = (unsigned)r0 * (unsigned)s1 * (unsigned)s2 + (unsigned)r1 * (unsigned)s2 + (unsigned)r2;
                const unsigned b3 = base_voter * 3u;

                // Read eigenvalues at vote (only l0 and l1 for plate)
                const float l0 = L[b3 + 0u];
                const float l1 = L[b3 + 1u];
                float scale = copysignf(fabsf(l1) - fabsf(l0), l1);

                // Eigenvector at voter in spherical angles
                const float3 evec0 = make_float3(Q_small[b3 + 0u], Q_small[b3 + 1u], Q_small[b3 + 2u]);

                // Closed form (samples == 0) or numerical integration (power + 2 samples are exact)
                if (samples == 0)
                    platevote3_accumulate_kernel(m00, m01, m02, m11, m12, m22,
                        nb.d, nb.c1, nb.c2, evec0, power, scale, K0_d, K1_d);
                else
                    plate3_numerical_device(m00, m01, m02, m11, m12, m22,
                        nb.d, nb.c1, nb.c2, power, evec0, scale, samples);
            }
            // Write back to VT
            VT[base_r][0][0] += norm * m00; VT[base_r][0][1] += norm * m01; VT[base_r][0][2] += norm * m02;
            VT[base_r][1][0] += norm * m01; VT[base_r][1][1] += norm * m11; VT[base_r][1][2] += norm * m12;
            VT[base_r][2][0] += norm * m02; VT[base_r][2][1] += norm * m12; VT[base_r][2][2] += norm * m22;
        }

        __global__ static void global_ballvote3(glm::mat3* VT, const float* L, const DeviceNeighbor3D* d_neighbors_glob,
            int nb_count, int usedConst, unsigned int power, float norm, int s0, int s1, int s2, float b1, float b2) {

            const int x2 = blockDim.x * blockIdx.x + threadIdx.x;
            const int x1 = blockDim.y * blockIdx.y + threadIdx.y;
            const int x0 = blockDim.z * blockIdx.z + threadIdx.z;
            if (x0 >= s0 || x1 >= s1 || x2 >= s2)
                return;
            const unsigned base_r = (unsigned)x0 * (unsigned)s1 * (unsigned)s2 + (unsigned)x1 * (unsigned)s2 + (unsigned)x2;

            // Accumulator for the receiver voxel (symmetric 3x3 matrix)
            float m00 = 0.0f, m01 = 0.0f, m02 = 0.0f;
            float m11 = 0.0f, m12 = 0.0f, m22 = 0.0f;

            // Loop over neighbors
            for (int k = 0; k < nb_count; ++k) {
                const DeviceNeighbor3D& nb = (usedConst ? d_neighbors_const[k] : d_neighbors_glob[k]);

                const int r0 = x0 + nb.dw;
                const int r1 = x1 + nb.dv;
                const int r2 = x2 + nb.du;
                if ((unsigned)r0 >= (unsigned)s0 || (unsigned)r1 >= (unsigned)s1 || (unsigned)r2 >= (unsigned)s2)
                    continue;   // out of bounds

                // Smallest eigenvalue at the voter, with its sign
                const unsigned base_voter = (unsigned)r0 * (unsigned)s1 * (unsigned)s2 + (unsigned)r1 * (unsigned)s2 + (unsigned)r2;
                const float l0 = L[base_voter * 3u];

                ballvote3_accumulate_kernel(m00, m01, m02, m11, m12, m22,
                    nb.d, nb.c1, nb.c2, power, l0, b1, b2);
            }

            // Write back to VT
            VT[base_r][0][0] += norm * m00; VT[base_r][0][1] += norm * m01; VT[base_r][0][2] += norm * m02;
            VT[base_r][1][0] += norm * m01; VT[base_r][1][1] += norm * m11; VT[base_r][1][2] += norm * m12;
            VT[base_r][2][0] += norm * m02; VT[base_r][2][1] += norm * m12; VT[base_r][2][2] += norm * m22;
        }

        /**
         * @brief 3D Analytical Tensor Voting (ATV) CUDA kernel.
         * Writes one symmetric 3x3 tensor per voxel.
         * Uses precomputed eigenvalues (L) and the smallest/largest eigenvectors (Q_small/Q_large).
         */
        __global__ static void global_tensorvote3_atv(glm::mat3* VT, const float* L, const float* V1, const float* V2,
            float sigma, int w, int s0, int s1, int s2) {

            const int x2 = (int)(blockDim.x * blockIdx.x + threadIdx.x);
            const int x1 = (int)(blockDim.y * blockIdx.y + threadIdx.y);
            const int x0 = (int)(blockDim.z * blockIdx.z + threadIdx.z);
            if (x0 >= s0 || x1 >= s1 || x2 >= s2) return;

            const unsigned base_recv = (unsigned)x0 * (unsigned)s1 * (unsigned)s2 + (unsigned)x1 * (unsigned)s2 + (unsigned)x2;

            float m00 = 0.0f, m01 = 0.0f, m02 = 0.0f;
            float m11 = 0.0f, m12 = 0.0f, m22 = 0.0f;

            const int hw = w / 2;
            for (int dz = -hw; dz <= hw; ++dz) {
                const int r0 = x0 + dz;
                if ((unsigned)r0 >= (unsigned)s0) continue;

                for (int dy = -hw; dy <= hw; ++dy) {
                    const int r1 = x1 + dy;
                    if ((unsigned)r1 >= (unsigned)s1) continue;

                    for (int dx = -hw; dx <= hw; ++dx) {
                        const int r2 = x2 + dx;
                        if ((unsigned)r2 >= (unsigned)s2) continue;

                        const unsigned idx = (unsigned)r0 * (unsigned)s1 * (unsigned)s2 + (unsigned)r1 * (unsigned)s2 + (unsigned)r2;
                        const unsigned i3 = idx * 3u;
                        const float l0 = L[i3 + 0u];
                        const float l1 = L[i3 + 1u];
                        const float l2 = L[i3 + 2u];
                        
                        const glm::vec3 e1(V1[i3 + 0u], V1[i3 + 1u], V1[i3 + 2u]);      // middle eigenvector
                        const glm::vec3 e2(V2[i3 + 0u], V2[i3 + 1u], V2[i3 + 2u]);      // largest  eigenvector

                        float Va, Vb, Vc, Vd, Ve, Vf;
                        tira::atv<float>(l0, l1, l2, e1, e2, (float)dx, (float)dy, (float)dz, sigma,
                            Va, Vb, Vc, Vd, Ve, Vf);

                        m00 += Va; m01 += Vb; m11 += Vc;
                        m02 += Vd; m12 += Ve; m22 += Vf;
                    }
                }
            }

            glm::mat3 Receiver;
            Receiver[0][0] = m00; Receiver[0][1] = m01; Receiver[0][2] = m02;
            Receiver[1][0] = m01; Receiver[1][1] = m11; Receiver[1][2] = m12;
            Receiver[2][0] = m02; Receiver[2][1] = m12; Receiver[2][2] = m22;

            VT[base_recv] = Receiver;
        }

        // -------------------- 3D CUDA dispatch (TK vs ATV) --------------------

        static void _tensorvote3_atv(float* output_field, const float* lambdas, const float* evec1, const float* evec2, 
            unsigned int s0, unsigned int s1, unsigned int s2, float sigma, unsigned int w) {

            const size_t n_voxels = (size_t)s0 * (size_t)s1 * (size_t)s2;
            const size_t out_bytes = sizeof(glm::mat3) * n_voxels;
            const size_t vec3_bytes = sizeof(float) * n_voxels * 3;

            // Inputs
            float* dev_L = nullptr;
            float* dev_V1 = nullptr;
            float* dev_V2 = nullptr;

            const float* gpuL  = _dev_readonly<float>(lambdas, vec3_bytes, dev_L);
            const float* gpuV1 = _dev_readonly<float>(evec1, vec3_bytes, dev_V1);
            const float* gpuV2 = _dev_readonly<float>(evec2, vec3_bytes, dev_V2);

            // Output buffer
            bool out_is_dev = false;
            glm::mat3* dev_out = nullptr;
            glm::mat3* out_mat = (glm::mat3*)output_field;
            glm::mat3* gpuOut = _dev_writeable(out_mat, out_bytes, dev_out, out_is_dev);
            HANDLE_ERROR(cudaMemset(gpuOut, 0, out_bytes));

            // Launch
            dim3 threads(32, 4, 2);
            dim3 blocks(
                (unsigned)((s2 + threads.x - 1) / threads.x),
                (unsigned)((s1 + threads.y - 1) / threads.y),
                (unsigned)((s0 + threads.z - 1) / threads.z)
            );

            global_tensorvote3_atv<<<blocks, threads>>>(gpuOut, gpuL, gpuV1, gpuV2, sigma, (int)w, (int)s0, (int)s1, (int)s2);
            HANDLE_ERROR(cudaDeviceSynchronize());

            // Copy back to host if needed
            if (!out_is_dev) {
                _copy_from_device<glm::mat3>(out_mat, gpuOut, out_bytes);
                HANDLE_ERROR(cudaFree(dev_out));
            }

            // Free temporaries
            if (dev_L)  HANDLE_ERROR(cudaFree(dev_L)); 
            if (dev_V1) HANDLE_ERROR(cudaFree(dev_V1));
            if (dev_V2) HANDLE_ERROR(cudaFree(dev_V2));
        }

        static void _tensorvote3_tk(float* output_field, const float* lambdas, const float* evec2, const float* evec0, 
            unsigned int s0, unsigned int s1, unsigned int s2, float sigma1, float sigma2, unsigned int power, unsigned int w,
            bool STICK, bool PLATE, unsigned samples, bool BALL = true) {

            if (samples == TV3_SAMPLES_AUTO) samples = power + 2;       // exact for whole-number powers

            const size_t n_voxels = (size_t)s0 * (size_t)s1 * (size_t)s2;
            const size_t out_bytes = sizeof(glm::mat3) * n_voxels;
            const size_t vec3_bytes = sizeof(float) * n_voxels * 3u;

            // Inputs
            float* dev_L = nullptr;
            float* dev_V0 = nullptr;
            float* dev_V2 = nullptr;
            const float* gpuL = _dev_readonly<float>(lambdas, vec3_bytes, dev_L);
            const float* gpuV2 = STICK ? _dev_readonly<float>(evec2, vec3_bytes, dev_V2) : nullptr;
            const float* gpuV0 = PLATE ? _dev_readonly<float>(evec0, vec3_bytes, dev_V0) : nullptr;

            // Output buffer (kernels use +=, so zero-initialize)
            bool out_is_dev = false;
            glm::mat3* dev_out = nullptr;
            glm::mat3* out_mat = (glm::mat3*)output_field;
            glm::mat3* gpuOut = _dev_writeable(out_mat, out_bytes, dev_out, out_is_dev);
            HANDLE_ERROR(cudaMemset(gpuOut, 0, out_bytes));

            const float sticknorm = 1.0f / sticknorm3(sigma1, sigma2, power);
            const float platenorm = (2.0f / (float)TV_PI) * sticknorm;

            // Build/upload neighbor table for TK voting
            const glm::vec2 sig(sigma1, sigma2);
            std::vector<Neighbor3D> NB = cpu::build_neighbors3d((int)w, sig);
            DeviceNeighbors d_nb = upload_neighbors(NB);

            // CUDA grid
            dim3 threads(32, 4, 2);
            dim3 blocks(
                (unsigned)((s2 + threads.x - 1) / threads.x),
                (unsigned)((s1 + threads.y - 1) / threads.y),
                (unsigned)((s0 + threads.z - 1) / threads.z)
            );
            
            if (STICK) {
                global_stickvote3<<<blocks, threads>>>(gpuOut, gpuL, gpuV2, d_nb.d_ptr, d_nb.count, d_nb.used_const ? 1 : 0,
                    power, sticknorm, (int)s0, (int)s1, (int)s2);
            }
            if (PLATE) {
                double K0 = 0.0, K1 = 0.0;
                // Analytical plate constants
                if (samples == 0) {
                    const double p_d = static_cast<double>(power);
                    K0 = boost::math::beta(0.5, p_d + 1.5);
                    K1 = boost::math::beta(0.5, p_d + 0.5);
                }
                global_platevote3<<<blocks, threads>>>(gpuOut, gpuL, gpuV0, d_nb.d_ptr, d_nb.count, d_nb.used_const ? 1 : 0,
                    power, platenorm, (int)s0, (int)s1, (int)s2, samples, K0, K1);
            }
            if (BALL) {
                // Ball constants
                const float b1 = 3.0f * sphere_integral3<float>(power) / float(2 * (2 * power + 3));
                const float b2 = 3.0f / (float(2 * power + 1) * float(2 * power + 3));
                global_ballvote3<<<blocks, threads>>>(gpuOut, gpuL, d_nb.d_ptr, d_nb.count, d_nb.used_const ? 1 : 0,
                    power, sticknorm, (int)s0, (int)s1, (int)s2, b1, b2);
            }
            HANDLE_ERROR(cudaDeviceSynchronize());

            // Copy back to host if needed
            if (!out_is_dev) {
                _copy_from_device<glm::mat3>(out_mat, gpuOut, out_bytes);
                HANDLE_ERROR(cudaDeviceSynchronize());
            }

            // Free temporaries
            if (dev_out) {HANDLE_ERROR(cudaFree(dev_out));}
            if (dev_L)  HANDLE_ERROR(cudaFree(dev_L)); 
            if (dev_V2) HANDLE_ERROR(cudaFree(dev_V2));
            if (dev_V0) HANDLE_ERROR(cudaFree(dev_V0));
            free_neighbors(d_nb);
        }

        /**
         * @brief 3D tensor voting entry point for CUDA.
         * If lambdas_in is provided, it is treated as the precomputed eigenvalues array (3 floats per voxel).
         * Otherwise eigenvalues are computed from input_field on CPU as a fallback.
         * stick, plate and ball select which votes are included. They have no effect when is_atv is true.
         */
        template <typename Type>
        static void tensorvote3(const Type* input_field, Type* output_field, unsigned int s0, unsigned int s1, unsigned int s2, 
            float sigma, float sigma2, unsigned int w, unsigned int power, int device, bool stick, bool plate, unsigned samples, bool is_atv,
            bool ball = true) {

            HANDLE_ERROR(cudaSetDevice(device));

            const size_t n_voxels = (size_t)s0 * (size_t)s1 * (size_t)s2;

            Type* lambdas = tira::cuda::evals3_symmetric<Type>(input_field, n_voxels, device);
            Type* thetas  = tira::cuda::evecs3spherical_symmetric<Type>(input_field, lambdas, n_voxels, device);

            Type* largest_v  = (stick || is_atv) ? new Type[n_voxels * 3] : nullptr;
            Type* middle_v   = is_atv ? new Type[n_voxels * 3] : nullptr;
            Type* smallest_v = plate ? new Type[n_voxels * 3] : nullptr;

            for (size_t i = 0; i < n_voxels; ++i) {
                if (stick || is_atv) {
                    // Largest eigenvector is required for both ATV and TK stick voting
                    const Type theta_large = thetas[i * 6 + 4];
                    const Type phi_large   = thetas[i * 6 + 5];
                    glm::vec3 v2 = tira::spherical_to_cartesian(theta_large, phi_large);
                    largest_v[i * 3 + 0] = v2.x;
                    largest_v[i * 3 + 1] = v2.y;
                    largest_v[i * 3 + 2] = v2.z;
                }
                if (is_atv) {
                    // Middle eigenvector is required only for ATV
                    const Type theta_mid = thetas[i * 6 + 2];
                    const Type phi_mid   = thetas[i * 6 + 3];
                    glm::vec3 v1 = tira::spherical_to_cartesian(theta_mid, phi_mid);
                    middle_v[i * 3 + 0] = v1.x;
                    middle_v[i * 3 + 1] = v1.y;
                    middle_v[i * 3 + 2] = v1.z;
                }
                if (plate) {
                    const Type theta_small = thetas[i * 6 + 0];
                    const Type phi_small   = thetas[i * 6 + 1];
                    glm::vec3 v0 = tira::spherical_to_cartesian(theta_small, phi_small);
                    smallest_v[i * 3 + 0] = v0.x;
                    smallest_v[i * 3 + 1] = v0.y;
                    smallest_v[i * 3 + 2] = v0.z;
                }
            }

            if (is_atv) {
                _tensorvote3_atv(output_field, lambdas, middle_v, largest_v, s0, s1, s2, sigma, w);
            }
            else {
                _tensorvote3_tk(output_field, lambdas, largest_v, smallest_v, s0, s1, s2,
                    sigma, sigma2, power, w, stick, plate, samples, ball);
            }

            delete[] lambdas;
            delete[] thetas;
            delete[] largest_v;
            delete[] middle_v;
            delete[] smallest_v;
        }
    }
#endif

}
