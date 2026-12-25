/*
 * C copy of Simulation_SAD_Project.slx, used only to draw the images of the README.
 * Each part follows the Simulink block with the same name.
 * params.py writes the parameters of main.m in params.h.
 *
 *   sim run  <file>   10 orbits, one record of floats every 0.2 s (columns: see record())
 *   sim grid <file>   strength of the magnetic field at 550 km on a map [uT]
 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#include "params.h"

#define PI 3.14159265358979323846
#define DEG (PI / 180)
#define N_X 13 /* state: angular velocity (3), attitude matrix (9), wheel momentum (1) */

/* ---------- vectors and 3x3 matrices (row by row) ---------- */

static double dot(const double *a, const double *b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
static double norm(const double *a) { return sqrt(dot(a, a)); }
static double clip(double x, double lim) { return x > lim ? lim : x < -lim ? -lim : x; }
static void copy(double *to, const double *from, int n) { memcpy(to, from, n * sizeof(double)); }

static void cross(const double *a, const double *b, double *out) {
    double t[3] = {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
    copy(out, t, 3);
}

static void mat_vec(const double *A, const double *x, double *out) {
    double t[3];
    for (int i = 0; i < 3; i++) t[i] = dot(A + 3 * i, x);
    copy(out, t, 3);
}

static void mat_mul(const double *A, const double *B, double *out) {
    double t[9];
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) t[3 * i + j] = A[3 * i] * B[j] + A[3 * i + 1] * B[3 + j] + A[3 * i + 2] * B[6 + j];
    copy(out, t, 9);
}

static void transpose(const double *A, double *out) {
    double t[9];
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) t[3 * i + j] = A[3 * j + i];
    copy(out, t, 9);
}

/* A <- 3/2 A - 1/2 A A' A */
static void orthonormalize(const double *A, double *out) {
    double At[9], P[9];
    transpose(A, At);
    mat_mul(At, A, P);
    mat_mul(A, P, P);
    for (int i = 0; i < 9; i++) out[i] = 1.5 * A[i] - 0.5 * P[i];
}

/* ---------- generator of the Simulink "Random Number" block ---------- */

static uint32_t noise_init(double seed) {
    uint32_t s = (uint32_t)seed, r = s >> 16, t = s & 32768U;
    s = ((((s - (r << 16)) + t) << 16) + t) + r;
    if (s < 1) return 1144108930U;
    return s > 2147483646U ? 2147483646U : s;
}

static double noise_uniform(uint32_t *u) {
    uint32_t lo = *u % 127773U * 16807U, hi = *u / 127773U * 2836U;
    *u = lo < hi ? 2147483647U - (hi - lo) : lo - hi;
    return *u * 4.6566128752457969E-10;
}

static double noise_normal(uint32_t *u) {
    double x, s;
    do {
        x = 2 * noise_uniform(u) - 1;
        s = 2 * noise_uniform(u) - 1;
        s = x * x + s * s;
    } while (s > 1);
    return sqrt(-2 * log(s) / s) * x;
}

/* ---------- continuous world: orbit, environment, dynamics, kinematics, actuators ---------- */

/* Magnetic: IGRF-14 up to degree 13, inertial axes [T] */
static void magnetic_field(double t, const double *r_N, double *b_N) {
    double g = THETA_G0 + W_E * t, cg = cos(g), sg = sin(g);
    double x = cg * r_N[0] + sg * r_N[1], y = -sg * r_N[0] + cg * r_N[1], z = r_N[2];
    double r = norm(r_N), ct = z / r, st = hypot(x, y) / r, phi = atan2(y, x), cp = cos(phi), sp = sin(phi);
    double P[14][14] = {{0}}, dP[14][14] = {{0}}, cm[14] = {1}, sm[14] = {0};
    double Br = 0, Bt = 0, Bp = 0, q = A_IGRF / r, f = q * q;
    P[0][0] = 1;
    for (int m = 1; m < 14; m++) {
        cm[m] = cm[m - 1] * cp - sm[m - 1] * sp;
        sm[m] = sm[m - 1] * cp + cm[m - 1] * sp;
    }
    for (int n = 1; n < 14; n++) {
        double sum_r = 0, sum_t = 0, sum_p = 0;
        f *= q;
        for (int m = 0; m <= n; m++) {
            if (n == m) {
                P[n][n] = st * P[n - 1][n - 1];
                dP[n][n] = st * dP[n - 1][n - 1] + ct * P[n - 1][n - 1];
            } else {
                double K = n >= 2 ? ((n - 1.) * (n - 1) - m * m) / ((2. * n - 1) * (2. * n - 3)) : 0;
                double P2 = n >= 2 ? P[n - 2][m] : 0, dP2 = n >= 2 ? dP[n - 2][m] : 0;
                P[n][m] = ct * P[n - 1][m] - K * P2;
                dP[n][m] = ct * dP[n - 1][m] - st * P[n - 1][m] - K * dP2;
            }
            double G = G_NM[14 * n + m], H = H_NM[14 * n + m];
            sum_r += (G * cm[m] + H * sm[m]) * P[n][m];
            sum_t += (G * cm[m] + H * sm[m]) * dP[n][m];
            sum_p += m * (-G * sm[m] + H * cm[m]) * P[n][m];
        }
        Br += f * (n + 1) * sum_r;
        Bt -= f * sum_t;
        Bp -= f * sum_p / st;
    }
    double bx = (st * cp * Br + ct * cp * Bt - sp * Bp) * 1e-9;
    double by = (st * sp * Br + ct * sp * Bt + cp * Bp) * 1e-9;
    b_N[0] = cg * bx - sg * by;
    b_N[1] = sg * bx + cg * by;
    b_N[2] = (ct * Br - st * Bt) * 1e-9;
}

typedef struct {
    double A_LN[9], A_BN[9], A_BL[9], r_N[3], b_N[3], S_N[3], b_B[3], S_B[3];
    double M_gg[3], M_srp[3], M_drag[3], M_mag[3], M_act[3];
} World;

typedef struct {
    double dipole[3], T_w; /* coil dipole [A m^2], wheel torque [N m] */
} Actuators;

static void orbit(double t, World *e, double *v_N) {
    double u = N_ORB * t + ARGP, c = cos(u), s = sin(u), A_ON[9];
    double Ru[9] = {c, s, 0, -s, c, 0, 0, 0, 1};
    double Ri[9] = {1, 0, 0, 0, cos(INC), sin(INC), 0, -sin(INC), cos(INC)};
    double Ro[9] = {cos(RAAN), sin(RAAN), 0, -sin(RAAN), cos(RAAN), 0, 0, 0, 1};
    mat_mul(Ri, Ro, A_ON);
    mat_mul(Ru, A_ON, A_ON);
    mat_mul(A_LO, A_ON, e->A_LN);
    for (int i = 0; i < 3; i++) {
        e->r_N[i] = SMA * A_ON[i];
        v_N[i] = SMA * N_ORB * A_ON[3 + i];
    }
}

static void solar_pressure(World *e) {
    memset(e->M_srp, 0, sizeof e->M_srp);
    for (int f = 0; f < 6; f++) {
        const double *N = FACE_N + 3 * f;
        double cs = dot(N, e->S_B), F[3], M[3];
        if (cs <= 0) continue;
        for (int i = 0; i < 3; i++)
            F[i] = -P_SRP * FACE_A[f] * cs * ((1 - P_S[f]) * e->S_B[i] + (2 * P_S[f] * cs + 2. / 3 * P_D[f]) * N[i]);
        cross(FACE_R + 3 * f, F, M);
        for (int i = 0; i < 3; i++) e->M_srp[i] += M[i];
    }
}

static void drag(World *e, const double *v_N) {
    static const double h0[6] = {400, 450, 500, 600, 700, 800};
    static const double rho0[6] = {3.725e-12, 1.585e-12, 6.967e-13, 1.454e-13, 3.614e-14, 1.17e-14};
    static const double H[6] = {58.515, 60.828, 63.822, 71.835, 88.667, 124.64};
    double h = norm(e->r_N) - 6378, w_E[3] = {0, 0, 2 * PI / 86400}, v[3];
    int k = 0;
    for (int i = 0; i < 6; i++)
        if (h >= h0[i]) k = i;
    double rho = rho0[k] * exp(-(h - h0[k]) / H[k]);
    /* the sign of the velocity is the one of the block Add4 of the library */
    cross(w_E, e->r_N, v);
    for (int i = 0; i < 3; i++) v[i] = (v[i] - v_N[i]) * 1e3;
    mat_vec(e->A_BN, v, v);
    double V = norm(v), dir[3] = {v[0] / V, v[1] / V, v[2] / V};
    memset(e->M_drag, 0, sizeof e->M_drag);
    for (int f = 0; f < 6; f++) {
        double cs = dot(FACE_N + 3 * f, dir), F[3], M[3];
        if (cs <= 0) continue;
        for (int i = 0; i < 3; i++) F[i] = -0.5 * 2.2 * rho * V * V * FACE_A[f] * cs * dir[i];
        cross(FACE_R + 3 * f, F, M);
        for (int i = 0; i < 3; i++) e->M_drag[i] += M[i];
    }
}

/* Everything that depends on the time and the state; dx (optional) is the derivative of the state */
static void world(double t, const double *x, const Actuators *u, World *e, double *dx) {
    const double *w = x, *A = x + 3;
    double v_N[3], T[9], sun = 2 * PI / (365.25 * 86400) * t, eps = 23.45 * DEG;

    orbit(t, e, v_N);
    magnetic_field(t, e->r_N, e->b_N);
    e->S_N[0] = cos(sun);
    e->S_N[1] = sin(sun) * cos(eps);
    e->S_N[2] = sin(sun) * sin(eps);

    orthonormalize(A, e->A_BN);
    transpose(e->A_LN, T);
    mat_mul(e->A_BN, T, e->A_BL);
    mat_vec(e->A_BN, e->b_N, e->b_B);
    mat_vec(e->A_BN, e->S_N, e->S_B);
    double q = norm(e->S_B);
    for (int i = 0; i < 3; i++) e->S_B[i] /= q;

    /* disturbance torques */
    double c[3] = {e->A_BL[2], e->A_BL[5], e->A_BL[8]}, Ic[3];
    for (int i = 0; i < 3; i++) Ic[i] = INERTIA[i] * c[i];
    cross(c, Ic, e->M_gg);
    for (int i = 0; i < 3; i++) e->M_gg[i] *= 3 * N_ORB * N_ORB;
    cross(J_RES, e->b_B, e->M_mag);
    solar_pressure(e);
    drag(e, v_N);

    /* coils and wheel (spin axis +y) */
    double M_coils[3], h_dot = clip(-u->T_w, 0.025), h[3] = {0, x[12], 0}, wxh[3];
    cross(u->dipole, e->b_B, M_coils);
    cross(w, h, wxh);
    for (int i = 0; i < 3; i++) e->M_act[i] = M_coils[i] - (i == 1 ? h_dot : 0) - wxh[i];

    if (!dx) return;
    double Iw[3], gyro[3], W[9] = {0, -w[2], w[1], w[2], 0, -w[0], -w[1], w[0], 0};
    for (int i = 0; i < 3; i++) Iw[i] = INERTIA[i] * w[i];
    cross(Iw, w, gyro);
    for (int i = 0; i < 3; i++)
        dx[i] = (gyro[i] + e->M_gg[i] + e->M_mag[i] + e->M_srp[i] + e->M_drag[i] + e->M_act[i]) / INERTIA[i];
    mat_mul(W, A, dx + 3);
    for (int i = 0; i < 9; i++) dx[3 + i] = -dx[3 + i];
    dx[12] = h_dot;
}

/* One step of ode5 (Dormand-Prince, fixed step) */
static void ode5_step(double t, double dt, double *x, const Actuators *u) {
    static const double c[6] = {0, 1. / 5, 3. / 10, 4. / 5, 8. / 9, 1};
    static const double a[6][5] = {{0},
                                   {1. / 5},
                                   {3. / 40, 9. / 40},
                                   {44. / 45, -56. / 15, 32. / 9},
                                   {19372. / 6561, -25360. / 2187, 64448. / 6561, -212. / 729},
                                   {9017. / 3168, -355. / 33, 46732. / 5247, 49. / 176, -5103. / 18656}};
    static const double b[6] = {35. / 384, 0, 500. / 1113, 125. / 192, -2187. / 6784, 11. / 84};
    double k[6][N_X], y[N_X];
    World e;
    for (int s = 0; s < 6; s++) {
        copy(y, x, N_X);
        for (int q = 0; q < s; q++)
            for (int i = 0; i < N_X; i++) y[i] += dt * a[s][q] * k[q][i];
        world(t + c[s] * dt, y, u, &e, k[s]);
    }
    for (int s = 0; s < 6; s++)
        for (int i = 0; i < N_X; i++) x[i] += dt * b[s] * k[s][i];
}

/* ---------- discrete world: attitude determination, control, phase logic ---------- */

/* Wahba: A = U diag(1, 1, det U det V) V', with the eigenvectors of B'B (Jacobi rotations) */
static void wahba(const double *B, double *A) {
    double S[9], V[9] = {1, 0, 0, 0, 1, 0, 0, 0, 1}, T[9];
    transpose(B, T);
    mat_mul(T, B, S);
    for (int sweep = 0; sweep < 60; sweep++) {
        double off = 0;
        for (int p = 0; p < 2; p++)
            for (int q = p + 1; q < 3; q++) {
                double apq = S[3 * p + q], J[9] = {1, 0, 0, 0, 1, 0, 0, 0, 1};
                off += fabs(apq);
                if (fabs(apq) < 1e-300) continue;
                double th = (S[4 * q] - S[4 * p]) / (2 * apq);
                double tn = (th >= 0 ? 1 : -1) / (fabs(th) + sqrt(th * th + 1)), cs = 1 / sqrt(tn * tn + 1);
                J[4 * p] = J[4 * q] = cs;
                J[3 * p + q] = tn * cs;
                J[3 * q + p] = -tn * cs;
                transpose(J, T);
                mat_mul(T, S, S);
                mat_mul(S, J, S);
                mat_mul(V, J, V);
            }
        if (off < 1e-26) break;
    }
    int o[3] = {0, 1, 2};
    for (int i = 0; i < 2; i++)
        for (int j = i + 1; j < 3; j++)
            if (S[4 * o[j]] > S[4 * o[i]]) {
                int swap = o[i];
                o[i] = o[j];
                o[j] = swap;
            }
    double v[3][3], u[3][3], len, d;
    for (int i = 0; i < 3; i++) {
        v[0][i] = V[3 * i + o[0]];
        v[1][i] = V[3 * i + o[1]];
    }
    cross(v[0], v[1], v[2]);
    mat_vec(B, v[0], u[0]);
    len = norm(u[0]);
    for (int i = 0; i < 3; i++) u[0][i] /= len;
    mat_vec(B, v[1], u[1]);
    d = dot(u[0], u[1]);
    for (int i = 0; i < 3; i++) u[1][i] -= d * u[0][i];
    len = norm(u[1]);
    for (int i = 0; i < 3; i++) u[1][i] /= len;
    cross(u[0], u[1], u[2]);
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) A[3 * i + j] = u[0][i] * v[0][j] + u[1][i] * v[1][j] + u[2][i] * v[2][j];
}

typedef struct {
    uint32_t mag_rng[3], sun_rng[3];
    double mag_noise[3], sun_noise[3], b_held[3], s_held[3]; /* one sample of latency */
    double b[3], s[3];                                       /* outputs */
    int sun_visible;
} Sensors;

typedef struct {
    double A[9], w[3], w_filt[3], M_act[3]; /* estimates of the last second */
    int valid;
} Estimator;

typedef struct {
    double b_old[3], volts[3], T_w;
    int det_done, p3;
} Controller;

static void sensors_init(Sensors *z, const World *e) {
    for (int i = 0; i < 3; i++) {
        z->mag_rng[i] = noise_init(MAG_SEED[i]);
        z->sun_rng[i] = noise_init(SUN_SEED[i]);
    }
    copy(z->b_held, e->b_B, 3);
    copy(z->s_held, e->S_B, 3);
}

static void sensors_step(Sensors *z, const World *e, int coils_on) {
    double v[3];
    for (int i = 0; i < 3; i++) {
        z->mag_noise[i] = noise_normal(&z->mag_rng[i]);
        z->sun_noise[i] = noise_normal(&z->sun_rng[i]);
    }
    mat_vec(MAG_A, z->b_held, v);
    for (int i = 0; i < 3; i++) z->b[i] = coils_on ? 0 : MAG_SF[i] * v[i] + MAG_BIAS[i] + MAG_SIG * z->mag_noise[i];
    mat_vec(SUN_A, z->s_held, v);
    for (int i = 0; i < 3; i++) v[i] += SUN_SIG * z->sun_noise[i];
    double q = norm(v);
    for (int i = 0; i < 3; i++) z->s[i] = v[i] / q;
    /* field of view: +-60 deg around -y */
    z->sun_visible = fabs(atan2(-z->s[0], -z->s[1])) < 60 * DEG && fabs(atan2(z->s[2], -z->s[1])) < 60 * DEG;
    copy(z->b_held, e->b_B, 3);
    copy(z->s_held, e->S_B, 3);
}

static void attitude_determination(Estimator *k, const Sensors *z, const World *e) {
    double A_old[9], w_old[3], b[3], b_N[3], T[9], D[9], A_BL[9];
    double nb = norm(z->b), nbN = norm(e->b_N);
    int valid_old = k->valid;
    copy(A_old, k->A, 9);
    copy(w_old, k->w, 3);
    for (int i = 0; i < 3; i++) {
        b[i] = z->b[i] / nb;
        b_N[i] = e->b_N[i] / nbN;
    }

    /* measured attitude, or prediction from the last rate */
    k->valid = z->sun_visible && fabs(dot(b, z->s)) <= cos(30 * DEG);
    if (k->valid) {
        double B[9];
        for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++) B[3 * i + j] = ALPHA_MAG * b[i] * b_N[j] + ALPHA_SUN * z->s[i] * e->S_N[j];
        wahba(B, k->A);
    } else {
        double E[9] = {1, w_old[2], -w_old[1], -w_old[2], 1, w_old[0], w_old[1], -w_old[0], 1};
        mat_mul(E, A_old, E);
        orthonormalize(E, k->A);
    }

    /* rate from two successive attitudes, or from Euler's equation */
    transpose(A_old, T);
    mat_mul(k->A, T, D);
    double w_raw[3] = {(D[5] - D[7]) / 2, (D[6] - D[2]) / 2, (D[1] - D[3]) / 2};
    int ok = k->valid && valid_old;
    for (int i = 0; i < 3; i++) k->w_filt[i] = BETA_W * k->w_filt[i] + (1 - BETA_W) * (ok ? w_raw[i] : k->w_filt[i]);
    if (ok) {
        copy(k->w, k->w_filt, 3);
        return;
    }
    transpose(e->A_LN, T);
    mat_mul(k->A, T, A_BL);
    double c[3] = {A_BL[2], A_BL[5], A_BL[8]}, Ic[3], Iw[3], gyro[3], M_gg[3], M_mag[3];
    for (int i = 0; i < 3; i++) {
        Ic[i] = INERTIA[i] * c[i];
        Iw[i] = INERTIA[i] * w_old[i];
    }
    cross(Iw, w_old, gyro);
    cross(c, Ic, M_gg);
    cross(J_RES, z->b, M_mag);
    for (int i = 0; i < 3; i++)
        k->w[i] = clip(w_old[i] + (gyro[i] + 3 * N_ORB * N_ORB * M_gg[i] + M_mag[i] + k->M_act[i]) / INERTIA[i], 0.35);
}

/* PD, WHEEL and COILS of the blocks Pointing and Targeting */
static void pd_control(const double *Kp, const double *Kd, int wheel_on_pitch, double h_ref, double h, const double *err,
                       const double *w_e, const double *b, double *dipole, double *T_w) {
    double P[3], D[3], M[3], dh = h - h_ref, spin = fabs(dh) > 2e-4 ? (dh > 0 ? 1e-5 : -1e-5) : 0;
    mat_vec(Kp, err, P);
    mat_vec(Kd, w_e, D);
    for (int i = 0; i < 3; i++) M[i] = -P[i] - D[i];
    *T_w = clip((wheel_on_pitch ? M[1] : 0) + spin, 0.025);
    M[1] -= *T_w;
    cross(b, M, dipole);
    double b2 = dot(b, b);
    for (int i = 0; i < 3; i++) dipole[i] = clip(dipole[i] / b2 / DUTY - J_EST[i], M_MAX);
}

static void control(Controller *c, const Estimator *k, const Sensors *z, const World *e, double t, double h) {
    double T[9], A_e[9], w_ref[3], w_e[3], db[3], m_det[3], m_point[3], m_target[3], T_point, T_target;

    /* attitude error with respect to LVLH */
    transpose(e->A_LN, T);
    mat_mul(k->A, T, A_e);
    double err[3] = {(A_e[5] - A_e[7]) / 2, (A_e[6] - A_e[2]) / 2, (A_e[1] - A_e[3]) / 2};
    double err_deg = acos(clip((A_e[0] + A_e[4] + A_e[8] - 1) / 2, 1)) / DEG;
    mat_vec(A_e, W_L, w_ref);
    for (int i = 0; i < 3; i++) {
        w_e[i] = k->w[i] - w_ref[i];
        db[i] = z->b[i] - c->b_old[i];
        c->b_old[i] = z->b[i];
    }

    /* phase logic: the flags act one second after they are set */
    double turn = norm(db) / norm(z->b);
    int det_done = c->det_done, p3 = c->p3;
    if ((norm(k->w) < 0.5 * DEG && k->valid && t >= 140 && turn < 1 * DEG) || t >= 3 * T_ORB) c->det_done = 1;
    if (err_deg < 20 && norm(w_e) < 0.05 * DEG && k->valid && det_done) c->p3 = 1;

    /* the three controllers */
    for (int i = 0; i < 3; i++) m_det[i] = clip(-K_B * db[i] / DUTY - J_EST[i], M_MAX);
    pd_control(KP_POINT, KD_POINT, 0, 0, h, err, w_e, z->b, m_point, &T_point);
    pd_control(KP_TARGET, KD_TARGET, 1, H_BIAS, h, err, w_e, z->b, m_target, &T_target);
    const double *m = det_done && k->valid && turn < 3 * DEG ? (p3 ? m_target : m_point) : m_det;
    c->T_w = p3 ? T_target : det_done ? T_point : 0;

    /* voltage of the coils, rounded to the PWM step */
    double step = 2 * V_BUS / 256;
    for (int i = 0; i < 3; i++) c->volts[i] = step * round(m[i] * R_COIL / K_COIL / step);
}

/* ---------- main program ---------- */

static void put(FILE *f, const double *v, int n) {
    for (int i = 0; i < n; i++) {
        float x = (float)v[i];
        fwrite(&x, sizeof x, 1, f);
    }
}

/* One record: simulation.py reads the columns in the same order */
static void record(FILE *f, double t, const double *x, const World *e, const Estimator *k, const Actuators *u,
                   const Controller *c) {
    double err = acos(clip((e->A_BL[0] + e->A_BL[4] + e->A_BL[8] - 1) / 2, 1)) / DEG;
    double valid = k->valid, det_done = c->det_done, p3 = c->p3;
    put(f, &t, 1);
    put(f, x, 3);
    put(f, k->w, 3);
    put(f, e->A_BL, 9);
    put(f, e->A_BN, 9);
    put(f, k->A, 9);
    put(f, e->S_B, 3);
    put(f, e->M_gg, 3);
    put(f, e->M_srp, 3);
    put(f, e->M_drag, 3);
    put(f, e->M_mag, 3);
    put(f, u->dipole, 3);
    put(f, x + 12, 1);
    put(f, &valid, 1);
    put(f, &det_done, 1);
    put(f, &p3, 1);
    put(f, &err, 1);
    put(f, e->r_N, 3);
}

static void run(FILE *f) {
    const double dt = 0.1;
    const long steps = (long)floor(10 * T_ORB / dt);
    double x[N_X];
    World e;
    Sensors z = {{0}};
    Estimator k = {{1, 0, 0, 0, 1, 0, 0, 0, 1}};
    Controller c = {{0}};
    Actuators u = {{0}};
    int needed = 0, coils_on = 0;

    copy(x, W0, 3);
    copy(x + 3, A0, 9);
    x[12] = 0;
    world(0, x, &u, &e, NULL);
    sensors_init(&z, &e);

    for (long i = 0; i <= steps; i++) {
        double t = i * dt;
        if (i % 2 == 0) { /* every 0.2 s: sensors and coils */
            world(t, x, &u, &e, NULL);
            coils_on = needed && i % 10 != 0; /* the coils stop for 0.2 s so that the magnetometer can measure */
            sensors_step(&z, &e, coils_on);
            if (i % 10 == 0) { /* every 1 s: on-board computer */
                attitude_determination(&k, &z, &e);
                control(&c, &k, &z, &e, t, x[12]);
                u.T_w = c.T_w;
                needed = c.volts[0] != 0 || c.volts[1] != 0 || c.volts[2] != 0;
            }
            for (int q = 0; q < 3; q++)
                u.dipole[q] = MTQ_SF[q] * K_COIL * (coils_on ? clip(c.volts[q], V_BUS) : 0) / R_COIL + M_RES[q];
            mat_vec(MTQ_A, u.dipole, u.dipole);
            world(t, x, &u, &e, NULL);
            if (i % 10 == 0) copy(k.M_act, e.M_act, 3); /* used one second later */
            record(f, t, x, &e, &k, &u, &c);
        }
        ode5_step(t, dt, x, &u);
        x[12] = clip(x[12], 0.5);
    }
}

/* Latitude from -89.9 to 89.9 deg (181 rows), longitude from -180 to 180 deg (361 columns) */
static void grid(FILE *f) {
    for (int i = 0; i <= 180; i++)
        for (int j = 0; j <= 360; j++) {
            double lat = (-89.9 + i * 179.8 / 180) * DEG, lon = (-180 + j) * DEG + THETA_G0, b[3];
            double r[3] = {SMA * cos(lat) * cos(lon), SMA * cos(lat) * sin(lon), SMA * sin(lat)};
            magnetic_field(0, r, b);
            double B = norm(b) * 1e6;
            put(f, &B, 1);
        }
}

int main(int argc, char **argv) {
    FILE *f = argc == 3 ? fopen(argv[2], "wb") : NULL;
    if (!f) {
        fprintf(stderr, "usage: sim run|grid <output file>\n");
        return 1;
    }
    if (strcmp(argv[1], "grid") == 0)
        grid(f);
    else
        run(f);
    return fclose(f) != 0;
}
