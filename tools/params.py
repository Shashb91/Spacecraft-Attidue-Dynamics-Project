"""Parameters of main.m, evaluated in Python.

The values are copied by hand from main.m: if you change main.m, change this file too.
MATLAB's rng(seed) and rand give the same numbers as numpy's RandomState(seed), so the
random sensor errors and the random release are the same as in the MATLAB run.

write_header(path) writes everything that sim.c needs in a C header.
"""

import datetime
import math
from pathlib import Path

import numpy as np
import openpyxl
from scipy.linalg import expm

ROOT = Path(__file__).resolve().parent.parent
DEG = math.pi / 180


def skew(d):
    return np.array([[0, -d[2], d[1]], [d[2], 0, -d[0]], [-d[1], d[0], 0]])


class MatlabRandom:
    """rng(seed), then the two generators used in main.m."""

    def __init__(self, seed):
        self.state = np.random.RandomState(seed)

    def urand(self, k):
        return 2 * self.state.random_sample(k) - 1

    def randi(self, imax, k):
        return np.floor(self.state.random_sample(k) * imax) + 1


# Orbit
a = 6928.0  # [km]
mu = 398600.0
n = math.sqrt(mu / a**3)  # [rad/s]
T = 2 * math.pi / n  # [s]
inc, raan, argp = 97.6 * DEG, 270.245 * DEG, 30.0 * DEG


def R1(x):
    return np.array([[1, 0, 0], [0, math.cos(x), math.sin(x)], [0, -math.sin(x), math.cos(x)]])


def R3(x):
    return np.array([[math.cos(x), math.sin(x), 0], [-math.sin(x), math.cos(x), 0], [0, 0, 1]])


A_ON0 = R3(argp) @ R1(inc) @ R3(raan)
s_sun = np.sign(A_ON0[2] @ np.array([1, 0, 0]))
A_LO = np.array([[0, s_sun, 0], [0, 0, -s_sun], [-1, 0, 0]])
w_L = A_LO @ np.array([0, 0, n])  # LVLH rate, in LVLH

# Spacecraft
m = 6.544  # [kg]
Lx, Ly, Lz = 0.2263, 0.10, 0.3405  # [m]
inertia = np.array([m * (Ly**2 + Lz**2) / 12, m * (Lx**2 + Lz**2) / 12, m * (Lx**2 + Ly**2) / 12])
r_CM = np.array([5e-3] * 3)
N = np.array([[1, 0, 0], [0, 1, 0], [-1, 0, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]], float)
area = np.array([Ly * Lz, Lx * Lz, Ly * Lz, Lx * Lz, Lx * Ly, Lx * Ly])
r_face = N * np.array([Lx, Ly, Lz]) / 2 - r_CM

# Disturbance torques
P_srp = 1358 / 299792458.0
pS = np.array([0.5, 0.5, 0.5, 0.1, 0.5, 0.5])
pD = 0.1 * np.ones(6)
j_res = 0.1 * np.ones(3)  # [A m^2] residual dipole


def igrf_tables(path=ROOT / "IGRF14coeffs.xlsx", degree=13):
    """Gauss-normalised coefficients on 20/03/2027, as in igrf_init.m."""
    ws = openpyxl.load_workbook(path, data_only=True).worksheets[0]
    year = 2027 + 79 / 365
    S = np.zeros((degree + 1, degree + 1))
    S[0, 0] = 1
    for i in range(1, degree + 1):
        S[i, 0] = S[i - 1, 0] * (2 * i - 1) / i
        for k in range(1, i + 1):
            S[i, k] = S[i, k - 1] * math.sqrt(((k == 1) + 1) * (i - k + 1) / (i + k))
    G, H = np.zeros_like(S), np.zeros_like(S)
    for row in range(5, 200):
        kind, i, k = (ws.cell(row, col).value for col in (1, 2, 3))
        value = float(ws.cell(row, 29).value) + float(ws.cell(row, 30).value or 0) * (year - 2025)
        (G if kind.strip() == "g" else H)[int(i), int(k)] = S[int(i), int(k)] * value
    return G, H


G_igrf, H_igrf = igrf_tables()
a_igrf = 6371.2  # [km]
wE = 7.2921159e-5  # [rad/s]
_JD = datetime.date(2027, 3, 20).toordinal() + 1721424.5
_t = (_JD - 2451545) / 36525
_gmst = 67310.54841 + (876600 * 3600 + 8640184.812866) * _t + 0.093104 * _t**2 - 6.2e-6 * _t**3
theta_G0 = (_gmst % 86400) / 86400 * 2 * math.pi  # Greenwich angle at the epoch
B_max = 2 * math.sqrt(G_igrf[1, 0] ** 2 + G_igrf[1, 1] ** 2 + H_igrf[1, 1] ** 2) * 1e-9 * (a_igrf / a) ** 3

# Sensors and actuators (the order of the random draws is the order of main.m)
_rng = MatlabRandom(1)
Ts_mag = 0.2
b0 = 0.025 / (5 / 60e-6)
mag_sig = 100e-12 / math.sqrt(2 * Ts_mag)
mag_bias = b0 * _rng.urand(3)
mag_A = np.eye(3) - skew(1 * DEG * _rng.urand(3))
mag_seed = _rng.randi(2**31 - 2, 3)
mag_SF = 1 + 0.0075 * _rng.urand(3)
sun_sig = 1.745e-3
sun_A = expm(-skew(0.1 * DEG * _rng.urand(3)))
sun_seed = _rng.randi(2**31 - 2, 3)
R_coil, k_coil, V_bus = 36.5, 8.6, 5.0
m_max = k_coil * V_bus / R_coil  # [A m^2]
mtq_SF = 1 + 0.025 * _rng.urand(3)
mtq_A = np.eye(3) - skew(1 * DEG * _rng.urand(3))
m_res = 0.005 * _rng.urand(3)
duty = 1 - Ts_mag / 1.0

# Attitude determination
_sm, _ss = 1.5 * DEG, 0.15 * DEG
alpha_mag = (1 / _sm**2) / (1 / _sm**2 + 1 / _ss**2)
alpha_sun = 1 - alpha_mag
beta_w = math.exp(-1 / 0.5)


def tipoff(seed):
    """Random attitude and 10 deg/s per axis at release (init.seed_tipoff in main.m)."""
    rng = MatlabRandom(seed)
    A0 = expm(skew(np.pi * rng.urand(3)))
    return A0, 10 * DEG * np.sign(rng.urand(3))


A0, w0 = tipoff(4)

# Control
k_b = duty * m_max / (np.linalg.norm(w0) * B_max)
j_est = j_res * (1 + 0.1 * (2 * np.random.RandomState(2).random_sample(3) - 1)) / duty
T_av = 0.5 * duty * m_max * B_max / 2
T_d = (
    1.5 * n**2 * (inertia.max() - inertia.min())
    + np.linalg.norm(j_res - duty * j_est) * B_max
    + P_srp * 1.5 * area[3] * np.linalg.norm(r_CM)
)
_Kp = math.sqrt(T_d / (10 * DEG) * (T_av - T_d) / (20 * DEG))
wn_point = np.sqrt(_Kp / inertia)
Kp_point = np.diag(inertia * wn_point**2)
Kd_point = np.diag(1.4 * inertia * wn_point)
h_bias = -0.04 * s_sun  # [N m s]
wn_target = np.array([wn_point[0], 40 * n, wn_point[2]])
Kp_target = np.diag(inertia * wn_target**2)
Kd_target = np.diag(1.4 * inertia * wn_target)
Kp_target[0, 2] = -2e-5 * np.sign(h_bias)
Kp_target[2, 0] = 2e-5 * np.sign(h_bias)

# Requirements
ERR_REQ = 3.2  # [deg]
RATE_REQ = 5.5e-6 / 41.25e-3 / 0.1  # [rad/s] 1 pixel per frame


def write_header(path):
    scalars = dict(
        SMA=a, N_ORB=n, T_ORB=T, INC=inc, RAAN=raan, ARGP=argp, P_SRP=P_srp, A_IGRF=a_igrf, W_E=wE,
        THETA_G0=theta_G0, MAG_SIG=mag_sig, SUN_SIG=sun_sig, R_COIL=R_coil, K_COIL=k_coil, V_BUS=V_bus,
        M_MAX=m_max, DUTY=duty, ALPHA_MAG=alpha_mag, ALPHA_SUN=alpha_sun, BETA_W=beta_w, K_B=k_b, H_BIAS=h_bias,
    )  # fmt: skip
    arrays = dict(
        A_LO=A_LO, W_L=w_L, INERTIA=inertia, FACE_N=N, FACE_A=area, FACE_R=r_face, P_S=pS, P_D=pD, G_NM=G_igrf,
        H_NM=H_igrf, MAG_BIAS=mag_bias, MAG_A=mag_A, MAG_SF=mag_SF, MAG_SEED=mag_seed, SUN_A=sun_A,
        SUN_SEED=sun_seed, MTQ_SF=mtq_SF, MTQ_A=mtq_A, M_RES=m_res, J_RES=j_res, J_EST=j_est, KP_POINT=Kp_point,
        KD_POINT=Kd_point, KP_TARGET=Kp_target, KD_TARGET=Kd_target, A0=A0, W0=w0,
    )  # fmt: skip
    lines = ["/* Written by params.py */"]
    lines += [f"#define {k} ((double){float(v):.17g})" for k, v in scalars.items()]
    for k, v in arrays.items():
        v = np.asarray(v, float).ravel()
        lines.append(f"static const double {k}[{v.size}] = {{{', '.join(f'{x:.17g}' for x in v)}}};")
    Path(path).write_text("\n".join(lines) + "\n")
