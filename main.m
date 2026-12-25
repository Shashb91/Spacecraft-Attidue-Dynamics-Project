%% Initialization
% The Simulink library reads the fields directly (e.g. mag.Ts, orb.a, mtq.duty), so this
% script is the only file to run.
%   init   : initial conditions and simulation settings
%   orb    : orbit            earth : Earth           sun    : Sun ephemeris
%   sc     : spacecraft (inertia, surfaces)
%   GG, SRP, Drag, Tmag : one structure per disturbance torque
%   mag    : magnetometer     sunsen: Sun sensor
%   mtq    : magnetorquers    rw    : inertia wheel
%   AD     : attitude determination
%   ref    : nominal (target) attitude
%   detumb, point, target : one structure per control phase
%
% Body frame B (nominal pointing):
%   +z towards the Earth (nadir)      -> long axis, smallest inertia (gravity gradient stable)
%   -y towards the Sun                -> Sun sensor boresight, solar cells, wheel axis
%   +x = y x z, along the orbit track -> smallest face in the flow

clear; close all hidden; clc

deg   = pi/180;
skew  = @(d) [0 -d(3) d(2); d(3) 0 -d(1); -d(2) d(1) 0];
urand = @(k) 2*rand(k,1) - 1;            % k uniform random numbers in [-1, 1]

% Initial conditions and simulation settings
init.epoch = datetime(2027,3,20,0,0,0);  % t = 0 of the simulation (UTC), vernal equinox
init.theta0 = 0; % [rad] initial true anomaly
init.seed = 1; % random seed of the sensor/actuator errors

% Orbit (Keplerian)
orb.a = 6378 + 550; % [km]
orb.e = 0;
orb.i = 97.6; % [deg]
orb.Omega = 270.245; % [deg]
orb.omega = 30; % [deg]
orb.mu = 398600;
orb.n = sqrt(orb.mu/orb.a^3); % [rad/s] mean motion
orb.T = 2*pi/orb.n; % [s] period

init.tend = 10*orb.T; % [s] 10 orbits

% Earth and Sun
earth.Re = 6378; % [km]
earth.nE = 2*pi/(24*60*60);

sun.au = 149597870.7; % [km]
sun.eps = 23.45;
sun.nS = 2*pi/(365.25*24*60*60);
sun.phi = 0; % Earth's position: 20/03/2027 vernal equinox

% Orbit frame L and nominal attitude: +z nadir, -y towards the Sun
R1 = @(a) [1 0 0; 0 cos(a) sin(a); 0 -sin(a) cos(a)];
R3 = @(a) [cos(a) sin(a) 0; -sin(a) cos(a) 0; 0 0 1];
A_ON0 = R3(init.theta0 + orb.omega*deg)*R1(orb.i*deg)*R3(orb.Omega*deg);
S_N0 = [1; 0; 0];

orb.s_sun = sign(A_ON0(3,:)*S_N0);
s = orb.s_sun;
orb.A_LO = [ 0  s  0;
             0  0 -s;
            -1  0  0];

ref.A_BL = eye(3);
ref.w_L = orb.A_LO*[0; 0; orb.n]; % [rad/s] LVLH rate, in LVLH
ref.w_B = ref.A_BL*ref.w_L;
clear R1 R3 A_ON0 S_N0 s

% Spacecraft
sc.m  = 6544e-3; % [kg]
sc.Lx = 0.2263;  sc.Ly = 0.10;  sc.Lz = 0.3405;   % [m]
sc.I  = diag([sc.m*(sc.Ly^2 + sc.Lz^2)/12, ...
              sc.m*(sc.Lx^2 + sc.Lz^2)/12, ...
              sc.m*(sc.Lx^2 + sc.Ly^2)/12]);      % [kg m^2]

sc.r_CM = [5e-3; 5e-3; 5e-3]; % [m] centre of mass wrt geometric centre
% Body faces only (+x, +y, -x, -y, +z, -z), solar cells on the -y face
sc.N = [1 0 0; 0 1 0; -1 0 0; 0 -1 0; 0 0 1; 0 0 -1];
sc.A = [sc.Ly*sc.Lz; sc.Lx*sc.Lz; sc.Ly*sc.Lz; sc.Lx*sc.Lz; sc.Lx*sc.Ly; sc.Lx*sc.Ly]; % [m^2]
sc.r = sc.N.*[sc.Lx sc.Ly sc.Lz]/2 - sc.r_CM.'; % [m] face centres wrt centre of mass

% Disturbance torques
GG.n = orb.n;

SRP.P  = 1358/299792458;
SRP.pS = [0.5; 0.5; 0.5; 0.1; 0.5; 0.5];
SRP.pD = 0.1*ones(6,1);

Drag.Cd = 2.2;

Tmag.j = 0.1*[1; 1; 1]; % [A m^2] residual dipole
Tmag.igrf = igrf_init(init.epoch, 'IGRF14coeffs.xlsx');
i1 = Tmag.igrf.n == 1;
Tmag.B_max = 2*norm([Tmag.igrf.G(i1); Tmag.igrf.H(i1)])*1e-9 ...
             *(Tmag.igrf.a/(orb.a*(1 - orb.e)))^3; % [T] dipole field at the pole
clear i1

% Sensors
rng(init.seed);

% Magnetometer (AAC MAG-3, 5 V):  b_m(k) = SF*A_mis*b_B(k-1) + bias + sig*n(k)
mag.S = 5/60e-6; % [V/T] sensitivity
mag.D = 100e-12; % [T/sqrt(Hz)]
mag.Ts = 0.2;
mag.b0 = 0.025/mag.S; % [T]
mag.mis = 1*deg;
mag.acc = 0.0075;
mag.sig = mag.D/sqrt(2*mag.Ts);
mag.bias = mag.b0*urand(3);
mag.A_mis = eye(3) - skew(mag.mis*urand(3));
mag.seed = randi(2^31-2, 3, 1);
mag.SF = diag(1 + mag.acc*urand(3)); % scale factor

% Sun sensor:  s_m(k) = unit(A_mis*unit(S_B(k-1)) + sig*n(k))
sunsen.FOV = 60; % [deg] field of view, as ]-FOV;FOV[
sunsen.Ts = 0.2;
sunsen.D = 1.745e-3;
sunsen.mis = 0.1*deg;
sunsen.sig = sunsen.D;
sunsen.A_mis = expm(-skew(sunsen.mis*urand(3)));
sunsen.seed = randi(2^31-2, 3, 1);
sunsen.n = [0; -1; 0];                 % boresight in body frame (-y, towards the Sun)
sunsen.A_SB = diag([-1 -1 1]);         % body -> sensor frame (boresight on +y_S, as the FOV block expects)

% Magnetorquers (CubeSpace CR0012)
mtq.R = 36.5;
mtq.k = 8.6;
mtq.V_bus = 5;
mtq.m_max = mtq.k*mtq.V_bus/mtq.R; % [A m^2] voltage limit
mtq.Ts_ctrl = 1;
mtq.V_res_pwm = 2*mtq.V_bus/2^8;
mtq.SF = diag(1 + 0.025*urand(3));
mtq.A_mis = eye(3) - skew(1*deg*urand(3));
mtq.m_res = 0.005*urand(3);
mtq.T_cycle = mtq.Ts_ctrl;
mtq.duty = 1 - mag.Ts/mtq.T_cycle;
mtq.Ts_pwm = mag.Ts; % [s] step of the on/off pulse (off one magnetometer sample per cycle)

% Inertia wheel (Blue Canyon RWp500)
rw.h_max = 0.5;
rw.T_max = 0.025;
rw.a_w = [0; 1; 0];                    % spin axis along +y (orbit normal: pitch wheel)
rw.Om_max = 5000;
rw.I_w = rw.h_max/(rw.Om_max*pi/30);
rw.Om0 = 0;

% Attitude determination (magnetometer + Sun sensor, Wahba SVD)
AD.Ts = 1;
AD.sig_mag = 1.5*deg;
AD.sig_ss = 0.15*deg;
AD.alpha_mag = (1/AD.sig_mag^2)/(1/AD.sig_mag^2 + 1/AD.sig_ss^2);
AD.alpha_sun = 1 - AD.alpha_mag;
AD.cos_gmax = cos(30*deg);
AD.N_w = 1;
AD.tau_w = 0.5;
AD.beta_w = exp(-AD.Ts/AD.tau_w);
AD.A0 = eye(3);
AD.w0 = [0; 0; 0];
AD.w_max = 0.35; % [rad/s] cap on the propagated rate

%% Detumbling
% Tip-off: random attitude, 10 deg/s per axis
init.seed_tipoff = 4;
rng(init.seed_tipoff);
init.A0 = expm(skew(pi*urand(3)));
init.w0 = 10*deg*sign(urand(3)); % [rad/s]
clear skew urand

% B-dot gain (no saturation at the start)
detumb.k_b = mtq.duty*mtq.m_max/(norm(init.w0)*Tmag.B_max); % [A m^2 s/T]

% End of phase
detumb.w_end = 0.5*deg; % [rad/s] on |w_est|
detumb.w_end_bdot = 1*deg; % [rad/s] on |b_dot|/|b|
detumb.t_min = 140; % [s]
detumb.t_max = 3*orb.T; % [s] B-dot switched off at the latest

%% Pointing
% Residual dipole compensation (10 % calibration error)
rng(2);
Tmag.j_est = Tmag.j.*(1 + 0.1*(2*rand(3,1) - 1))/mtq.duty; % [A m^2]

% End of phase
point.err_end = 20*deg; % [rad]
point.w_end = 0.05*deg; % [rad/s]
point.w_max = 3*deg; % [rad/s] back to the B-dot above this rate

% Torque available from the coils (50 % margin) and worst disturbance torque
I_d = diag(sc.I); % [kg m^2]
T_av = 0.5*mtq.duty*mtq.m_max*Tmag.B_max/2; % [N m] field at the equator
Td = 1.5*orb.n^2*(max(I_d) - min(I_d)) ...                % gravity gradient
     + norm(Tmag.j - mtq.duty*Tmag.j_est)*Tmag.B_max ...  % residual dipole
     + SRP.P*1.5*sc.A(4)*norm(sc.r_CM);                   % SRP on the -y face
if Td >= T_av
    error('Td = %.2e N m >= T_av = %.2e N m: not enough torque from the coils', Td, T_av);
end

% PD gains, coils only: Kp = I*wn^2, Kd = 2*xi*I*wn, same Kp on the three axes
point.xi = 0.7;
point.alpha_max = 10*deg; % [rad] max steady-state error
Kp_min = Td/point.alpha_max;
Kp_max = (T_av - Td)/point.err_end; % no coil saturation below err_end
if Kp_min > Kp_max
    warning('Pointing: Kp_min = %.2e > Kp_max = %.2e', Kp_min, Kp_max);
end
point.wn = sqrt(sqrt(Kp_min*Kp_max)./I_d); % [rad/s]
point.Kp = diag(I_d.*point.wn.^2);
point.Kd = diag(2*point.xi*I_d.*point.wn);
point.n_ctrl = [0; 0; 0]; % no wheel

%% Targeting
target.err_req = 3.2; % [deg] requirement
target.w_req = 5.5e-6/41.25e-3/0.1; % [rad/s] 1 pixel per frame (pixel/focal length/frame time)

% Wheel bias and spin-up
rw.h_bias = -0.04*orb.s_sun; % [N m s] +0.04 along the orbit normal
rw.M_d = 1e-5; % [N m] spin-up torque
rw.h_tol = 2e-4; % [N m s] dead zone
rw.t_spin = abs(rw.h_bias)/rw.M_d; % [s]

% PD gains: roll and yaw on the coils as in Pointing, pitch on the wheel
target.xi = point.xi;
target.wn = [point.wn(1); 40*orb.n; point.wn(3)]; % [rad/s]
target.Kp = diag(I_d.*target.wn.^2);
target.Kd = diag(2*target.xi*I_d.*target.wn);
target.n_ctrl = rw.a_w;

% Roll/yaw cross-coupling: damps the precession of the wheel momentum
target.k_c = 2e-5; % [N m/rad]
target.Kp(1,3) = -target.k_c*sign(rw.h_bias);
target.Kp(3,1) =  target.k_c*sign(rw.h_bias);

% Phase in which the wheel is spun up
rw.spin_start = 'targeting'; % 'pointing' or 'targeting'
switch rw.spin_start
    case 'pointing'
        rw.h_acq = rw.h_bias;
        point.Kp = target.Kp;  point.Kd = target.Kd;  point.n_ctrl = target.n_ctrl;
    case 'targeting'
        rw.h_acq = 0;
    otherwise
        error('rw.spin_start must be pointing or targeting');
end

% Design checks: steady-state error, phase margin, controllability, observability
fprintf('Td = %.2e N m, T_av = %.2e N m\n', Td, T_av);
ax = {'roll', 'pitch', 'yaw'};
name = {'Pointing', 'Targeting'};
ctrl = {point, target};
h_n = [abs(rw.h_acq), abs(rw.h_bias)]*orb.n; % [N m/rad] wheel stiffness on roll and yaw
for p = 1:2
    for k = 1:3
        Kp = ctrl{p}.Kp(k,k);  Kd = ctrl{p}.Kd(k,k);  I = I_d(k);
        alpha_ss = Td/(Kp + h_n(p)*(k ~= 2))/deg;
        wc = sqrt((Kd^2 + sqrt(Kd^4 + 4*I^2*Kp^2))/(2*I^2)); % |L(j wc)| = 1
        A_ss = [0 1; 0 0];  B_ss = [0; 1/I];  C_ss = [1 0];
        fprintf('%-9s %-5s: Kp = %.2e, Kd = %.2e, alpha_ss = %.2f deg, PM = %.1f deg, rank Co = %d, rank Ob = %d\n', ...
                name{p}, ax{k}, Kp, Kd, alpha_ss, atan2(Kd*wc, Kp)/deg, ...
                rank([B_ss A_ss*B_ss]), rank([C_ss; C_ss*A_ss]));
    end
end
clear ax name ctrl h_n p k Kp Kd I alpha_ss wc A_ss B_ss C_ss

%% Simulation
out = sim('Simulation_SAD_Project', 'StopTime', num2str(init.tend, 10));

% Start of each phase
phase.t_det = NaN;  phase.t_p3 = NaN; % [s] end of detumbling, start of targeting
k = find(squeeze(out.det_done.Data) > 0.5, 1);
if ~isempty(k), phase.t_det = out.det_done.Time(k); end
k = find(squeeze(out.p3.Data) > 0.5, 1);
if ~isempty(k), phase.t_p3 = out.p3.Time(k); end

if strcmp(rw.spin_start, 'pointing')
    phase.t_bias = phase.t_det + rw.t_spin; % [s] wheel at its bias
else
    phase.t_bias = phase.t_p3 + rw.t_spin;
end
phase.t_req = init.tend - 2*orb.T; % [s] requirements checked on the last 2 orbits

fprintf('Detumbling: %.0f s (%.2f orbits)\n', phase.t_det, phase.t_det/orb.T);
fprintf('Pointing:   %.0f s (%.2f orbits)\n', phase.t_p3 - phase.t_det, (phase.t_p3 - phase.t_det)/orb.T);
if phase.t_det >= detumb.t_max
    warning('Detumbling did not converge: ended by detumb.t_max');
end
if ~(phase.t_bias <= phase.t_req)
    warning('Targeting not settled 2 orbits before the end: increase init.tend');
end

%% Plots

%clear; close all hidden
plot_figures(out, sc, ref, Tmag, mag, sunsen, mtq, rw, detumb, point, target, phase);