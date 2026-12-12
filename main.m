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
%
% Body frame B (nominal pointing):
%   +z towards the Earth (nadir)      -> long axis, smallest inertia (gravity gradient stable)
%   -y towards the Sun                -> Sun sensor boresight, solar panel cells, wheel axis
%   +x = y x z, along the orbit track -> smallest face in the flow

clear; close all hidden

skew  = @(d) [0 -d(3) d(2); d(3) 0 -d(1); -d(2) d(1) 0];
urand = @(k) 2*rand(k,1) - 1;            % k uniform random numbers in [-1, 1]

%% Initial conditions and simulation settings
init.epoch = datetime(2027,3,20,0,0,0);  % t = 0 of the simulation (UTC), vernal equinox
init.theta0 = 0; % [rad] initial true anomaly
init.seed = 1; % random seed of the sensor/actuator errors

%% Orbit (Keplerian)
orb.a = 6378 + 550; % [km]
orb.e = 0.002;
orb.i = 96.7; % [deg]
orb.Omega = 270.245; % [deg]
orb.omega = 30; % [deg]
orb.mu = 398600;  
orb.n = sqrt(orb.mu/orb.a^3); % [rad/s] mean motion
orb.T = 2*pi/orb.n; % [s] period

% orb.A_LO (orbit frame L used by the Orbit block) is set in the nominal attitude section.

init.tend = 3*orb.T; % [s] 10 orbits

%% Earth and Sun
earth.Re = 6378; % [km]
earth.nE = 2*pi/(24*60*60); 

sun.au = 149597870.7; % [km]
sun.eps = 23.45; 
sun.nS = 2*pi/(365.25*24*60*60); 
sun.phi = 0; % Earth's position: 20/03/2027 vernal equinox

%% Orbit frame L and nominal attitude: +z nadir, -y towards the Sun
R1 = @(a) [1 0 0; 0 cos(a) sin(a); 0 -sin(a) cos(a)];
R3 = @(a) [cos(a) sin(a) 0; -sin(a) cos(a) 0; 0 0 1];
A_ON0 = R3(init.theta0 + orb.omega*pi/180)*R1(orb.i*pi/180)*R3(orb.Omega*pi/180);
S_N0 = [1; 0; 0];

orb.s_sun = sign(A_ON0(3,:)*S_N0); 
s = orb.s_sun;
orb.A_LO = [ 0  s  0; 
             0  0 -s; 
            -1  0  0];

ref.A_BL = eye(3);
%ref.w_B = ref.A_BL*orb.A_LO*[0; 0; orb.n]; 
ref.w_B = ref.A_BL*orb.A_LO*[25 25 25]; 

init.A0 = ref.A_BL*orb.A_LO*A_ON0;
init.w0 = ref.w_B + [1e-4; 0; 1e-4];
clear R1 R3 A_ON0 S_N0 s

%% Spacecraft
sc.m  = 6672e-3; % [kg]
sc.Lx = 0.2263;  sc.Ly = 0.10;  sc.Lz = 0.3405;   % [m]
sc.I  = diag([sc.m*(sc.Ly^2 + sc.Lz^2)/12, ...
              sc.m*(sc.Lx^2 + sc.Lz^2)/12, ...
              sc.m*(sc.Lx^2 + sc.Ly^2)/12]);      % [kg m^2]

sc.r_CM = [5e-3; 5e-3; 5e-3]; % [m] centre of mass wrt geometric centre
% Surfaces 1-6: body faces. Surfaces 7-10: front (-y, cells towards the Sun) and back (+y)
% of the two solar panels, deployed along +x and -x (edge-on to the velocity).
sc.N = [ 1 0 0; 0 1 0; -1 0 0; 0 -1 0; 0 0 1; 0 0 -1;
         0 -1 0; 0 1 0; 0 -1 0; 0 1 0];
sc.A = [sc.Ly*sc.Lz; sc.Lx*sc.Lz; sc.Ly*sc.Lz; sc.Lx*sc.Lz; sc.Lx*sc.Ly; sc.Lx*sc.Ly;
        0.12; 0.12; 0.12; 0.12]; % [m^2]
r_geom = [ sc.Lx/2 0 0; 0 sc.Ly/2 0; -sc.Lx/2 0 0; 0 -sc.Ly/2 0; 0 0 sc.Lz/2; 0 0 -sc.Lz/2;
           0.45 0 0; 0.45 0 0; -0.45 0 0; -0.45 0 0];
sc.r = r_geom - sc.r_CM.'; % [m] face centres wrt centre of mass
clear r_geom

%% Disturbance torques
GG.n = orb.n; 

SRP.P  = 1358/299792458; 
SRP.pS = [0.5*ones(6,1); 0.1*ones(4,1)];
SRP.pD = [0.1*ones(6,1); 0.1*ones(4,1)];

Drag.Cd = 2.2;

Tmag.j = 0.05*[1; 1; 1]; 
Tmag.igrf = igrf_init(init.epoch, 'IGRF14coeffs.xlsx');

%% Sensors
rng(init.seed);

% Magnetometer:  b_m(k) = A_mis*b_B(k-1) + bias + sig*n(k)
mag.D = 1.2e-11; 
mag.Ts = 0.1;
mag.b0 = 2.5e-7;
mag.mis = deg2rad(1);
mag.sig = mag.D/sqrt(2*mag.Ts); 
mag.bias = mag.b0*urand(3);
mag.A_mis = eye(3) - skew(mag.mis*urand(3));
mag.seed = randi(2^31-2, 3, 1);

% Sun sensor:  s_m(k) = unit( A_mis*unit(S_B(k-1)) + sig*n(k) )
sunsen.FOV = 60; % [deg] field of view, as ]-FOV;FOV[
sunsen.Ts = 0.2;
sunsen.D = 1.745e-3; 
sunsen.mis = deg2rad(0.1); 
sunsen.sig = sunsen.D; 
sunsen.A_mis = expm(-skew(sunsen.mis*urand(3)));
sunsen.seed = randi(2^31-2, 3, 1);
sunsen.n = [0; -1; 0];                 % boresight in body frame (-y, towards the Sun)
sunsen.A_SB = diag([-1 -1 1]);         % body -> sensor frame (boresight on +y_S, as the FOV block expects)

%% Actuators
% Magnetorquers (CubeSpace CR0012)
mtq.R = 36.5;
mtq.k = 8.6; 
mtq.V_bus = 5; 
mtq.Ts_ctrl = 1;
mtq.V_res_pwm = 2*mtq.V_bus/2^8;
mtq.SF = diag(1 + 0.025*urand(3));
mtq.A_mis = eye(3) - skew(deg2rad(1)*urand(3));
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
rw.k_s = 1e-3;
rw.h_bias = -0.3;
rw.h_nom = 0;

%% Attitude determination (magnetometer + Sun sensor, Wahba SVD)
AD.Ts = 1;
AD.sig_mag = 1.5*pi/180;
AD.sig_ss = 0.15*pi/180;
AD.alpha_mag = (1/AD.sig_mag^2)/(1/AD.sig_mag^2 + 1/AD.sig_ss^2);
AD.alpha_sun = 1 - AD.alpha_mag;
AD.cos_gmax = cos(30*pi/180);
AD.N_w = 10;
AD.tau_w = 30;
AD.beta_w = exp(-AD.Ts/AD.tau_w);
AD.A0 = eye(3); 
AD.w0 = [0; 0; 0];
AD.w_max = 0.35;   % [rad/s] cap on the propagated rate (~2x the tip-off rate): the 1 s Euler step diverges at high rate

%% =====================================================================
%% 1. PHASE 1 - DETUMBLING (B-dot)
%% =====================================================================
% The parameters above stay the same.
% Detumbling ends when |w_est| < w_end_det, AD is valid and t >= t_min_det
% (document, section 4.1), or at t_max_det at the latest. The model then latches
% det_done, switches the B-dot off and the simulation continues up to init.tend.

% Quantities used below, taken from the parameters above
deg   = pi/180;                          % [rad/deg]
T     = orb.T;                           % [s] orbital period
tau_w = AD.tau_w;                        % [s] AD rate filter time constant
w_tipoff = 10;                           % [deg/s] tip-off rate per axis
m_max_mtq = mtq.k*mtq.V_bus/mtq.R*ones(3,1);         % [A m^2] max dipole of each coil (voltage limit)
duty_mtq = mtq.duty;                     % [-] fraction of the cycle with the coils on
Ts_ctrl_mtq = mtq.Ts_ctrl;               % [s] control sample time
j_B_est = zeros(3,1);                    % [A m^2] estimated residual dipole (no compensation)
i1 = Tmag.igrf.n == 1;                   % IGRF dipole terms
B_max = 2*sqrt(sum(Tmag.igrf.G(i1).^2 + Tmag.igrf.H(i1).^2))*1e-9 ...
        *(Tmag.igrf.a/(orb.a*(1 - orb.e)))^3;        % [T] dipole field at the pole, at perigee

%% 1.1 Initial conditions
rng(1);
t0     = 0;                              % [s]
theta0 = 0;                              % [rad]   true anomaly
A0     = expm(skew(pi*urand(3)));        % [-]     random attitude
w0     = w_tipoff*deg*sign(urand(3));    % [rad/s] 10 deg/s per axis
h_w0   = 0;                              % [N m s] wheel off
A_AD0  = eye(3);                         % [-]
w_AD0  = [0; 0; 0];                      % [rad/s]

% Passed to the library blocks
init.theta0 = theta0;  init.A0 = A0;  init.w0 = w0;
rw.Om0 = h_w0/rw.I_w*30/pi;              % [rpm]
AD.A0  = A_AD0;  AD.w0 = w_AD0;

clear skew urand

%% 1.2 B-dot parameters
m_max_bdot = min(m_max_mtq);                         % [A m^2] coil limit
k_b = duty_mtq*m_max_bdot/(norm(w0)*B_max);          % [A m^2 s/T] no saturation at start

%% 1.3 End of phase
w_end_det = 0.5*deg;                     % [rad/s] threshold on |w_est|
% TEST MODE: B-dot kept on for the whole run (end of detumbling disabled).
% Normal values: t_min_det = 4.6*tau_w (~140 s), t_max_det = 3*T.
detumble_forever = true;
if detumble_forever
    t_min_det = Inf;                     % end test never true -> det_done stays 0
    t_max_det = Inf;
else
    t_min_det = 4.6*tau_w;               % [s] AD rate filter settled (~140 s)
    t_max_det = 3*T;                     % [s] latest end of detumbling (B-dot switched off)
end

%% 1.4 Simulation (runs up to init.tend, detumbling is the first part)
out1 = sim('Simulation_SAD_Project', 'StopTime', num2str(init.tend));
R1 = getCommonResults(out1, t0);

d = squeeze(out1.det_done.Data) > 0.5;
k_det = find(d, 1);
if isempty(k_det)
    t_det = out1.tout(end);              % [s] B-dot on until the end of the run
    fprintf('B-dot on for the whole run (%.2f orbits)\n', t_det/T);
else
    t_det = out1.det_done.Time(k_det);   % [s] end of detumbling (from t0)
    if t_det >= t_max_det - AD.Ts
        warning('Detumbling did not converge: ended by t_max_det');
    end
end
S1 = getStateAt(out1, t0, t_det);        % initial state of Phase 2

fprintf('Detumbling time = %.0f s (%.2f orbits)\n', t_det, t_det/T);
fprintf('Final |w| true  = %.3f deg/s, estimated = %.3f deg/s\n', ...
        norm(S1.w)/deg, norm(S1.w_est)/deg);

%% 1.5 Plots
figure('Name','Phase 1 - angular velocity');
plot(R1.t_w/60, R1.w/deg); hold on;
plot(R1.t_w/60, vecnorm(R1.w,2,2)/deg, 'k', 'LineWidth', 1.5);
yline(w_end_det/deg, '--r', 'threshold');
xline(t_det/60, '--k', 'end of detumbling');
grid on; xlabel('Time [min]'); ylabel('\omega [deg/s]');
legend('\omega_x','\omega_y','\omega_z','|\omega|');
title('Detumbling: angular velocity');

[t_m, m_act] = getVector3(out1.get('m_act'));
figure('Name','Phase 1 - dipole');
plot(t_m/60, m_act); hold on;
yline(m_max_bdot, '--r'); yline(-m_max_bdot, '--r');
grid on; xlabel('Time [min]'); ylabel('m [A m^2]'); legend('x','y','z');
title('Detumbling: magnetorquer dipole');

%% Checks on the Phase 1 run (disturbances, sensors, attitude determination)
out = out1;
r_b = out.r_B.Data; theta = out.theta.Data;
time = out.tout;

%% Disturbance torques
t = out.M_gg.Time;

Mgg  = vecnorm(asNxN(out.M_gg),  2, 2);
Msrp = vecnorm(asNxN(out.M_srp), 2, 2);
Mdrag = vecnorm(asNxN(out.M_drag), 2, 2);
Mmag = vecnorm(asNxN(out.M_mag), 2, 2);

figure('Name', 'Disturbance torques');
semilogy(t, Mgg, 'LineWidth', 1.2); hold on
semilogy(t, Msrp, 'LineWidth', 1.2);
semilogy(t, Mdrag, 'LineWidth', 1.2);
semilogy(t, Mmag, 'LineWidth', 1.2);
grid on
xlabel('t [s]');
ylabel('||M|| [N m]');
legend('M_{gg}', 'M_{srp}', 'M_{drag}', 'M_{mag}', 'Location', 'best');

%% Sensor check
b_m = asNx3(out.b_measured);  b_t = asNx3(out.b_true);   
s_m = asNx3(out.S_measured);  s_t = asNx3(out.s_true);
ang_m = out.ang_measured;
t_b = out.b_measured.Time;    t_s = out.S_measured.Time;

res = b_m(2:end,:) - (mag.A_mis*b_t(1:end-1,:).').' - mag.bias.';
res = res(any(b_m(2:end,:), 2), :);      % keep only samples taken with the coils off
fprintf('Magnetometer noise std x/y/z = %.3g / %.3g / %.3g T (expected %.3g T)\n', std(res), mag.sig);

ang_sun = acosd(min(1, sum(s_m(2:end,:).*s_t(1:end-1,:), 2)));
fprintf('Sun sensor error: mean %.3f deg, max %.3f deg\n', mean(ang_sun), max(ang_sun));

figure('Name', 'Magnetometer');
ax = 'xyz';
for k = 1:3
    subplot(3,1,k);
    plot(t_b, b_t(:,k)*1e9, t_b, b_m(:,k)*1e9, '--'); grid on
    ylabel(['b_' ax(k) ' [nT]']);
end
xlabel('t [s]'); legend('true', 'measured');

ang_t = acosd(max(-1, min(1, s_t*sunsen.n)));   % true angle n_SS / S
ang_m = acosd(max(-1, min(1, s_m*sunsen.n)));   % measured angle (degrees, not the vector)
% ang_m_FOV = squeeze(out.ang_measured.Data);      % FOV-gated output of the block (held outside 70 deg)

figure('Name', 'Sun sensor angle');
subplot(2,1,1);
plot(t_s, ang_t, t_s, ang_m, '--'); grid on
ylabel('\angle(n_{SS}, S) [deg]'); legend('true', 'measured');
subplot(2,1,2);
plot(t_s(2:end), ang_m(2:end) - ang_t(1:end-1)); grid on   % latency-aligned error
xlabel('t [s]'); ylabel('measured - true [deg]');

%% Attitude determination: w vs w_est
w_t = asNx3(out.w); t_w  = out.w.Time;
w_e = asNx3(out.w_est); t_we = out.w_est.Time;
t_v = out.AD_valid.Time;
v = squeeze(out.AD_valid.Data) > 0.5;

% Zones
k_sw = find(diff(v) ~= 0) + 1;
t_beg = [t_v(1); t_v(k_sw)];
t_end = [t_v(k_sw); t_v(end)];
z_ok = v([1; k_sw]);% valid or invalid, per zone

figure('Name', 'Angular velocity: true vs estimated');
for k = 1:3
    subplot(3,1,k); hold on
    h = plot(t_w, w_t(:,k), 'LineWidth',1.75);
    he = stairs(t_we, w_e(:,k), '--', 'LineWidth',1.75);
    grid on; xlim([t_v(1) t_v(end)]);
    yl = ylim;
    shade(t_beg(z_ok),  t_end(z_ok),  yl, [0.2 0.8 0.2]);%green
    shade(t_beg(~z_ok), t_end(~z_ok), yl, [0.9 0.2 0.2]);%red
    ylim(yl); set(gca, 'Layer', 'top');
    uistack([h he], 'top'); % curves above the shading
    ylabel(['\omega_' ax(k) ' [rad/s]']);
end
xlabel('t [s]');
legend([h he], 'true', 'estimated');

% w estimation error (from the first valid fix)
w_t_i = interp1(t_w, w_t, t_we);                              % true w on the AD time grid
v     = interp1(out.AD_valid.Time, double(squeeze(out.AD_valid.Data)), t_we, 'previous') > 0.5;
err   = vecnorm(w_e - w_t_i, 2, 2);
k0    = find(v, 1);                                           % first valid fix

figure('Name', 'w estimation error');
semilogy(t_we(k0:end), err(k0:end)); grid on
xlabel('t [s]'); ylabel('|\omega_{est} - \omega| [rad/s]');
idx = (1:numel(err))' >= k0;                 % from the first valid fix
fprintf('RMS error  valid: %.2e rad/s   outage: %.2e rad/s\n', ...
    sqrt(mean(err(v & idx).^2)), sqrt(mean(err(~v & idx).^2)));


function X = asNx3(ts)
X = squeeze(ts.Data);
if size(X,1) == 3 && size(X,2) ~= 3, X = X.'; end
end

function [t, X] = getVector3(ts)
% time and N x 3 data of a logged 3-vector
t = ts.Time;
X = asNx3(ts);
end

function R = getCommonResults(out, t0)
% time histories shared by all phases (time from the mission start)
[R.t_w,  R.w]     = getVector3(out.w);       R.t_w  = R.t_w + t0;
[R.t_we, R.w_est] = getVector3(out.w_est);   R.t_we = R.t_we + t0;
R.t_v   = out.AD_valid.Time + t0;
R.valid = squeeze(out.AD_valid.Data) > 0.5;
end

function S = getStateAt(out, t0, t)
% state at time t (from the start of the run), used as the initial state of the next phase
last = @(ts) find(ts.Time <= t + 1e-9, 1, 'last');
S.t     = t0 + t;
[tw, w]   = getVector3(out.w);      S.w     = w(find(tw <= t + 1e-9, 1, 'last'), :).';
[twe, we] = getVector3(out.w_est);  S.w_est = we(find(twe <= t + 1e-9, 1, 'last'), :).';
S.A     = out.A_BN.Data(:,:,last(out.A_BN));
S.A_est = out.A_BN_est.Data(:,:,last(out.A_BN_est));
h = squeeze(out.h_rw.Data);         S.h_w   = h(last(out.h_rw));
th = squeeze(out.theta.Data);       S.theta = th(last(out.theta));
end

function X = asNxN(ts)
X = squeeze(ts.Data);
if isrow(X)
    X = X.';
elseif size(X,1) < size(X,2)
    X = X.';
end
end

function shade(t0, t1, yl, c)
if isempty(t0), return; end
X = [t0 t1 t1 t0].';                                 % one column per zone
Y = repmat([yl(1) yl(1) yl(2) yl(2)].', 1, numel(t0));
patch(X, Y, c, 'FaceAlpha', 0.15, 'EdgeColor', 'none', 'HandleVisibility', 'off');
end