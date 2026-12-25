function plot_figures(out, sc, ref, Tmag, mag, sunsen, mtq, rw, detumb, point, target, phase)
% All the figures, in the order of the report: disturbances, sensors, attitude
% determination, control loops, detumbling, pointing, targeting, complete simulation.

deg = pi/180;
ax = 'xyz';

% Data used by several figures
[t_w, w_t] = getVector3(out.w);              % true angular velocity [rad/s]
[t_we, w_e] = getVector3(out.w_est);         % estimated angular velocity [rad/s]
[t_m, m_act] = getVector3(out.m_act);        % dipole of the coils [A m^2]
t_A = out.A_BL.Time;  A_BL = out.A_BL.Data;
tr = squeeze(A_BL(1,1,:) + A_BL(2,2,:) + A_BL(3,3,:));
err = acosd(max(-1, min(1, (tr - 1)/2)));    % true pointing error [deg]
w_LB = A_BL(:,1,:)*ref.w_L(1) + A_BL(:,2,:)*ref.w_L(2) + A_BL(:,3,:)*ref.w_L(3);
w_rel = w_t - interp1(t_A, squeeze(w_LB).', t_w, 'nearest', 'extrap'); % rate wrt LVLH [rad/s]
t_det = phase.t_det;  t_p3 = phase.t_p3;  t_req = phase.t_req;
if isnan(t_det), t_det = t_w(end); end       % detumbling never finished

%% Disturbance torques
t = out.M_gg.Time;
Mgg = vecnorm(asNxN(out.M_gg), 2, 2);
Msrp = vecnorm(asNxN(out.M_srp), 2, 2);
Mdrag = vecnorm(asNxN(out.M_drag), 2, 2);
Mmag = vecnorm(asNxN(out.M_mag), 2, 2);

figure('Name', 'Disturbance torques');
semilogy(t, Mgg, 'LineWidth', 1.2); hold on
semilogy(t, Msrp, 'LineWidth', 1.2);
semilogy(t, Mdrag, 'LineWidth', 1.2);
semilogy(t, Mmag, 'LineWidth', 1.2);
grid on
xlabel('t [s]'); ylabel('disturbance torque ||M|| [N m]');
legend('gravity gradient', 'solar radiation pressure', 'air drag', 'magnetic (residual dipole)', 'Location', 'best');

f_res = norm(Tmag.j - mtq.duty*Tmag.j_est)/norm(Tmag.j);        % residual dipole after compensation
fprintf('Disturbance torque of the run: %.2e N m\n', max(Mgg) + max(Msrp) + max(Mdrag) + f_res*max(Mmag));

%% Sensors
b_m = asNx3(out.b_measured);  b_t = asNx3(out.b_true);  t_b = out.b_measured.Time;
s_m = asNx3(out.S_measured);  s_t = asNx3(out.s_true);  t_s = out.S_measured.Time;
on = any(b_m, 2);                                               % samples taken with the coils off

figure('Name', 'Magnetometer');
for k = 1:3
    subplot(3,1,k);
    plot(t_b, b_t(:,k)*1e9, t_b(on), b_m(on,k)*1e9, '.', 'MarkerSize', 2); grid on
    ylabel(['b_' ax(k) ' [nT]']);
end
xlabel('t [s]'); legend('true field (body axes)', 'magnetometer output');

res = b_m(2:end,:) - (mag.SF*mag.A_mis*b_t(1:end-1,:).').' - mag.bias.';
fprintf('Magnetometer noise std x/y/z = %.3g / %.3g / %.3g T (expected %.3g T)\n', std(res(on(2:end),:)), mag.sig);

ang_t = acosd(max(-1, min(1, s_t*sunsen.n)));                   % angle n_SS / S
ang_m = acosd(max(-1, min(1, s_m*sunsen.n)));

figure('Name', 'Sun sensor angle');
subplot(2,1,1);
plot(t_s, ang_t, t_s, ang_m, '--'); grid on
ylabel('boresight-Sun angle [deg]'); legend('true Sun direction', 'Sun sensor output');
subplot(2,1,2);
plot(t_s(2:end), ang_m(2:end) - ang_t(1:end-1)); grid on        % latency-aligned error
xlabel('t [s]'); ylabel('sensor - true angle [deg]');

ang_sun = acosd(min(1, sum(s_m(2:end,:).*s_t(1:end-1,:), 2)));
fprintf('Sun sensor error: mean %.3f deg, max %.3f deg\n', mean(ang_sun), max(ang_sun));

%% Attitude determination
t_v = out.AD_valid.Time;
v = squeeze(out.AD_valid.Data) > 0.5;
k_sw = find(diff(v) ~= 0) + 1;
t_beg = [t_v(1); t_v(k_sw)];
t_end = [t_v(k_sw); t_v(end)];
z_ok = v([1; k_sw]);                                            % valid or invalid, per zone

figure('Name', 'Angular velocity: true vs estimated');
for k = 1:3
    subplot(3,1,k); hold on
    h = plot(t_w, w_t(:,k), 'LineWidth', 1.75);
    he = stairs(t_we, w_e(:,k), '--', 'LineWidth', 1.75);
    grid on; xlim([t_v(1) t_v(end)]);
    yl = ylim;
    shade(t_beg(z_ok), t_end(z_ok), yl, [0.2 0.8 0.2]);         % green
    shade(t_beg(~z_ok), t_end(~z_ok), yl, [0.9 0.2 0.2]);       % red
    ylim(yl); set(gca, 'Layer', 'top');
    uistack([h he], 'top');                                     % curves above the shading
    ylabel(['\omega_' ax(k) ' [rad/s]']);
    if k == 1, title('green: attitude measured (AD valid), red: attitude propagated (AD not valid)'); end
end
xlabel('t [s]'); legend([h he], 'true rate (dynamics)', 'rate estimated on board');

v = interp1(t_v, double(v), t_we, 'previous') > 0.5;
err_w = vecnorm(w_e - interp1(t_w, w_t, t_we), 2, 2);
k0 = find(v, 1);                                                % first valid fix
idx = (1:numel(err_w))' >= k0;

figure('Name', 'Angular velocity estimation error');
semilogy(t_we(idx), err_w(idx)); grid on
xlabel('t [s]'); ylabel('|\omega_{estimated} - \omega_{true}| [rad/s]');
fprintf('RMS error  valid: %.2e rad/s   outage: %.2e rad/s\n', ...
        sqrt(mean(err_w(v & idx).^2)), sqrt(mean(err_w(~v & idx).^2)));

A_e = out.A_BN_est.Data;  t_e = out.A_BN_est.Time;
A_t = out.A_BN.Data;
i_e = interp1(t_A, 1:numel(t_A), t_e, 'nearest', 'extrap');     % same times in the true attitude
err_AD = zeros(numel(t_e), 3);                                  % estimated wrt true [deg]
err_est = zeros(numel(t_e), 3);                                 % estimated wrt LVLH [deg]
for k = 1:numel(t_e)
    D = A_e(:,:,k)*A_t(:,:,i_e(k)).';
    err_AD(k,:) = smallAngles(D);
    err_est(k,:) = smallAngles(D*A_BL(:,:,i_e(k)));
end

figure('Name', 'Attitude determination error');
plot(t_e(idx), err_AD(idx,:)); grid on
xlabel('t [s]'); ylabel('estimated wrt true attitude [deg]');
legend('about x (roll)', 'about y (pitch)', 'about z (yaw)');

%% Control loops
I_d = diag(sc.I);
wb = logspace(-4, 0, 500);
L1 = (point.Kp(1,1) + 1j*wb*point.Kd(1,1))./(I_d(1)*(1j*wb).^2);
L2 = (target.Kp(2,2) + 1j*wb*target.Kd(2,2))./(I_d(2)*(1j*wb).^2);

figure('Name', 'Bode of the PD loops');
subplot(2,1,1);
semilogx(wb, 20*log10(abs(L1)), wb, 20*log10(abs(L2))); hold on; grid on
yline(0, '--k');
ylabel('open loop |L| [dB]'); legend('Pointing: roll (coils)', 'Targeting: pitch (wheel)');
subplot(2,1,2);
semilogx(wb, angle(L1)/deg, wb, angle(L2)/deg); hold on; grid on
yline(-180, '--k');
xlabel('\omega [rad/s]'); ylabel('open loop phase [deg]'); ylim([-200 -80]);

%% Detumbling
k = t_w <= t_det;
figure('Name', 'Detumbling: angular velocity');
plot(t_w(k), w_t(k,:)/deg); hold on; grid on
plot(t_w(k), vecnorm(w_t(k,:), 2, 2)/deg, 'k', 'LineWidth', 1.5);
yline(detumb.w_end/deg, '--r', 'end of detumbling: |\omega_{estimated}| below this');
xlabel('t [s]'); ylabel('true body rate [deg/s]');
legend('\omega_x (roll)', '\omega_y (pitch)', '\omega_z (yaw)', 'norm |\omega|');

k = t_m <= t_det;
figure('Name', 'Detumbling: magnetorquer dipole');
plot(t_m(k), m_act(k,:)); hold on; grid on
yline(mtq.m_max, '--r', 'coil limit'); yline(-mtq.m_max, '--r');
xlabel('t [s]'); ylabel('coil dipole [A m^2]');
legend('m_x coil', 'm_y coil', 'm_z coil');

%% Pointing
if ~isnan(phase.t_det)
    k = t_w >= t_det & t_w <= min([t_p3, t_w(end)]);            % min ignores NaN
    figure('Name', 'Pointing: angular velocity and error');
    subplot(2,1,1);
    plot(t_w(k), w_t(k,:)/deg); grid on
    ylabel('true body rate [deg/s]'); legend('\omega_x (roll)', '\omega_y (pitch)', '\omega_z (yaw)');
    subplot(2,1,2);
    k = t_A >= t_det & t_A <= min([t_p3, t_w(end)]);
    plot(t_A(k), err(k)); hold on; grid on
    yline(point.err_end/deg, '--r', 'end of Pointing: estimated error below this');
    xlabel('t [s]'); ylabel('true pointing error [deg]');
end

%% Targeting
if ~isnan(t_p3)
    k = t_w >= t_p3;
    figure('Name', 'Targeting: angular velocity and error');
    subplot(2,1,1);
    plot(t_w(k), w_t(k,:)/deg); grid on
    ylabel('true body rate [deg/s]'); legend('\omega_x (roll)', '\omega_y (pitch)', '\omega_z (yaw)');
    subplot(2,1,2);
    k = t_A >= t_p3;
    plot(t_A(k), err(k)); hold on; grid on
    yline(target.err_req, '--r', 'requirement');
    xlabel('t [s]'); ylabel('true pointing error [deg]');

    k = t_e > phase.t_bias;
    if any(k)
        figure('Name', 'Targeting: pitch error budget');
        plot(t_e(k), err_est(k,2), t_e(k), err_AD(k,2), t_e(k), err_est(k,2) - err_AD(k,2)); grid on
        xlabel('t [s]'); ylabel('pitch angle error [deg]');
        legend('pointing error seen by the controller (estimated attitude wrt LVLH)', ...
               'attitude determination error (estimated wrt true attitude)', ...
               'real pointing error (true attitude wrt LVLH)', 'Location', 'northoutside');
    end

    k = t_w >= t_req;
    figure('Name', 'Targeting: pointing stability');
    subplot(2,1,1);
    semilogy(t_w(k), vecnorm(w_rel(k,:), 2, 2)); hold on; grid on
    yline(target.w_req, '--r', 'requirement: 1 pixel per frame');
    ylabel('|rate wrt LVLH| [rad/s]');
    subplot(2,1,2);                                             % nutation of the wheel momentum
    k = t_w >= t_req & t_w <= t_req + 60;
    plot(t_w(k), w_rel(k,[1 3])); grid on
    xlabel('t [s]'); ylabel('rate wrt LVLH [rad/s]'); legend('about x (roll)', 'about z (yaw)');
end

%% Complete simulation
figure('Name', 'Complete simulation: angular velocity');
plot(t_w, w_t/deg); hold on; grid on
phaseLines(phase);
xlabel('t [s]'); ylabel('true body rate [deg/s]');
legend('\omega_x (roll)', '\omega_y (pitch)', '\omega_z (yaw)');

figure('Name', 'Complete simulation: inertia wheel');
subplot(2,1,1);
stairs(out.T_w.Time, squeeze(out.T_w.Data)); hold on; grid on
phaseLines(phase);
ylabel('commanded wheel torque [N m]');
subplot(2,1,2);
plot(out.h_rw.Time, squeeze(out.h_rw.Data)); hold on; grid on
yline(rw.h_bias, '--r', 'target bias h_{bias}');
phaseLines(phase);
xlabel('t [s]'); ylabel('wheel momentum [N m s]');

figure('Name', 'Complete simulation: magnetorquer dipole');
plot(t_m, m_act); hold on; grid on
yline(mtq.m_max, '--r', 'coil limit'); yline(-mtq.m_max, '--r');
phaseLines(phase);
xlabel('t [s]'); ylabel('coil dipole [A m^2]');
legend('m_x coil', 'm_y coil', 'm_z coil');

% Requirements, on the last 2 orbits
k = t_A >= t_req;
bore = acosd(max(-1, min(1, squeeze(A_BL(3,3,:)))));            % body +z wrt nadir
fprintf('Max pointing error  = %.2f deg (requirement %.1f deg)\n', max(err(k)), target.err_req);
fprintf('Max boresight error = %.2f deg (requirement %.1f deg)\n', max(bore(k)), target.err_req);
k = t_w >= t_req;
fprintf('Max rate wrt LVLH   = %.2e rad/s (requirement %.2e rad/s), x/y/z = %.2e / %.2e / %.2e\n', ...
        max(vecnorm(w_rel(k,:), 2, 2)), target.w_req, max(abs(w_rel(k,:))));
fprintf('Coils saturated %.1f %% of the time after detumbling\n', ...
        100*mean(any(abs(m_act(t_m > t_det,:)) > 0.99*mtq.m_max, 2)));
end


function X = asNx3(ts)
X = squeeze(ts.Data);
if size(X,1) == 3 && size(X,2) ~= 3, X = X.'; end
end

function [t, X] = getVector3(ts)
% time and N x 3 data of a logged 3-vector
t = ts.Time;
X = asNx3(ts);
end

function X = asNxN(ts)
X = squeeze(ts.Data);
if isrow(X)
    X = X.';
elseif size(X,1) < size(X,2)
    X = X.';
end
end

function a = smallAngles(D)
% roll, pitch, yaw of a small rotation [deg]
a = 0.5*[D(2,3)-D(3,2), D(3,1)-D(1,3), D(1,2)-D(2,1)]*180/pi;
end

function phaseLines(phase)
if ~isnan(phase.t_det)
    xline(phase.t_det, '--g', 'start of Pointing', 'LabelHorizontalAlignment', 'left', 'HandleVisibility', 'off');
end
if ~isnan(phase.t_p3)
    xline(phase.t_p3, '--b', 'start of Targeting', 'HandleVisibility', 'off');
end
end

function shade(t0, t1, yl, c)
if isempty(t0), return; end
X = [t0 t1 t1 t0].';                                 % one column per zone
Y = repmat([yl(1) yl(1) yl(2) yl(2)].', 1, numel(t0));
patch(X, Y, c, 'FaceAlpha', 0.15, 'EdgeColor', 'none', 'HandleVisibility', 'off');
end
