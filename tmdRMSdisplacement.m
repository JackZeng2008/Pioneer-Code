clear; clc;

fname = 'CO2_RSN6_IMPVALL.I_I-ELC180.txt';
if exist(fname,'file') ~= 2
    error('Ground motion file "%s" not found in current folder.', fname);
end
data = load(fname);
tg = data(:,1);
ag = data(:,2) * 9.81;
agFunc = @(t) interp1(tg, ag, t, 'linear', 'extrap');

tspan = [tg(1) tg(end)];

M = 2.0e7;
K = 3.16e8;
zeta_str = 0.02;
C = 2*zeta_str*sqrt(K*M);

omega_n = sqrt(K/M);
Tn = 2*pi/omega_n;

mu = 0.05;
m_tmd = mu*M;
l_equal = 9.81/omega_n^2;
r = 0.98;
l_tmd = l_equal/(r^2);
zeta_tmd = sqrt(3*mu/(8*(1+mu)));
I_t = m_tmd*l_tmd^2;
omega_t = sqrt(9.81/l_tmd);
cd_rot = 2*I_t*omega_t*zeta_tmd;

x0_no = [0;0];
ode_no = @(t,x) sdof_ode(t, x, M, C, K, agFunc);
opts = odeset('RelTol',1e-6,'AbsTol',1e-9);
[t_no, x_no] = ode45(ode_no, tspan, x0_no, opts);

acc_rel_no = zeros(numel(t_no),1);
for i=1:numel(t_no)
    dxdt = ode_no(t_no(i), x_no(i,:)');
    acc_rel_no(i) = dxdt(2);
end
acc_abs_no = acc_rel_no + agFunc(t_no);

[E_norm_no, T10_no, Eratio_no, Ediss_no] = energy_metrics_noTMD(t_no, x_no, M, C, K);

peak_disp_no = max(abs(x_no(:,1)));
peak_aabs_no = max(abs(acc_abs_no));
rms_aabs_no  = sqrt(trapz(t_no, acc_abs_no.^2)/(t_no(end)-t_no(1)));
rms_disp_no  = sqrt(trapz(t_no, x_no(:,1).^2)/(t_no(end)-t_no(1)));  % Added RMS displacement

x0_tmd = [0;0;0;0];
ode_tmd = @(t,x) coupled_ode(t, x, M, C, K, m_tmd, l_tmd, cd_rot, 9.81, agFunc);
[t_w, x_w] = ode45(ode_tmd, tspan, x0_tmd, opts);

acc_rel_w = zeros(numel(t_w),1);
for i=1:numel(t_w)
    dxdt = ode_tmd(t_w(i), x_w(i,:)');
    acc_rel_w(i) = dxdt(2);
end
acc_abs_w = acc_rel_w + agFunc(t_w);

[E_norm_w, T10_w, Eratio_w, Ediss_w] = energy_metrics_withTMD(t_w, x_w, M, C, K, m_tmd, l_tmd, cd_rot);

peak_disp_w = max(abs(x_w(:,1)));
peak_aabs_w = max(abs(acc_abs_w));
rms_aabs_w  = sqrt(trapz(t_w, acc_abs_w.^2)/(t_w(end)-t_w(1)));
rms_disp_w  = sqrt(trapz(t_w, x_w(:,1).^2)/(t_w(end)-t_w(1)));  % Added RMS displacement

figure('Name','Displacement: With vs Without TMD'); hold on; grid on;
plot(t_no, x_no(:,1), '--r', 'LineWidth', 1.2, 'DisplayName','Without TMD');
plot(t_w , x_w(:,1) , 'b-' , 'LineWidth', 1.5, 'DisplayName','With TMD');
xlabel('Time (s)'); ylabel('Displacement x (m)');
title(sprintf('Displacement (T_n=%.2fs, r=%.2f, l=%.3fm, \\zeta_{tmd}=%.1f%%)', Tn, r, l_tmd, 100*zeta_tmd));
legend show; hold off;

figure('Name','Absolute Acceleration: With vs Without TMD'); hold on; grid on;
plot(t_no, acc_abs_no, '--r', 'LineWidth', 1.2, 'DisplayName','Without TMD');
plot(t_w , acc_abs_w , 'b-' , 'LineWidth', 1.5, 'DisplayName','With TMD');
xlabel('Time (s)'); ylabel('Absolute acceleration (m/s^2)');
title('Absolute acceleration: With vs Without TMD');
legend show; hold off;

figure('Name','Energy Decay (E/E_{peak}): With vs Without TMD'); hold on; grid on;
plot(t_no, E_norm_no, '--r', 'LineWidth', 1.2, 'DisplayName','Without TMD');
plot(t_w , E_norm_w , 'b-' , 'LineWidth', 1.5, 'DisplayName','With TMD');
xlabel('Time (s)'); ylabel('Normalized total energy E(t)/E_{peak}');
title('Energy decay (lower & faster = better)');
legend show; hold off;

fprintf('\n===== With vs Without TMD (r=%.2f, l=%.3f m, zeta_tmd=%.1f%%, mu=%.1f%%) =====\n', r, l_tmd, 100*zeta_tmd, 100*mu);
fprintf('Case           PeakDisp(m)    RMS Disp(m)       Peak|a_abs|(m/s^2)   RMS|a_abs|(m/s^2)   T10_E(s)   E_final/E_peak   Cum.Dissip(J)\n');
fprintf('--------------------------------------------------------------------------------------------------------------------------------\n');
fprintf('Without TMD   %12.4e   %12.4e   %18.4e   %16.4e   %8.3f      %12.3f     %12.3e\n', ...
    peak_disp_no, rms_disp_no, peak_aabs_no, rms_aabs_no, T10_no, Eratio_no, Ediss_no);
fprintf('With    TMD   %12.4e   %12.4e   %18.4e   %16.4e   %8.3f      %12.3f     %12.3e\n', ...
    peak_disp_w, rms_disp_w, peak_aabs_w, rms_aabs_w, T10_w, Eratio_w, Ediss_w);
fprintf('--------------------------------------------------------------------------------------------------------------------------------\n\n');

function dxdt = sdof_ode(t, x, M, C, K, agFunc)
    dxdt = zeros(2,1);
    ag = agFunc(t);
    dxdt(1) = x(2);
    dxdt(2) = (-C*x(2) - K*x(1) - M*ag)/M;
end

function dxdt = coupled_ode(t, x, M, C, K, m, l, cd_rot, g, agFunc)
    dxdt = zeros(4,1);
    ag = agFunc(t);
    Mmat = [ M,   m*l;
             m*l, m*l^2 ];
    F = [ -C*x(2) - K*x(1) - M*ag;
          -cd_rot*x(4) - m*g*l*x(3) - m*l*ag ];
    acc = Mmat \ F;
    dxdt(1) = x(2);
    dxdt(2) = acc(1);
    dxdt(3) = x(4);
    dxdt(4) = acc(2);
end

function [E_norm, T10, Efinal_ratio, Ediss_end] = energy_metrics_noTMD(t, x, M, C, K)
    q   = x(:,1);  qd  = x(:,2);
    T   = 0.5*M.*qd.^2;
    V   = 0.5*K.*q.^2;
    E   = T + V;
    P   = C.*qd.^2;
    Ed  = cumtrapz(t, P);
    Epk = max(E);
    E_norm = E./Epk;
    Efinal_ratio = E(end)/Epk;
    Ediss_end = Ed(end);
    [~,i_pk] = max(E_norm);
    env = flipud( cummin( flipud(E_norm) ) );
    env(1:i_pk-1) = 1;
    idx = find(env <= 0.1, 1, 'first');
    T10 = NaN; if ~isempty(idx), T10 = t(idx); end
end

function [E_norm, T10, Efinal_ratio, Ediss_end] = energy_metrics_withTMD(t, X, M, C, K, m, l, cd_rot)
    x   = X(:,1);  xd  = X(:,2);
    th  = X(:,3);  thd = X(:,4);
    Tkin = 0.5*(M+m).*xd.^2 + m*l.*xd.*thd + 0.5*m*l^2.*thd.^2;
    Vpot = 0.5*K.*x.^2 + 0.5*m*9.81*l.*th.^2;
    E = Tkin + Vpot;
    P   = C.*xd.^2 + cd_rot.*thd.^2;
    Ed  = cumtrapz(t, P);
    Epk = max(E);
    E_norm = E./Epk;
    Efinal_ratio = E(end)/Epk;
    Ediss_end = Ed(end);
    [~,i_pk] = max(E_norm);
    env = flipud( cummin( flipud(E_norm) ) );
    env(1:i_pk-1) = 1;
    idx = find(env <= 0.1, 1, 'first');
    T10 = NaN; if ~isempty(idx), T10 = t(idx); end
end