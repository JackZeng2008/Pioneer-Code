clear; clc;

fname = 'CO2_RSN6_IMPVALL.I_I-ELC180.txt';
if exist(fname,'file') ~= 2
    error('未找到地震波文件 %s，请放在当前目录。', fname);
end
data = load(fname);
tg = data(:,1);
ag = data(:,2) * 9.81;
agFunc = @(t) interp1(tg, ag, t, 'linear', 'extrap');

M = 2.0e7;
K = 3.16e8;
zeta_str = 0.02;
C = 2*zeta_str*sqrt(K*M);

mu    = 0.05;
m_tmd = mu*M;
g     = 9.81;

omega_n = sqrt(K/M);
Tn      = 2*pi/omega_n;

l_opt  = g/omega_n^2;
r      = 0.98;
l_base = l_opt / r^2;

zeta_tmd = sqrt(3*mu/(8*(1+mu)));

l_vals = [1.0, 1.5, 2.0] * l_base;
numCases = numel(l_vals);

tspan = [tg(1) tg(end)];
x0 = [0;0;0;0];
opts = odeset('RelTol',1e-6,'AbsTol',1e-9);

results = repmat(struct('time',[],'disp',[],'state',[],'acc_abs',[], ...
                        'l',[],'cd_rot',[]), numCases, 1);

for k = 1:numCases
    l = l_vals(k);
    I_t     = m_tmd*l^2;
    omega_t = sqrt(g/l);
    cd_rot  = 2*I_t*omega_t*zeta_tmd;

    odefun = @(t,x) coupled_ode(t, x, M, C, K, m_tmd, l, cd_rot, g, agFunc);
    [t_out, x_out] = ode45(odefun, tspan, x0, opts);

    acc_rel = zeros(numel(t_out),1);
    for ii = 1:numel(t_out)
        dxdt = odefun(t_out(ii), x_out(ii,:)');
        acc_rel(ii) = dxdt(2);
    end
    a_abs = acc_rel + agFunc(t_out);

    results(k).time    = t_out;
    results(k).disp    = x_out(:,1);
    results(k).state   = x_out;
    results(k).acc_abs = a_abs;
    results(k).l       = l;
    results(k).cd_rot  = cd_rot;
end

figure('Name','Displacement for Different Pendulum Lengths');
hold on; colors = lines(numCases);
for k = 1:numCases
    plot(results(k).time, results(k).disp, 'LineWidth', 1.5, ...
        'Color', colors(k,:), 'DisplayName', sprintf('l = %.3f m', results(k).l));
end
xlabel('Time (s)'); ylabel('Displacement x (m)');
title(sprintf('TMD length comparison  (l_{opt}=%.3f m, r=%.2f, \\zeta_{tmd}=%.1f%%)', ...
              l_opt, r, 100*zeta_tmd));
legend('show','Location','best'); grid on; hold off;

figure('Name','Absolute Acceleration for Different Pendulum Lengths');
hold on;
for k = 1:numCases
    plot(results(k).time, results(k).acc_abs, 'LineWidth', 1.2, ...
        'Color', colors(k,:), 'DisplayName', sprintf('l = %.3f m', results(k).l));
end
xlabel('Time (s)'); ylabel('Absolute acceleration (m/s^2)');
legend('show','Location','best'); grid on; hold off;

% Calculate RMS displacement for each case
rms_disp = zeros(numCases,1);
for k = 1:numCases
    t = results(k).time;
    disp = results(k).disp;
    rms_disp(k) = sqrt(trapz(t, disp.^2)/(t(end)-t(1)));
end

fprintf('\n===== Peak responses (固定 \\zeta_{tmd}=%.1f%%) =====\n', 100*zeta_tmd);
fprintf('   l (m)      Peak Disp (m)     RMS Disp (m)        Peak Abs Acc (m/s^2)\n');
fprintf('-------------------------------------------------------------------------\n');
for k = 1:numCases
    pkd = max(abs(results(k).disp));
    pka = max(abs(results(k).acc_abs));
    fprintf('%8.3f   %14.6e    %14.6e    %14.6e\n', results(k).l, pkd, rms_disp(k), pka);
end
fprintf('-------------------------------------------------------------------------\n');

peakE   = zeros(numCases,1);
t10E    = zeros(numCases,1);
E_final = zeros(numCases,1);
Ediss   = zeros(numCases,1);

figure('Name','Energy Decay (E(t)/E_{peak})'); hold on; grid on;
for k = 1:numCases
    t  = results(k).time;
    X  = results(k).state;
    x  = X(:,1);  xdot = X(:,2);
    th = X(:,3);  thdot = X(:,4);

    l_k     = results(k).l;
    cd_rotk = results(k).cd_rot;

    T_kin = 0.5*(M+m_tmd).*xdot.^2 + m_tmd*l_k.*xdot.*thdot + 0.5*m_tmd*l_k^2.*thdot.^2;
    V_pot = 0.5*K.*x.^2 + 0.5*m_tmd*g*l_k.*th.^2;
    E_tot = T_kin + V_pot;

    P_diss  = C.*xdot.^2 + cd_rotk.*thdot.^2;
    Ediss_k = cumtrapz(t, P_diss);

    Epk        = max(E_tot);
    peakE(k)   = Epk;
    E_final(k) = E_tot(end);
    Ediss(k)   = Ediss_k(end);

    E_norm = E_tot / Epk;
    [~,i_pk] = max(E_norm);
    E_env = flipud( cummin( flipud(E_norm) ) );
    E_env(1:i_pk-1) = 1;
    idx = find(E_env <= 0.1, 1, 'first');
    if isempty(idx)
        t10E(k) = NaN;
    else
        t10E(k) = t(idx);
    end

    plot(t, E_norm, 'Color', colors(k,:), 'LineWidth', 1.2, ...
        'DisplayName', sprintf('l = %.3f m', l_k));
end
xlabel('Time (s)'); ylabel('Normalized total energy E(t)/E_{peak}');
title('Energy decay (lower & faster = better)');
legend show; hold off;

fprintf('\n===== Energy-based metrics（单调包络T10） =====\n');
fprintf('   l (m)   T10_E (s)   E_final/E_peak   Cum. dissipation (J)\n');
fprintf('------------------------------------------------------------\n');
for k = 1:numCases
    fprintf('%8.3f  %9.3f     %10.3f        %14.3e\n', ...
        results(k).l, t10E(k), E_final(k)/peakE(k), Ediss(k));
end
fprintf('------------------------------------------------------------\n');

fprintf('\n===== ABS acceleration RMS (m/s^2) =====\n');
for k = 1:numCases
    t = results(k).time;
    a_abs = results(k).acc_abs;
    a_rms = sqrt(trapz(t, a_abs.^2) / (t(end)-t(1)));
    fprintf('l = %.3f m :  RMS(|a_abs|) = %.4f m/s^2\n', results(k).l, a_rms);
end

fprintf('\n===== Displacement RMS (m) =====\n');
for k = 1:numCases
    fprintf('l = %.3f m :  RMS(|disp|) = %.6f m\n', results(k).l, rms_disp(k));
end

function dxdt = coupled_ode(t, x, M, C, K, m_tmd, l, cd_rot, g, agFunc)
    dxdt = zeros(4,1);
    ag = agFunc(t);

    Mmat = [ M,          m_tmd*l;
             m_tmd*l,    m_tmd*l^2 ];

    F = [ -C*x(2) - K*x(1) - M*ag;
          -cd_rot*x(4) - m_tmd*g*l*x(3) - m_tmd*l*ag ];

    acc = Mmat \ F;

    dxdt(1) = x(2);
    dxdt(2) = acc(1);
    dxdt(3) = x(4);
    dxdt(4) = acc(2);
end
