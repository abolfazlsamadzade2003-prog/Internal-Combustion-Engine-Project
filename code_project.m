% =========================================================================
% INTERNAL COMBUSTION ENGINES - COMPREHENSIVE PROJECT
% Comparative Analysis of Dual, Otto, Diesel, and Atkinson Cycles
% =========================================================================

clear; clc; close all;

%% ==========================================
% TASK 1: Dual, Otto, and Diesel Cycles (Optimization & P-V Plots)
% ==========================================
fprintf('================ TASK 1: CYCLE ANALYSIS ================\n');

% Assumptions & Constants
P1 = 100;           % kPa
T1 = 300;           % K
r_p = 1.7;          % Pressure ratio for Dual cycle
gamma = 1.4;        
Cv = 0.718;         % kJ/kg.K
Cp = 1.005;         % kJ/kg.K
R_air = 0.287;      % kJ/kg.K
T_max_limit = 2500; % K

% Find Optimal Compression Ratio (Dual Cycle)
r_range = linspace(12, 18, 1000);
r_opt = 0; Q_in_opt = 0; T4_opt = 0;

for r = r_range
    T2_test = T1 * (r ^ (gamma - 1));
    T3_test = T2_test * r_p;
    beta_test = 1 + 0.05 * (r - 1); % Cut-off at 5% of stroke
    T4_test = T3_test * beta_test;
    
    if T4_test <= T_max_limit
        r_opt = r;
        T4_opt = T4_test;
        Q_in_opt = Cv * (T3_test - T2_test) + Cp * (T4_test - T3_test);
    end
end

fprintf('Optimal Compression Ratio (r): %.2f\n', r_opt);
fprintf('Total Heat Input (Qin): %.2f kJ/kg\n', Q_in_opt);
fprintf('Max Temperature (Dual Cycle): %.2f K\n\n', T4_opt);

% Shared Initial States
v1 = R_air * T1 / P1;
v2 = v1 / r_opt;
P2 = P1 * (r_opt ^ gamma);
T2 = T1 * (r_opt ^ (gamma - 1));

V_comp = linspace(v1, v2, 100);
P_comp = P1 * (v1 ./ V_comp) .^ gamma;

% --- Dual Cycle Computations ---
P3_dual = P2 * r_p;
v3_dual = v2;
T3_dual = T2 * r_p;
beta_dual = 1 + 0.05 * (r_opt - 1);
v4_dual = v3_dual * beta_dual;
P4_dual = P3_dual;
T4_dual = T3_dual * beta_dual; % T_peak for Dual
v5_dual = v1;
P5_dual = P4_dual * (v4_dual / v5_dual) ^ gamma;
V_exp_dual = linspace(v4_dual, v5_dual, 100);
P_exp_dual = P4_dual * (v4_dual ./ V_exp_dual) .^ gamma;

% --- Otto Cycle Computations ---
T3_otto = T2 + (Q_in_opt / Cv); % T_peak for Otto
P3_otto = P2 * (T3_otto / T2);
v3_otto = v2;
v4_otto = v1;
P4_otto = P3_otto * (v3_otto / v4_otto) ^ gamma;
V_exp_otto = linspace(v3_otto, v4_otto, 100);
P_exp_otto = P3_otto * (v3_otto ./ V_exp_otto) .^ gamma;

% --- Diesel Cycle Computations ---
T3_diesel = T2 + (Q_in_opt / Cp); % T_peak for Diesel
P3_diesel = P2;
v3_diesel = v2 * (T3_diesel / T2);
v4_diesel = v1;
P4_diesel = P3_diesel * (v3_diesel / v4_diesel) ^ gamma;
V_exp_diesel = linspace(v3_diesel, v4_diesel, 100);
P_exp_diesel = P3_diesel * (v3_diesel ./ V_exp_diesel) .^ gamma;

% Plotting Task 1
figure('Name', 'Task 1: P-V Diagram Comparison', 'Color', 'w');
hold on;
plot(V_comp, P_comp, 'k', 'LineWidth', 1.5, 'HandleVisibility', 'off');
% Dual Plot
plot([v2, v3_dual], [P2, P3_dual], 'b', 'LineWidth', 1.5, 'DisplayName', 'Dual Cycle');
plot([v3_dual, v4_dual], [P3_dual, P4_dual], 'b', 'LineWidth', 1.5, 'HandleVisibility', 'off');
plot(V_exp_dual, P_exp_dual, 'b', 'LineWidth', 1.5, 'HandleVisibility', 'off');
plot([v5_dual, v1], [P5_dual, P1], 'b', 'LineWidth', 1.5, 'HandleVisibility', 'off');
% Otto Plot
plot([v2, v3_otto], [P2, P3_otto], 'r', 'LineWidth', 1.5, 'DisplayName', 'Otto Cycle');
plot(V_exp_otto, P_exp_otto, 'r', 'LineWidth', 1.5, 'HandleVisibility', 'off');
plot([v4_otto, v1], [P4_otto, P1], 'r', 'LineWidth', 1.5, 'HandleVisibility', 'off');
% Diesel Plot
plot([v2, v3_diesel], [P2, P3_diesel], 'g', 'LineWidth', 1.5, 'DisplayName', 'Diesel Cycle');
plot(V_exp_diesel, P_exp_diesel, 'g', 'LineWidth', 1.5, 'HandleVisibility', 'off');
plot([v4_diesel, v1], [P4_diesel, P1], 'g', 'LineWidth', 1.5, 'HandleVisibility', 'off');
title('P-V Diagram: Dual vs Otto vs Diesel', 'FontSize', 14, 'FontWeight', 'bold');
xlabel('Specific Volume (m^3/kg)', 'FontSize', 12); ylabel('Pressure (kPa)', 'FontSize', 12);
legend('Location', 'northeast', 'FontSize', 11); grid on; hold off;

%% ==========================================
% TASK 2: Atkinson Cycle Thermodynamic Analysis
% ==========================================
fprintf('================ TASK 2: ATKINSON CYCLE ================\n');

r_e = 17.0; % Expansion ratio
r_c = r_opt; % Using optimal compression ratio from Task 1 for integration

% State 3 (Constant Volume Heat Addition)
P4_atk = P1;
P3_atk = P1 * (r_e ^ gamma);
v3_atk = v2;
T3_atk = T2 * (P3_atk / P2); % T_peak for Atkinson

% State 4
v4_atk = v3_atk * r_e;
T4_atk = T3_atk * ((1 / r_e) ^ (gamma - 1));

Q_in_atk = Cv * (T3_atk - T2);
Q_out_atk = Cp * (T4_atk - T1);  
W_net_atk = Q_in_atk - Q_out_atk;
eta_th_atk = (W_net_atk / Q_in_atk) * 100;

fprintf('Heat Input (Qin): %.2f kJ/kg\n', Q_in_atk);
fprintf('Thermal Efficiency: %.2f %%\n', eta_th_atk);
fprintf('Max Temperature (T3): %.2f K\n\n', T3_atk);

% Plotting Task 2
V_heat_atk = [v2, v3_atk]; P_heat_atk = [P2, P3_atk];
V_exp_atk = linspace(v3_atk, v4_atk, 100); P_exp_atk = P3_atk * (v3_atk ./ V_exp_atk) .^ gamma;
V_rej_atk = [v4_atk, v1]; P_rej_atk = [P4_atk, P1];

figure('Name', 'Task 2: P-V Diagram Atkinson', 'Color', 'w');
hold on;
plot(V_comp, P_comp, 'b', 'LineWidth', 1.5, 'DisplayName', '1-2: Compression');
plot(V_heat_atk, P_heat_atk, 'r', 'LineWidth', 1.5, 'DisplayName', '2-3: Heat Addition');
plot(V_exp_atk, P_exp_atk, 'g', 'LineWidth', 1.5, 'DisplayName', '3-4: Expansion');
plot(V_rej_atk, P_rej_atk, 'm', 'LineWidth', 1.5, 'DisplayName', '4-1: Heat Rejection');
scatter([v1, v2, v3_atk, v4_atk], [P1, P2, P3_atk, P4_atk], 50, 'k', 'filled', 'HandleVisibility', 'off');
text(v1, P1, ' 1'); text(v2, P2, ' 2'); text(v3_atk, P3_atk, ' 3'); text(v4_atk, P4_atk, ' 4');
title('P-V Diagram of Ideal Atkinson Cycle', 'FontSize', 14);
xlabel('Specific Volume (m^3/kg)', 'FontSize', 12); ylabel('Pressure (kPa)', 'FontSize', 12);
legend('Location', 'best'); grid on; hold off;

%% ==========================================
% TASK 3: Engine Air Mass Flow Rate & Vehicle Dynamics
% ==========================================
fprintf('================ TASK 3: DYNAMICS ================\n');

V_d = 1587 * 1e-6; % Displacement volume (m^3)
eta_v = 0.9;
rho_air = P1 / (R_air * T1); % Air density (kg/m^3)
N = linspace(1000, 6500, 100); % RPM

m_dot_air = eta_v * rho_air * V_d .* (N ./ (2 * 60)); % (kg/s)

figure('Name', 'Task 3: Intake Air Mass Flow Rate', 'Color', 'w');
plot(N, m_dot_air * 1000, 'b', 'LineWidth', 2); 
title('Intake Air Mass Flow Rate vs Engine Speed', 'FontSize', 12, 'FontWeight', 'bold');
xlabel('Engine Speed (RPM)', 'FontSize', 11); ylabel('Mass Flow Rate (g/s)', 'FontSize', 11);
grid on;

gear_ratios = [3.41, 1.81, 1.28, 0.97, 0.77]; 
final_drive = 4.28;
tire_dia_m = 0.596; % Total diameter for 185/65 R14

figure('Name', 'Task 3: Vehicle Speed vs RPM', 'Color', 'w');
hold on;
colors = {'r', 'g', 'b', 'm', 'k'};
for i = 1:length(gear_ratios)
    V_vehicle = (N .* pi .* tire_dia_m .* 60) ./ (1000 .* gear_ratios(i) .* final_drive);
    plot(N, V_vehicle, colors{i}, 'LineWidth', 2, 'DisplayName', sprintf('Gear %d', i));
end
title('Vehicle Speed vs Engine Speed in Different Gears', 'FontSize', 12, 'FontWeight', 'bold');
xlabel('Engine Speed (RPM)', 'FontSize', 11); ylabel('Vehicle Speed (km/h)', 'FontSize', 11);
legend('Location', 'northwest', 'FontSize', 10); grid on; hold off;

%% ==========================================
% TASK 4: Valve Lift Timing & Compressible Flow
% ==========================================
fprintf('================ TASK 4: FLOW & VALVES ================\n');

% --- Part A: Valve Lift Timing ---
theta = 0:1:720; L_max = 10;
L_exhaust = zeros(size(theta)); L_intake = zeros(size(theta));
EVO = 135; EVC = 375; exhaust_dur = EVC - EVO;
IVO = 345; IVC = 585; intake_dur = IVC - IVO;

for i = 1:length(theta)
    if theta(i) >= EVO && theta(i) <= EVC
        L_exhaust(i) = L_max * sin(pi * (theta(i) - EVO) / exhaust_dur);
    end
    if theta(i) >= IVO && theta(i) <= IVC
        L_intake(i) = L_max * sin(pi * (theta(i) - IVO) / intake_dur);
    end
end

figure('Name', 'Task 4: Valve Lift Timing', 'Color', 'w');
plot(theta, L_exhaust, 'r', 'LineWidth', 2, 'DisplayName', 'Exhaust Valve Lift'); hold on;
plot(theta, L_intake, 'b', 'LineWidth', 2, 'DisplayName', 'Intake Valve Lift');
xline(180, '--k', 'BDC'); xline(360, '--k', 'TDC'); xline(540, '--k', 'BDC');
title('Valve Lift Profile vs Crank Angle'); xlabel('Crank Angle (Degrees)'); ylabel('Valve Lift (mm)');
legend('Location', 'northeast'); xlim([0 720]); grid on; hold off;

% --- Part B: Compressible Flow ---
Pt = 105; Tt_up = 300; A_valve = 0.0005;
P_up = linspace(105, 300, 200);
critical_ratio = (2 / (gamma + 1)) ^ (gamma / (gamma - 1));
P_critical = Pt / critical_ratio; 
V_t = zeros(size(P_up)); m_dot_flow = zeros(size(P_up));

for i = 1:length(P_up)
    if P_up(i) < P_critical
        T_throat = Tt_up * (Pt / P_up(i))^((gamma - 1)/gamma);
        V_t(i) = sqrt(2 * Cp * 1000 * (Tt_up - T_throat));
        rho_throat = (Pt * 1000) / (R_air * 1000 * T_throat);
    else
        T_throat = Tt_up * (2 / (gamma + 1));
        V_t(i) = sqrt(gamma * R_air * 1000 * T_throat);
        rho_throat = (P_up(i) * critical_ratio * 1000) / (R_air * 1000 * T_throat);
    end
    m_dot_flow(i) = rho_throat * A_valve * V_t(i);
end

figure('Name', 'Task 4: Compressible Flow', 'Color', 'w');
yyaxis left; plot(P_up, V_t, 'b', 'LineWidth', 2); ylabel('Throat Velocity (m/s)'); ylim([0, 350]);
yyaxis right; plot(P_up, m_dot_flow * 1000, 'r', 'LineWidth', 2); ylabel('Mass Flow Rate (g/s)');
hold on; xline(P_critical, '--k', 'LineWidth', 1.5);
text(140, 250, 'Subsonic', 'FontSize', 12, 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
text(250, 250, 'Sonic', 'FontSize', 12, 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
title('Throat Velocity and Mass Flow Rate vs Upstream Pressure');
xlabel('Upstream Pressure (kPa)'); grid on; hold off;

%% ==========================================
% TASK 5: NOx Emissions Analysis (Zeldovich Mechanism)
% ==========================================
fprintf('================ TASK 5: NOx EMISSIONS ================\n');

% Peak Temperatures passed automatically from Tasks 1 & 2!
T_peaks = [T3_otto, T4_dual, T3_atk, T3_diesel];
Cycles = {'Otto', 'Dual', 'Atkinson', 'Diesel'};

conc_N2 = 1.5e-5; conc_O2 = 1.0e-6; conc_O = 5.0e-8; conc_N = 1.0e-9;  
A1 = 1.8e14; Ea_R_1 = 38370;
A2 = 1.8e10; Ea_R_2 = 4680;

t_span = linspace(0, 0.0022, 1000); % Approx time for combustion
dt = t_span(2) - t_span(1);
NOx_ppm_final = zeros(1, length(Cycles));

figure('Name', 'Task 5: NOx Emissions over Time', 'Color', 'w');
hold on; colors = {'r', 'm', 'g', 'b'};

fprintf('%-10s | %-12s | %-15s\n', 'Cycle', 'Peak Temp(K)', 'NOx Output(ppm)');
fprintf(repmat('-', 1, 43), '\n');

for i = 1:length(Cycles)
    T = T_peaks(i);
    k1 = A1 * exp(-Ea_R_1 / T);
    k2 = A2 * exp(-Ea_R_2 / T);
    dNO_dt = k1 * conc_N2 * conc_O + k2 * conc_N * conc_O2;
    
    NO_conc = zeros(size(t_span));
    for j = 2:length(t_span)
        NO_conc(j) = NO_conc(j-1) + (dNO_dt * dt);
    end
    
    NOx_ppm = NO_conc * 1e6 * 1e4; % Empirical scaling
    NOx_ppm_final(i) = NOx_ppm(end);
    
    plot(t_span * 1000, NOx_ppm, colors{i}, 'LineWidth', 2, ...
        'DisplayName', sprintf('%s Cycle (T_{peak} = %d K)', Cycles{i}, round(T)));
        
    fprintf('%-10s | %-12d | %-15.1f\n', Cycles{i}, round(T), NOx_ppm_final(i));
end

title('NOx Formation using Zeldovich Mechanism', 'FontSize', 12, 'FontWeight', 'bold');
xlabel('Time (ms)', 'FontSize', 11); ylabel('NOx Concentration (ppm)', 'FontSize', 11);
legend('Location', 'northwest', 'FontSize', 10); grid on; hold off;
fprintf('========================================================\n');