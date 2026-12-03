% ======================================================================= %
%                                                                         %
%                    SPACE MISSION ANALYSIS LABORATORY                    %
%                                                                         %
%           Final Report - Aerospace Engineering Degree Program           %
%                                                                         %
%                        Politecnico di Milano                            %
%                                                                         %
%                    Aleksandar Franchini Petrovic                        %
%                                                                         %
%              ------------------------------------------                 %
%                                                                         %
%         Section 2: Monte Carlo Dispersion & Tail-Risk Analysis          %
%                                                                         %
% ======================================================================= %

% PURPOSE
% Evaluate the sensitivity of the optimal heliocentric transfer to
% stochastic departure-burn execution errors via Monte Carlo simulation.
% Quantify the uncompensated arrival miss distance and size the mid-course
% Trajectory Correction Maneuver (TCM) budget at the 95th and 99th
% percentiles (Delta-v_99 and Expected Shortfall).
%
% UNITS
% Distances: [km]
% Velocities and delta-v costs: [km/s]
% Times: [s]
% Angles: [rad]

mu = 132712440018;      % Sun's gravitational parameter [km^3/s^2]

%% NOMINAL TRANSFER DATA (FROM SECTION 2)
% ---------------------------------------------------------------------- %
% Insert here the final optimal parameters from section2.m
a_t   = 1.9622511135e+08;
e_t   = 0.2494257202;
i_t   = 0.0329526449;
OM_t  = 4.4683051866;
om_t  = 3.1617310310;
th1_t = -0.0173670255;
tT    = 5.6318888265e+06;
v1_e  = [-29.4065125123; 7.0296976657; 0.0003388955];


% Nominal departure and arrival states on the transfer orbit
[r1_nom, v1_nom] = par2car(a_t, e_t, i_t, OM_t, om_t, th1_t, mu);
r2_nom           = propagateState(r1_nom, v1_nom, tT, mu);
v_inf_dep        = v1_nom - v1_e;   % nominal departure excess velocity


%% MONTE CARLO PARAMETERS
% ---------------------------------------------------------------------- %
rng(42);                            % fixed seed for reproducibility
N = 10000;                          % number of stochastic scenarios

% 1-sigma burn execution errors (standard preliminary mission assumptions)
sigma_mag = 0.005;                  % 0.5% relative magnitude error
sigma_dir = 0.2 * pi/180;           % 0.2 deg pointing error


%% MID-COURSE SENSITIVITY MATRIX (TCM AT 50% OF TIME OF FLIGHT)
% ---------------------------------------------------------------------- %
% Propagate nominal state to the mid-course correction epoch
t_mid = 0.5 * tT;
[r_mid, v_mid] = propagateState(r1_nom, v1_nom, t_mid, mu);

% Compute 3x3 Jacobian J = dr2 / dv_mid via central finite differences
eps_v = 1e-5;                       % velocity perturbation [km/s]
J = zeros(3, 3);
for j = 1:3
    dv = zeros(3, 1);
    dv(j) = eps_v;
    r_plus  = propagateState(r_mid, v_mid + dv, tT - t_mid, mu);
    r_minus = propagateState(r_mid, v_mid - dv, tT - t_mid, mu);
    J(:, j) = (r_plus - r_minus) / (2 * eps_v);
end


%% MONTE CARLO SIMULATION
% ---------------------------------------------------------------------- %
miss_dist = zeros(N, 1);            % arrival miss distance [km]
dv_tcm    = zeros(N, 1);            % mid-course correction cost [km/s]

% Orthonormal basis aligned with nominal departure excess velocity
u_hat = v_inf_dep / norm(v_inf_dep);
if abs(u_hat(3)) < 0.9
    e1 = cross(u_hat, [0; 0; 1]);
else
    e1 = cross(u_hat, [1; 0; 0]);
end
e1 = e1 / norm(e1);
e2 = cross(u_hat, e1);

for k = 1:N
    % Perturb departure excess velocity in magnitude and pointing
    mag_scale = 1 + sigma_mag * randn();
    d_alpha   = sigma_dir * randn();
    d_beta    = sigma_dir * randn();

    u_pert = u_hat + d_alpha * e1 + d_beta * e2;
    u_pert = u_pert / norm(u_pert);

    v1_pert = v1_e + (norm(v_inf_dep) * mag_scale) * u_pert;

    % Propagate perturbed trajectory to nominal arrival epoch
    r2_pert = propagateState(r1_nom, v1_pert, tT, mu);
    dr2     = r2_pert - r2_nom;

    % Uncompensated miss distance and linear TCM estimate
    miss_dist(k) = norm(dr2);
    dv_tcm(k)    = norm(J \ (-dr2));
end


%% TAIL-RISK METRICS
% ---------------------------------------------------------------------- %
miss_mean = mean(miss_dist);
miss_p95  = prctile(miss_dist, 95);
miss_p99  = prctile(miss_dist, 99);
miss_es99 = mean(miss_dist(miss_dist >= miss_p99));

dv_mean   = mean(dv_tcm) * 1000;                      % [m/s]
dv_p95    = prctile(dv_tcm, 95) * 1000;               % [m/s]
dv_p99    = prctile(dv_tcm, 99) * 1000;               % [m/s]
dv_es99   = mean(dv_tcm(dv_tcm >= dv_p99/1000)) * 1000; % [m/s]

fprintf("\n--- Monte Carlo Dispersion & Tail-Risk Summary (N = %d) ---\n", N);
fprintf("Miss Distance : Mean = %.2e km | P95 = %.2e km | P99 = %.2e km | ES99 = %.2e km\n", ...
        miss_mean, miss_p95, miss_p99, miss_es99);
fprintf("TCM Budget    : Mean = %.2f m/s | DV95 = %.2f m/s | DV99 = %.2f m/s | ES99 = %.2f m/s\n\n", ...
        dv_mean, dv_p95, dv_p99, dv_es99);


%% RESULTS REPRESENTATION
% ---------------------------------------------------------------------- %
figure(1);

subplot(1, 2, 1);
histogram(miss_dist / 1e5, 50, Normalization="pdf");
hold on
xline(miss_p95 / 1e5, "--", Color="red", LineWidth=2);
xline(miss_p99 / 1e5, "-",  Color="red", LineWidth=2);
hold off
grid on
xlabel("Arrival Miss Distance [10^5 km]");
ylabel("Probability Density [-]");
legend("Simulated scenarios", "95th percentile", "99th percentile");
title("Uncompensated Miss Distance Distribution");

subplot(1, 2, 2);
histogram(dv_tcm * 1000, 50, Normalization="pdf");
hold on
xline(dv_p95, "--", Color="red", LineWidth=2);
xline(dv_p99, "-",  Color="red", LineWidth=2);
hold off
grid on
xlabel("Mid-Course Correction \Delta v_{TCM} [m/s]");
ylabel("Probability Density [-]");
legend("Simulated scenarios", "\Delta v_{95}", "\Delta v_{99}");
title("Mid-Course Correction Budget Distribution");


%% LOCAL HELPER FUNCTION
% ---------------------------------------------------------------------- %
function [r_out, v_out] = propagateState(r_in, v_in, Dt, mu)
% Propagate a Cartesian state forward by Dt along an elliptic orbit.
    [a, e, i, OM, om, th1] = car2par(r_in, v_in, mu);

    E1 = 2 * atan2(sqrt((1-e)/(1+e)) * sin(th1/2), cos(th1/2));
    M1 = E1 - e * sin(E1);
    M2 = mod(M1 + sqrt(mu / a^3) * Dt + pi, 2*pi) - pi;

    % Solve Kepler's equation via Newton-Raphson
    E2 = M2;
    for iter = 1:25
        dE = -(E2 - e * sin(E2) - M2) / (1 - e * cos(E2));
        E2 = E2 + dE;
        if abs(dE) < 1e-13
            break;
        end
    end

    th2 = mod(2 * atan2(sqrt((1+e)/(1-e)) * sin(E2/2), cos(E2/2)), 2*pi);
    [r_out, v_out] = par2car(a, e, i, OM, om, th2, mu);
end

% =============================== END ===================================